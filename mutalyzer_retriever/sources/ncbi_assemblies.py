import gzip
import json
import multiprocessing
import os
import xml.etree.ElementTree as ET
import zlib
from copy import deepcopy
from io import BytesIO
from pathlib import Path

import requests

from ..configuration import cache_link
from ..ids import parse_reference_id
from ..parser import parse
from ..parsers import gff3
from ..reference import get_last_annotation_release, is_still_annotated
from ..retriever import _link
from ..util import get_range
from .ncbi import fetch

# Release files describing the sequences of an assembly (names, roles, alt loci and patch regions).
ASSEMBLY_FILES = ("assembly_report", "assembly_regions")


def _overlap(feature_1, feature_2):
    start_1, end_1 = get_range(feature_1)
    start_2, end_2 = get_range(feature_2)
    return start_1 < end_2 and start_2 < end_1


def _get_gene_i(gene, model):
    """
    Get the index of the `gene` in the `model`, matching its id and locus,
    as gene ids are not unique (e.g., the two TRNAM-CAU genes in
    NC_000006.12 up to 20191205).
    """
    features = model.get("features", [])
    return next(
        (
            i
            for i, g in enumerate(features)
            if g.get("id") == gene.get("id") and _overlap(g, gene)
        ),
        None,
    )


def _get_gene_transcript_ids(gene):
    return [feature.get("id") for feature in gene.get("features", []) if "id" in feature]


def _get_transcripts_mappings(model):
    transcripts = {}

    for i_g, gene in enumerate(model.get("features", [])):
        gene_id = gene.get("id")
        if not gene_id:
            continue  # Skip genes without an ID

        for i_t, transcript in enumerate(gene.get("features", [])):
            transcript_id = transcript.get("id")
            if transcript_id is None:
                continue  # Skip transcripts without an ID

            if transcript_id in transcripts:
                raise ValueError(f"Duplicate transcript ID detected: {transcript_id}")

            transcripts[transcript_id] = {
                "i_g": i_g,
                "gene_id": gene_id,
                "i_t": i_t,
            }

    return transcripts


def _added_from(feature, model):
    if feature.get("qualifiers") is None:
        feature["qualifiers"] = {"annotation_added_from": {}}
    if feature.get("qualifiers").get("annotation_added_from") is None:
        feature["qualifiers"]["annotation_added_from"] = {}
    if feature["qualifiers"]["annotation_added_from"].get("freeze_date_id") is None:
        feature["qualifiers"]["annotation_added_from"]["freeze_date_id"] = model[
            "qualifiers"
        ]["annotations"]["freeze_date_id"]
    if feature["qualifiers"]["annotation_added_from"].get("full_assembly_name") is None:
        feature["qualifiers"]["annotation_added_from"]["full_assembly_name"] = model[
            "qualifiers"
        ]["annotations"]["full_assembly_name"]
    if (
        feature["qualifiers"]["annotation_added_from"].get("full_assembly_accession")
        is None
    ):
        feature["qualifiers"]["annotation_added_from"]["full_assembly_accession"] = (
            model["qualifiers"]["annotations"]["full_assembly_accession"]
        )


def _gene_added_from(gene, model):
    _added_from(gene, model)
    if gene.get("features"):
        for transcript in gene["features"]:
            _added_from(transcript, model)


def _start_history(model, assembly_id, freeze_date_id):
    """Start the history of the transcripts of a release with that release."""
    for gene in model.get("features", []):
        for transcript in gene.get("features", []):
            if "id" in transcript and transcript["type"] in gff3.TRANSCRIPT_TYPES:
                transcript.setdefault("qualifiers", {})["history"] = {
                    "releases": {assembly_id: [freeze_date_id]}
                }


def _get_shape(transcript):
    """
    Get the exon and CDS locations of a transcript, and its sequence mismatch (with the
    details, if any).
    """
    shape = {}
    for feature_type, key in (("exon", "exons"), ("CDS", "cds")):
        shape[key] = [
            [f["location"]["start"]["position"], f["location"]["end"]["position"]]
            for f in transcript.get("features", [])
            if f["type"] == feature_type
        ]
    qualifiers = transcript.get("qualifiers", {})
    if qualifiers.get("sequence_mismatch"):
        shape["sequence_mismatch"] = True
    if qualifiers.get("sequence_mismatch_details"):
        shape["sequence_mismatch_details"] = qualifiers["sequence_mismatch_details"]
    return shape


def _merge_releases(releases_1, releases_2):
    """Merge two sets of releases (per assembly id)."""
    return {
        assembly_id: sorted(
            set(releases_1.get(assembly_id, [])) | set(releases_2.get(assembly_id, []))
        )
        for assembly_id in sorted(releases_1.keys() | releases_2.keys())
    }


def _merge_history(new_transcript, old_transcript):
    """
    Extend the history of a transcript in a newer model with the one of an older model (the
    next release, or another assembly): all the releases, and the shapes (exons, CDS and sequence
    mismatch) that differ from the newer one as older shapes, with their releases, from both
    histories. The current shape (the transcript itself) is the one of the releases not in an
    older shape.
    """
    new_history = new_transcript["qualifiers"]["history"]
    old_history = old_transcript["qualifiers"]["history"]
    in_older = {}
    for shape in old_history.get("older_shapes", []):
        in_older = _merge_releases(in_older, shape["releases"])
    old_current = {
        assembly_id: [r for r in releases if r not in in_older.get(assembly_id, [])]
        for assembly_id, releases in old_history["releases"].items()
    }
    older_shapes = [
        dict(shape)
        for shape in old_history.get("older_shapes", []) + new_history.get("older_shapes", [])
    ]
    older_shapes.append(
        {"releases": {k: v for k, v in old_current.items() if v}, **_get_shape(old_transcript)}
    )

    def key(shape):
        return (
            str(shape["exons"]),
            str(shape["cds"]),
            shape.get("sequence_mismatch", False),
            shape.get("sequence_mismatch_details"),
        )

    current = key(_get_shape(new_transcript))
    grouped = {}
    for shape in older_shapes:
        if key(shape) == current:
            continue  # the same as the newer shape: its releases are now the current ones
        if key(shape) in grouped:
            releases = grouped[key(shape)]["releases"]
            grouped[key(shape)]["releases"] = _merge_releases(releases, shape["releases"])
        else:
            grouped[key(shape)] = shape

    history = {"releases": _merge_releases(old_history["releases"], new_history["releases"])}
    if grouped:
        history["older_shapes"] = list(grouped.values())
    new_transcript["qualifiers"]["history"] = history


def _merge(new, old):
    """
    Include into the new reference model the missing genes and transcripts found only in the old
    model.

    :param new: Reference model with a newer freeze date.
    :param old: Reference model with an older freeze date.
    """
    ts_new = _get_transcripts_mappings(new)
    ts_old = _get_transcripts_mappings(old)

    for t_id in ts_new.keys() & ts_old.keys():
        new_transcript = new["features"][ts_new[t_id]["i_g"]]["features"][ts_new[t_id]["i_t"]]
        old_transcript = old["features"][ts_old[t_id]["i_g"]]["features"][ts_old[t_id]["i_t"]]
        if "history" in new_transcript.get("qualifiers", {}) and "history" in old_transcript.get(
            "qualifiers", {}
        ):
            _merge_history(new_transcript, old_transcript)

    # In the order of the old model (most recent release first), so that the first of
    # several copies of an id (e.g. a protein shared by transcript versions) is the newest.
    ts_not_in = [t for t in ts_old if t not in ts_new]
    # Old gene index -> index of the same gene in the new model (or None).
    gene_cache = {}

    for t_not_in_id in ts_not_in:
        if t_not_in_id in ts_new:
            continue
        i_g_old = ts_old[t_not_in_id]["i_g"]
        gene_old = old["features"][i_g_old]
        if i_g_old not in gene_cache:
            gene_cache[i_g_old] = _get_gene_i(gene_old, new)
        i_g_new = gene_cache[i_g_old]
        if i_g_new is None:
            gene_copy = deepcopy(gene_old)
            gene_ts = set(_get_gene_transcript_ids(gene_copy))
            gene_copy["features"] = [
                t for t in gene_copy["features"] if t["id"] not in ts_new
            ]
            _gene_added_from(gene_copy, old)
            new.setdefault("features", []).append(gene_copy)
            gene_cache[i_g_old] = len(new["features"]) - 1
            for t in gene_ts - ts_new.keys():
                ts_new[t] = {"i_g": gene_cache[i_g_old], "gene_id": gene_copy["id"]}
        else:
            gene_new = new["features"][i_g_new]
            transcript = deepcopy(gene_old["features"][ts_old[t_not_in_id]["i_t"]])
            _added_from(transcript, old)
            gene_new.setdefault("features", []).append(transcript)
            ts_new[t_not_in_id] = {"i_g": i_g_new, "gene_id": gene_new["id"]}

    # Final check for any remaining missing transcripts
    if set(ts_old) - set(ts_new):
        raise ValueError(f"Not all transcripts were added: {set(ts_old) - set(ts_new)}")


def _common_url():
    return "https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/"


def _annotations_urls():
    common = _common_url()
    annotations_urls = {
        "GRCh37": [
            [
                common
                + "105.20190906/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.gff.gz",
                common + "105.20190906/Homo_sapiens_AR105_annotation_report.xml",
            ],
            [
                common
                + "105.20220307/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.gff.gz",
                common
                + "105.20220307/Homo_sapiens_AR105.20220307_annotation_report.xml",
            ],
            [
                common
                + "GCF_000001405.25-RS_2024_09/GCF_000001405.25_GRCh37.p13_genomic.gff.gz",
                common
                + "GCF_000001405.25-RS_2024_09/GCF_000001405.25-RS_2024_09_annotation_report.xml",
            ],
        ],
        "GRCh38": [
            [
                common
                + "109/GCF_000001405.38_GRCh38.p12/GCF_000001405.38_GRCh38.p12_genomic.gff.gz",
                common
                + "109/GCF_000001405.38_GRCh38.p12/Homo_sapiens_AR109_annotation_report.xml",
            ],
            [
                common
                + "109.20190607/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20190607/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20190607_annotation_report.xml",
            ],
            [
                common
                + "109.20190905/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20190905/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20190905_annotation_report.xml",
            ],
            [
                common
                + "109.20191205/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20191205/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20191205_annotation_report.xml",
            ],
            [
                common
                + "109.20200228/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20200228/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20200228_annotation_report.xml",
            ],
            [
                common
                + "109.20200522/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20200522/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20200522_annotation_report.xml",
            ],
            [
                common
                + "109.20200815/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20200815/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20200815_annotation_report.xml",
            ],
            [
                common
                + "109.20201120/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20201120/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20201120_annotation_report.xml",
            ],
            [
                common
                + "109.20210226/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20210226/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20210226_annotation_report.xml",
            ],
            [
                common
                + "109.20210514/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20210514/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20210514_annotation_report.xml",
            ],
            [
                common
                + "109.20211119/GCF_000001405.39_GRCh38.p13/GCF_000001405.39_GRCh38.p13_genomic.gff.gz",
                common
                + "109.20211119/GCF_000001405.39_GRCh38.p13/Homo_sapiens_AR109.20211119_annotation_report.xml",
            ],
            [
                common
                + "110/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
                common + "110/Homo_sapiens_AR110_annotation_report.xml",
            ],
            [
                common
                + "GCF_000001405.40-RS_2023_03/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
                common
                + "GCF_000001405.40-RS_2023_03/GCF_000001405.40-RS_2023_03_annotation_report.xml",
            ],
            [
                common
                + "GCF_000001405.40-RS_2023_10/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
                common
                + "GCF_000001405.40-RS_2023_10/GCF_000001405.40-RS_2023_10_annotation_report.xml",
            ],
            [
                common
                + "GCF_000001405.40-RS_2024_08/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
                common
                + "GCF_000001405.40-RS_2024_08/GCF_000001405.40-RS_2024_08_annotation_report.xml",
            ],
            [
                common
                + "GCF_000001405.40-RS_2025_08/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
                common
                + "GCF_000001405.40-RS_2025_08/GCF_000001405.40-RS_2025_08_annotation_report.xml",
            ],
            [
                common
                + "GCF_000001405.40-RS_2026_11/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
                common
                + "GCF_000001405.40-RS_2026_11/GCF_000001405.40-RS_2026_11_annotation_report.xml",
            ],
        ],
        "T2T-CHM13v2": [
            [
                common
                + "GCF_009914755.1-RS_2023_03/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz",
                common
                + "GCF_009914755.1-RS_2023_03/GCF_009914755.1-RS_2023_03_annotation_report.xml",
            ],
            [
                common
                + "GCF_009914755.1-RS_2023_10/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz",
                common
                + "GCF_009914755.1-RS_2023_10/GCF_009914755.1-RS_2023_10_annotation_report.xml",
            ],
            [
                common
                + "GCF_009914755.1-RS_2024_08/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz",
                common
                + "GCF_009914755.1-RS_2024_08/GCF_009914755.1-RS_2024_08_annotation_report.xml",
            ],
            [
                common
                + "GCF_009914755.1-RS_2025_08/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz",
                common
                + "GCF_009914755.1-RS_2025_08/GCF_009914755.1-RS_2025_08_annotation_report.xml",
            ],
            [
                common
                + "GCF_009914755.1-RS_2026_11/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz",
                common
                + "GCF_009914755.1-RS_2026_11/GCF_009914755.1-RS_2026_11_annotation_report.xml",
            ],
        ],
    }
    return annotations_urls


def _report_info(xml_content, assembly_id=None):
    """
    Get the freeze date and the assembly of an annotation report. A report can list several
    assemblies (e.g., GRCh38.p14 and T2T-CHM13v2.0 for RS_2026_11): the one starting with the
    assembly id is taken, the first one otherwise.
    """
    root = ET.fromstring(xml_content)
    assemblies = root.findall("./AssembliesReport/FullAssembly")
    assembly = next(
        (a for a in assemblies if assembly_id and a.find("Name").text.startswith(assembly_id)),
        assemblies[0],
    )
    return {
        "freeze_date_id": root.find("./BuildInfo/FreezeDateId").text,
        "full_assembly_name": assembly.find("Name").text,
        "full_assembly_accession": assembly.find("Accession").text,
    }


def _annotation_name(xml_content):
    """
    NCBI's name of the annotation release of a report, e.g., RS_2026_11. Older releases
    have none: then their number with the freeze date, e.g., 109.20211119, as their FTP
    folder (except the first releases of 109 and 110, whose folders are only the number).
    """
    root = ET.fromstring(xml_content)
    name = root.findtext(".//AnnotationName")
    if name:
        return name
    number = root.findtext(".//AnnotationReleaseId")
    freeze_date_id = root.findtext(".//FreezeDateId")
    return f"{number}.{freeze_date_id}" if number and freeze_date_id else None


def _with_gff3(gff3_releases, assembly_id, freeze_date_id):
    """If the GFF3 file of a release is to be loaded (all of them without gff3_releases)."""
    return gff3_releases is None or (assembly_id, freeze_date_id) in gff3_releases


def download_ncbi_releases_file(url):
    response = requests.get(url, timeout=10)
    if response.status_code == 200:
        return response.content
    raise response.raise_for_status()


def _file_name(url):
    # return url.replace(_common_url(), "").replace("/", "__")
    return url.split("/")[-1]


def download_annotation_releases(urls, assembly_id_start=None, gff3_releases=None):
    """
    Download the annotations (GFF3) report (XML) files in the provided directory; the GFF3
    files only of the gff3_releases, (assembly_id, freeze_date_id) pairs, if given.
    """
    print("\nDownloading assembly releases:")
    metadata = {}
    for assembly_id in urls:
        if assembly_id_start is not None and not assembly_id.startswith(
            assembly_id_start
        ):
            continue
        print(f" - assembly: {assembly_id}")
        metadata[assembly_id] = {}
        for i, (url_gff3, url_xml) in enumerate(urls[assembly_id]):
            print(f"  - {i + 1}/{len(urls[assembly_id])}:")
            print(f"   - downloading xml: {url_xml}")
            response_xml = download_ncbi_releases_file(url_xml)
            freeze_date_id = _report_info(response_xml)["freeze_date_id"]
            print(f"   - freeze date: {freeze_date_id}")
            metadata[assembly_id][freeze_date_id] = {
                "file_name_xml": _file_name(url_xml),
                "xml": response_xml,
            }
            if _with_gff3(gff3_releases, assembly_id, freeze_date_id):
                print(f"   - downloading gff3: {url_gff3}")
                metadata[assembly_id][freeze_date_id]["file_name_gff3"] = _file_name(url_gff3)
                metadata[assembly_id][freeze_date_id]["gff3"] = download_ncbi_releases_file(url_gff3)
            # The assembly report and regions files are next to the GFF3, with the same prefix.
            for kind in ASSEMBLY_FILES:
                url = url_gff3.replace("_genomic.gff.gz", f"_{kind}.txt")
                print(f"   - downloading {kind}: {url}")
                metadata[assembly_id][freeze_date_id][f"file_name_{kind}"] = _file_name(url)
                metadata[assembly_id][freeze_date_id][kind] = download_ncbi_releases_file(url)
    return metadata


def write_annotations_releases(metadata, directory="./ncbi_annotation_releases"):
    print("\nWriting the files:")
    path_dir = Path(directory)
    path_dir.mkdir(parents=True, exist_ok=True)
    for assembly_id, freeze_dates in metadata.items():
        for freeze_date_id, file_data in freeze_dates.items():
            file_name_xml = f"{assembly_id}__{freeze_date_id}__{metadata[assembly_id][freeze_date_id]['file_name_xml']}"
            path_xml = Path(directory) / file_name_xml
            print(f" - writing xml: {path_xml}")
            with open(path_xml, "wb") as xml_file:
                xml_file.write(file_data["xml"])
            if "gff3" in file_data:
                file_name_gff3 = f"{assembly_id}__{freeze_date_id}__{file_data['file_name_gff3']}"
                path_gff3 = Path(directory) / file_name_gff3
                print(f" - writing gff3: {path_gff3}")
                with open(path_gff3, "wb") as gff3_file:
                    gff3_file.write(file_data["gff3"])
            for kind in ASSEMBLY_FILES:
                file_name = file_data[f"file_name_{kind}"]
                path = Path(directory) / f"{assembly_id}__{freeze_date_id}__{file_name}"
                print(f" - writing {kind}: {path}")
                path.write_bytes(file_data[kind])


def get_annotation_models(metadata, ref_id_start=None):
    print("\nParse and extract the annotation models:")
    out = {}

    for assembly in metadata:
        print(f"- assembly: {assembly}")
        models = {}
        assemblies = []
        processed_ref_ids = set()

        for freeze_date_id in sorted(metadata[assembly]):
            print(f"  - freeze date: {freeze_date_id}")
            assembly_details = _report_info(metadata[assembly][freeze_date_id]["xml"], assembly)
            assemblies.append(assembly_details)

            gff3_data = metadata[assembly][freeze_date_id]["gff3"]
            _process_gff3_file(
                gff3_data, models, assembly, assembly_details, ref_id_start, processed_ref_ids
            )

        # Update all models with complete assembly list
        for ref_id in processed_ref_ids:
            models[ref_id]["qualifiers"]["annotations"] = assemblies

        out[assembly] = models

    return out


def merge_assemblies(models):
    """
    Merge the models of a reference in several assemblies (e.g., NT_113901.1 in GRCh37 and
    GRCh38) into one, with the annotations and the history of all of them; the model with the
    newest release is the base, as for the releases of one assembly (see _merge).

    The models are merged in place (they can be whole chromosomes): they are consumed and should
    not be used afterwards.

    :param models: The models per assembly id, as given by get_annotation_models.
    :return: The models per reference id.
    """
    per_reference = {}
    for assembly_id, assembly_models in models.items():
        for ref_id, model in assembly_models.items():
            per_reference.setdefault(ref_id, []).append((assembly_id, model))

    def newest_release(assembly_model):
        assembly_id, model = assembly_model
        # The assembly id as tie-breaker, so that the result does not depend on the input order.
        return max(r["freeze_date_id"] for r in model["qualifiers"]["annotations"]), assembly_id

    merged = {}
    for ref_id, ref_models in per_reference.items():
        ref_models = [model for _, model in sorted(ref_models, key=newest_release)]
        model = ref_models[0]
        for newer in ref_models[1:]:
            print(f" - merging the assemblies of: {ref_id}")
            releases = model["qualifiers"]["annotations"]
            # _merge records the release of the older model (its newest one) for its transcripts.
            model["qualifiers"]["annotations"] = releases[-1]
            _merge(newer, model)
            model["qualifiers"]["annotations"] = releases
            newer["qualifiers"]["annotations"] = releases + newer["qualifiers"]["annotations"]
            model = newer
        merged[ref_id] = model
    return merged


def _process_gff3_file(
    gff3_data, models, assembly_id, assembly_details, ref_id_start, processed_ref_ids
):
    """Process a GFF3 file and update models dictionary."""
    for ref_id, content in _sequence_blocks(gff3_data, ref_id_start):
        _finalize_current_model(
            ref_id, content, models, assembly_id, assembly_details, ref_id_start, processed_ref_ids
        )


def _sequence_blocks(gff3_data, ref_id_start=None):
    """
    Get the GFF3 content of each sequence of a release (of the requested references, all by
    default): the header lines, its sequence-region line and its own lines.
    """
    with gzip.open(BytesIO(gff3_data), "rt") as f:
        current_id = ""
        lines = []
        header_lines = ""
        keep = True
        for line in f:
            if line.startswith("#!"):
                header_lines += line
            elif line.startswith("##sequence-region"):
                if not _should_skip(current_id, ref_id_start):
                    yield current_id, "".join(lines)
                current_id = line.split()[1]
                keep = not _should_skip(current_id, ref_id_start)
                lines = [f"##gff-version 3\n{header_lines}{line}"] if keep else []
            elif keep and (line.startswith("##species") or line.startswith(current_id)):
                lines.append(line)
        if not _should_skip(current_id, ref_id_start):
            yield current_id, "".join(lines)


def _finalize_current_model(
    ref_id, content, models, assembly_id, assembly_details, ref_id_start, processed_ref_ids
):
    """Finalize and store the current model if it should be processed."""
    if _should_skip(ref_id, ref_id_start):
        return

    print(f"   - parsing reference id: {ref_id}")
    current_model = gff3.parse(content, sequence_mismatch=True)
    current_model["qualifiers"]["annotations"] = assembly_details
    _start_history(current_model, assembly_id, assembly_details["freeze_date_id"])

    if ref_id in models:
        print(f"   - merging: {ref_id}")
        _merge(current_model, models[ref_id])

    models[ref_id] = current_model
    processed_ref_ids.add(ref_id)


def _should_skip(ref_id, ref_id_start):
    """Check if a reference ID should be skipped based on the filter."""
    return not ref_id or not (ref_id_start is None or ref_id.startswith(ref_id_start))


def annotations_summary(models_directory, ref_id_start=None):
    """
    Print information about how many genes and transcripts are present
    in the models, including how many transcripts were added
    from older releases.

    :param models_directory: Directory with the reference model files.
    :param ref_id_start: Limit to specific reference(s) ID.
    """

    def _per_model():
        output = {}
        for file in Path(models_directory).glob(glob):
            with open(file, encoding="utf-8") as json_file:
                model = json.load(json_file)
            summary = {"genes": 0, "transcripts": 0, "added": 0}
            if model.get("features"):
                summary["genes"] += len(model["features"])
                for gene in model["features"]:
                    if gene.get("features"):
                        summary["transcripts"] += len(gene["features"])
                        for transcript in gene["features"]:
                            if transcript.get("qualifiers") and transcript[
                                "qualifiers"
                            ].get("annotation_added_from"):
                                summary["added"] += 1
            output[model["id"]] = summary
        total_genes = sum(model["genes"] for ref_id, model in output.items())
        total_transcripts = sum(model["transcripts"] for ref_id, model in output.items())
        total_added = sum(model["added"] for ref_id, model in output.items())

        header = f"{'Reference ID':15} {'genes':>10}{'transcripts':>15}{'added':>10}"
        print(f"\n{header}\n{'-' * len(header)}")
        for ref_id in sorted(output):
            genes = f"{output[ref_id]['genes']:>10}"
            transcripts = f"{output[ref_id]['transcripts']:>15}"
            added = f"{output[ref_id]['added']:>10}"
            print(f"{ref_id:15} {genes}{transcripts}{added}")
        total = (
            f"{'Total':15} {total_genes:>10}{total_transcripts:>15}{total_added:>10}"
        )
        print(f"{'-' * len(header)}\n{total}\n")

    glob = "*.annotations"
    if ref_id_start is not None:
        glob = f"{ref_id_start}{glob}"

    _per_model()


def load_metadata(
    directory="./ncbi_annotation_releases", assembly_id_start=None, gff3=True, gff3_releases=None
):
    """
    Load the release files of a directory. The GFF3 files are large: only the ones of the
    gff3_releases, (assembly_id, freeze_date_id) pairs, if given, and none without gff3.
    """
    print("\nLoading annotation releases:")
    metadata = {}
    for path_file in Path(directory).iterdir():
        file_name = str(path_file).rsplit("/", maxsplit=1)[-1]
        assembly, freeze_date, file_path = str(file_name).split("__")
        if assembly_id_start is None or (
            assembly_id_start and assembly.startswith(assembly_id_start)
        ):
            print(f" - assembly: {assembly}")
            if assembly not in metadata:
                metadata[assembly] = {}
            if freeze_date not in metadata[assembly]:
                metadata[assembly][freeze_date] = {}
            print(f"  - date: {freeze_date}")
            if file_path.endswith("gz") and gff3 and _with_gff3(gff3_releases, assembly, freeze_date):
                print(f"   - load gff: {file_name}")
                metadata[assembly][freeze_date]["file_name_gff3"] = file_name.split("__")[-1]
                with open(path_file, "rb") as gff_file:
                    metadata[assembly][freeze_date]["gff3"] = gff_file.read()
            if file_path.endswith("xml"):
                print(f"   - load xml: {file_name}")
                metadata[assembly][freeze_date]["file_name_xml"] = file_name.split("__")[-1]
                with open(path_file, "rb") as xml_file:
                    metadata[assembly][freeze_date]["xml"] = xml_file.read()
            for kind in ASSEMBLY_FILES:
                if file_path.endswith(f"_{kind}.txt"):
                    print(f"   - load {kind}: {file_name}")
                    metadata[assembly][freeze_date][f"file_name_{kind}"] = file_path
                    metadata[assembly][freeze_date][kind] = path_file.read_bytes()
    return metadata


def _report_rows(content):
    """
    Get the rows of an assembly report or regions file, keyed by the column names (the last
    '#' line).
    """
    lines = content.decode().splitlines()
    header = [line for line in lines if line.startswith("#")][-1]
    columns = header.lstrip("#").strip().split("\t")
    return [dict(zip(columns, line.split("\t"))) for line in lines if line and not line.startswith("#")]


def _report_header(content, key):
    """Get a header value of an assembly report, e.g. 'Taxid' in '# Taxid:          9606'."""
    for line in content.decode().splitlines():
        if line.startswith(f"# {key}:"):
            return line.split(":", 1)[1].strip()


def _accession(refseq, genbank):
    """Get the RefSeq accession, or the GenBank one when there is no RefSeq (e.g., the T2T MT)."""
    return refseq if refseq != "na" else genbank


def get_sequences_index(metadata):
    """
    Get, per assembly, its sequences as listed in the assembly report and regions files of the
    releases: names, role, chromosome, assembly unit and the region of the alt loci and patches.
    For each accession, keep the attributes from the newest release that lists it and record
    every release in which it appears.

    :param metadata: Releases as given by `load_metadata` or `download_annotation_releases`.
    :return: Dictionary with the index per assembly id.
    """
    indices = {}
    for assembly_id, releases in metadata.items():
        index = {"assembly_id": assembly_id, "releases": {}, "sequences": {}}
        for freeze_date_id in sorted(releases):
            release = releases[freeze_date_id]
            if "assembly_report" not in release:
                # Older downloads contain only the GFF3 and XML files.
                print(f" - no assembly report for {assembly_id} {freeze_date_id}, release not indexed")
                continue
            index["taxon"] = _report_header(release["assembly_report"], "Taxid")
            index["organism"] = _report_header(release["assembly_report"], "Organism name")
            # The patch level, e.g., GRCh38.p13, explains sequences added or replaced between releases.
            index["releases"][freeze_date_id] = _report_header(release["assembly_report"], "Assembly name")
            name = _annotation_name(release["xml"]) if release.get("xml") else None
            if name:
                index.setdefault("annotation_releases", {})[freeze_date_id] = name
            regions = {}
            if "assembly_regions" in release:
                for r in _report_rows(release["assembly_regions"]):
                    accession = _accession(r["Scaffold-RefSeq-Accn"], r["Scaffold-GenBank-Accn"])
                    if accession == "na":
                        continue  # e.g., the pseudoautosomal regions (PAR#1, PAR#2), with no scaffold
                    regions[accession] = {
                        "name": r["Region-Name"],
                        "chromosome": r["Chromosome"],
                        "start": int(r["Chromosome-Start"]),
                        "end": int(r["Chromosome-Stop"]),
                    }
            for r in _report_rows(release["assembly_report"]):
                accession = _accession(r["RefSeq-Accn"], r["GenBank-Accn"])
                sequence = {
                    k: v
                    for k, v in {
                        "name": r["Sequence-Name"],
                        "role": r["Sequence-Role"],
                        "chromosome": r["Assigned-Molecule"],
                        "unit": r["Assembly-Unit"],
                        "genbank": r["GenBank-Accn"],
                        "ucsc": r["UCSC-style-name"],
                        "length": int(r["Sequence-Length"]),
                    }.items()
                    if v != "na"
                }
                if accession in regions:
                    sequence["region"] = regions[accession]
                previous = index["sequences"].get(accession, {}).get("releases", [])
                sequence["releases"] = previous + [freeze_date_id]
                index["sequences"][accession] = sequence
        if index["sequences"]:
            indices[assembly_id] = index
        else:
            print(f" - no index for {assembly_id}: none of its releases has an assembly report")
    return indices


def write_sequences_index(metadata, directory_index):
    """Write the sequences index of each assembly as `<assembly_id>.sequences.json`."""
    print("\nWriting the sequences index:")
    Path(directory_index).mkdir(parents=True, exist_ok=True)
    for assembly_id, index in get_sequences_index(metadata).items():
        path = Path(directory_index) / f"{assembly_id}.sequences.json"
        print(f" - writing: {path}")
        path.write_text(json.dumps(index, indent=2) + "\n", encoding="utf-8")


def _is_partial(transcript):
    """If the transcript or its CDS is partial, e.g., NM_182705.3 on chr17."""
    return bool((transcript.get("qualifiers") or {}).get("partial")) or any(
        (f.get("qualifiers") or {}).get("partial")
        for f in transcript.get("features", [])
        if f.get("type") == "CDS"
    )


def _transcript_references(model, ref_id, assemblies, newest=None):
    """
    The transcripts of a model, also those only in older releases, each with the
    reference, its assemblies and, if any:
    - partial: the transcript or its CDS is partial there;
    - differences: NCBI's note on its differences (see gff3.parse);
    - tag: its MANE tag, if still annotated in a newest release;
    - last_annotation_release: see reference.get_last_annotation_release.
    """
    for gene in model.get("features", []):
        for transcript in gene.get("features", []):
            qualifiers = transcript.get("qualifiers", {})
            if transcript.get("type") not in ("mRNA", "ncRNA", "transcript"):
                continue
            if not transcript.get("id"):
                continue
            reference = {"id": ref_id, "assemblies": assemblies}
            last_release = get_last_annotation_release(qualifiers, newest or {})
            if _is_partial(transcript):
                reference["partial"] = True
            if qualifiers.get("sequence_mismatch"):
                reference["differences"] = qualifiers.get("sequence_mismatch_details", "differences")
            mane = [t for t in qualifiers.get("tag", []) if t.startswith("MANE")]
            if mane and is_still_annotated(last_release, newest or {}):
                reference["tag"] = mane[0]
            if last_release:
                reference["last_annotation_release"] = last_release
            yield transcript["id"], reference


def _gene_references(model, ref_id, assemblies, newest=None):
    """
    The genes of a model, each with the reference, its assemblies and its transcripts,
    also those only in older releases. Each transcript has its type (e.g., mRNA or ncRNA)
    and, as in _transcript_references, partial, tag (all its tags) and
    last_annotation_release.
    """
    for gene in model.get("features", []):
        if gene.get("type") != "gene" or not gene.get("id"):
            continue
        transcripts = []
        for transcript in gene.get("features", []):
            if transcript.get("id") is None:
                continue
            qualifiers = transcript.get("qualifiers") or {}
            last_release = get_last_annotation_release(qualifiers, newest or {})
            entry = {"id": transcript["id"], "type": transcript.get("type")}
            if _is_partial(transcript):
                entry["partial"] = True
            tag = qualifiers.get("tag")
            if tag and is_still_annotated(last_release, newest or {}):
                entry["tag"] = ", ".join(tag) if isinstance(tag, list) else tag
            if last_release:
                entry["last_annotation_release"] = last_release
            transcripts.append(entry)
        yield gene["id"], {"id": ref_id, "assemblies": assemblies, "transcripts": transcripts}


def write_references_indices(directory_models, directory_index):
    """
    Write the references each transcript and each gene is annotated on, with their
    assemblies from the sequences indices, as `transcript_references.json` and
    `gene_references.json`. E.g., NM_182705.3 is partial on NC_000017.11 and MANE Select
    on the fix patch NW_017363817.1. One model at a time.
    """
    print("\nWriting the transcript and gene references indices:")
    assemblies = {}
    newest_releases = {}  # {accession: {assembly_id: its newest release with it}}
    for path in Path(directory_index).glob("*.sequences.json"):
        index = json.loads(path.read_text(encoding="utf-8"))
        for accession, sequence in index["sequences"].items():
            assemblies.setdefault(accession, []).append(index["assembly_id"])
            releases = sequence.get("releases")
            if releases:
                newest_releases.setdefault(accession, {})[index["assembly_id"]] = max(releases)
    if not assemblies:
        raise ValueError(f"No *.sequences.json in {directory_index}, needed for the assemblies.")
    models = [p for p in sorted(Path(directory_models).glob("*.annotations")) if not p.is_symlink()]
    if not models:
        raise ValueError(f"No *.annotations in {directory_models}, needed for the references.")
    transcripts = {}
    genes = {}
    for path in models:
        ref_id = path.name.removesuffix(".annotations")
        model = json.loads(path.read_text(encoding="utf-8"))
        ref_assemblies = sorted(assemblies.get(ref_id, []))
        newest = newest_releases.get(ref_id, {})
        for transcript_id, reference in _transcript_references(model, ref_id, ref_assemblies, newest):
            transcripts.setdefault(transcript_id, []).append(reference)
        for gene_id, reference in _gene_references(model, ref_id, ref_assemblies, newest):
            genes.setdefault(gene_id, []).append(reference)
    for name, index, kind in (
        ("transcript_references.json", transcripts, "transcripts"),
        ("gene_references.json", genes, "genes"),
    ):
        path = Path(directory_index) / name
        print(f" - writing: {path} ({len(index)} {kind})")
        path.write_text(json.dumps(dict(sorted(index.items()))) + "\n", encoding="utf-8")


def _split_releases(metadata, ref_id_start=None):
    """
    Cut each release once into the GFF3 content of its sequences, kept zlib compressed:
    {ref_id: {assembly_id: {freeze_date_id: [content, ...]}}}.
    The GFF3 data of each release is removed from metadata once cut, to free the memory.
    """
    print("\nSplit the releases into their sequences:")
    blocks = {}
    for assembly_id in metadata:
        for freeze_date_id in sorted(metadata[assembly_id]):
            if "gff3" not in metadata[assembly_id][freeze_date_id]:
                continue
            print(f" - {assembly_id} {freeze_date_id}")
            gff3_data = metadata[assembly_id][freeze_date_id].pop("gff3")
            for ref_id, content in _sequence_blocks(gff3_data, ref_id_start):
                releases = blocks.setdefault(ref_id, {}).setdefault(assembly_id, {})
                releases.setdefault(freeze_date_id, []).append(zlib.compress(content.encode(), 1))
    return blocks


def _build_reference(ref_id, assembly_blocks, release_details):
    """
    Build the model of a reference from its GFF3 content in the releases of its assemblies, as
    get_annotation_models and merge_assemblies give it.
    """
    models = {}
    for assembly_id, releases in assembly_blocks.items():
        assembly_models = {}
        for freeze_date_id in sorted(releases):
            for block in releases[freeze_date_id]:
                _finalize_current_model(
                    ref_id, zlib.decompress(block).decode(), assembly_models, assembly_id,
                    release_details[assembly_id][freeze_date_id], None, set()
                )
        details = release_details[assembly_id]
        assembly_models[ref_id]["qualifiers"]["annotations"] = [details[d] for d in sorted(details)]
        models[assembly_id] = assembly_models
    return merge_assemblies(models)[ref_id]


# The split releases, for the worker processes (inherited when they are forked).
_WORK = {}


def _write_file(path, content):
    """Write through a temporary file, so that an interrupted write leaves no partial file."""
    path_tmp = f"{path}.tmp"
    with open(path_tmp, "w", encoding="utf-8") as tmp_file:
        tmp_file.write(content)
    os.replace(path_tmp, path)


def _write_reference(ref_id):
    """Build the model of a reference and write it as `<ref_id>.annotations`."""
    model = _build_reference(ref_id, _WORK["blocks"][ref_id], _WORK["details"])
    _write_file(Path(_WORK["directory"]) / f"{ref_id}.annotations", json.dumps(model))


def _full_annotations(assembly_ids, details):
    """Get the annotations (releases) of a full build of a reference in these assemblies."""
    # As merge_assemblies: the assemblies by their newest release, the newest one last.
    order = sorted(assembly_ids, key=lambda assembly_id: (max(details[assembly_id]), assembly_id))
    return [details[a][d] for a in order for d in sorted(details[a])]


def _update_task(ref_id, annotations, full, details):
    """
    Get how a model with these annotations becomes the one of a full build (with the full
    annotations): None if it already is, (ref_id, assembly_id, [freeze_date_id, ...]) for
    adding the releases of one assembly (see _update_reference), and ref_id otherwise (it needs
    a full build). Releases can be added only after the ones the model has:
    - of the assembly of its newest release, as the next steps of the build (see
      _finalize_current_model);
    - all of another assembly, newer, merged as the newest one (see merge_assemblies).
    """
    if annotations == full:
        return None
    added = full[len(annotations):]
    if full[: len(annotations)] != annotations:
        return ref_id
    assembly_ids = {a for a, releases in details.items() if added[0] in releases.values()}
    assembly_id = assembly_ids.pop()
    releases = details[assembly_id]
    if not all(release in releases.values() for release in added):
        return ref_id
    in_model = any(release in annotations for release in releases.values())
    if in_model and annotations[-1] not in releases.values():
        return ref_id
    if added[0 if in_model else -1]["freeze_date_id"] <= annotations[-1]["freeze_date_id"]:
        return ref_id
    return ref_id, assembly_id, [r["freeze_date_id"] for r in added]


def _update_reference(task):
    """Add the releases of an assembly to the model of a reference (see _update_task)."""
    ref_id, assembly_id, dates = task
    path = Path(_WORK["directory"]) / f"{ref_id}.annotations"
    model = json.loads(path.read_text(encoding="utf-8"))
    annotations = model["qualifiers"]["annotations"]
    releases = _WORK["details"][assembly_id]
    blocks = _WORK["blocks"].get(ref_id, {}).get(assembly_id, {})
    if any(release in annotations for release in releases.values()):
        # As during the build: the model with its newest release, merged into each newer one.
        models = {ref_id: model}
        model["qualifiers"]["annotations"] = annotations[-1]
        for freeze_date_id in dates:
            for block in blocks.get(freeze_date_id, []):
                _finalize_current_model(
                    ref_id, zlib.decompress(block).decode(), models, assembly_id,
                    releases[freeze_date_id], None, set()
                )
        model = models[ref_id]
        model["qualifiers"]["annotations"] = annotations + [releases[d] for d in dates]
    else:
        assembly_model = _build_reference(ref_id, {assembly_id: blocks}, _WORK["details"])
        # The written model under an id of its own; the assembly, newer, is the base.
        model = merge_assemblies({"written": {ref_id: model}, assembly_id: {ref_id: assembly_model}})
        model = model[ref_id]
    _write_file(path, json.dumps(model))


def _written_annotations(path):
    """
    Get the annotations (releases) of a model written, from the start of the file when there
    (as json.dumps writes them, before the features), to not load a whole chromosome.
    """
    with open(path, encoding="utf-8") as model_file:
        start = model_file.read(1 << 16)
    before, key, after = start.partition('"annotations": ')
    if key and '"features": ' not in before:
        try:
            return json.JSONDecoder().raw_decode(after)[0]
        except json.JSONDecodeError:
            pass
    return json.loads(Path(path).read_text(encoding="utf-8"))["qualifiers"]["annotations"]


def _update_or_write_reference(ref_id):
    """Bring the model of a reference up to date with the releases, or build it (if needed)."""
    path = Path(_WORK["directory"]) / f"{ref_id}.annotations"
    if not path.exists():
        return _write_reference(ref_id)
    annotations = _written_annotations(path)
    full = _full_annotations(_WORK["blocks"][ref_id], _WORK["details"])
    task = _update_task(ref_id, annotations, full, _WORK["details"])
    if task == ref_id:
        _write_reference(ref_id)
    elif task:
        _update_reference(task)


def _add_releases_tasks(directory, ref_ids, releases, details, blocks):
    """
    Get the tasks to add releases ((assembly_id, freeze_date_id) pairs) to the models of the
    references (see _update_task); the releases of other assemblies than the ones of a model are
    skipped. Only releases newer than the ones of the assembly of its newest release can be
    added to a model.
    """
    tasks = []
    for ref_id in ref_ids:
        path = Path(directory) / f"{ref_id}.annotations"
        if not path.exists():
            raise ValueError(f"{ref_id}: no model to add releases to")
        annotations = _written_annotations(path)
        added = []
        for assembly_id, freeze_date_id in sorted(releases, key=lambda r: r[1]):
            release = details[assembly_id][freeze_date_id]
            in_model = any(r in annotations for r in details[assembly_id].values())
            if release not in annotations and (in_model or assembly_id in blocks.get(ref_id, {})):
                added.append(release)
        task = _update_task(ref_id, annotations, annotations + added, details)
        if task == ref_id or (task and not any(r in annotations for r in details[task[1]].values())):
            raise ValueError(
                f"{ref_id}: cannot add {[r['freeze_date_id'] for r in added]}, it needs a full build"
            )
        if task:
            tasks.append(task)
    return tasks


def _run(function, tasks, workers):
    """Run a function on each task, in parallel with more workers."""
    if workers > 1:
        with multiprocessing.get_context("fork").Pool(workers, maxtasksperchild=4) as pool:
            list(pool.imap_unordered(function, tasks))
    else:
        for task in tasks:
            function(task)


def _check_releases(metadata, add_releases=None):
    """
    Check that the releases to build from, all or the ones to add, are there with their GFF3
    data: a release without it would be recorded in the models without its transcripts.
    """
    releases = add_releases or [(a, d) for a, dates in metadata.items() for d in dates]
    unknown = [r for r in releases if r[1] not in metadata.get(r[0], {})]
    if unknown:
        raise ValueError(f"Releases not found: {unknown}")
    missing = [r for r in releases if "gff3" not in metadata[r[0]][r[1]]]
    if missing:
        raise ValueError(f"Releases without their GFF3 data: {missing}")


def write_annotation_models(
    metadata,
    directory_output,
    ref_id_start=None,
    workers=1,
    skip_existing=False,
    update=False,
    update_ref_ids=None,
    add_releases=None,
):
    """
    Build and write the model of each reference, one at a time to keep the memory low, from the
    releases cut once into the content of their sequences (see _split_releases); in parallel
    with more workers (processes, renewed after a few references).

    :param metadata: Releases as given by `load_metadata` or `download_annotation_releases`
        (their GFF3 data is removed, see _split_releases).
    :param directory_output: Where to write the models.
    :param ref_id_start: Restrict only to certain reference ids.
    :param workers: Number of processes.
    :param skip_existing: Skip the references with a model already written (to continue a run).
    :param update: Bring the models already written up to date: add the releases they miss
        (see _update_task), or build them again if that is not possible.
    :param update_ref_ids: With add_releases, the references whose models to update.
    :param add_releases: Only add these releases, (assembly_id, freeze_date_id) pairs, to the
        models of the update_ref_ids, reading only these releases (an error, before writing
        anything, if a model needs a full build).
    :return: The reference ids selected, including the skipped ones.
    """
    Path(directory_output).mkdir(parents=True, exist_ok=True)
    try:
        _WORK["details"] = {
            assembly_id: {d: _report_info(release["xml"], assembly_id) for d, release in releases.items()}
            for assembly_id, releases in metadata.items()
        }
        _WORK["directory"] = directory_output
        if bool(add_releases) != bool(update_ref_ids):
            raise ValueError("update_ref_ids and add_releases go together")
        _check_releases(metadata, add_releases)
        if add_releases:
            for assembly_id, releases in metadata.items():
                for freeze_date_id, release in releases.items():
                    if (assembly_id, freeze_date_id) not in add_releases:
                        release.pop("gff3", None)
            _WORK["blocks"] = _split_releases(metadata, tuple(update_ref_ids))
            tasks = _add_releases_tasks(
                directory_output, update_ref_ids, add_releases, _WORK["details"], _WORK["blocks"]
            )
            print(f"\nAdd the releases to the models of {len(tasks)} references:")
            _run(_update_reference, tasks, workers)
            if cache_link():
                link_unversioned(directory_output)
            return list(update_ref_ids)
        _WORK["blocks"] = _split_releases(metadata, ref_id_start)
        selected = list(_WORK["blocks"])
        ref_ids = [
            r for r in selected
            if not (skip_existing and (Path(directory_output) / f"{r}.annotations").exists())
        ]
        # The largest first, for a better balance between the workers.
        ref_ids.sort(
            key=lambda r: -sum(len(b) for rs in _WORK["blocks"][r].values() for bs in rs.values() for b in bs)
        )
        print(f"\nBuild and write the models of {len(ref_ids)} references:")
        _run(_update_or_write_reference if update else _write_reference, ref_ids, workers)
        if cache_link():
            link_unversioned(directory_output)
        return selected
    finally:
        _WORK.clear()


def link_unversioned(directory):
    """
    Link each accession without its version to its newest model, e.g., NC_000001 to
    NC_000001.11, for the .annotations and the .sequence (the latter is in the cache directory).
    """
    newest = {}
    for path in Path(directory).glob("*.annotations"):
        name = path.name.removesuffix(".annotations")
        parsed = parse_reference_id(name)
        accession, version = parsed["accession"], parsed["version"]
        # Only the models under their canonical id (not, e.g., nc_000001.11).
        if path.is_symlink() or parsed["id"] != name or not version:
            continue
        if version > newest.get(accession, 0):
            newest[accession] = version
    for accession, version in newest.items():
        for extension in (".annotations", ".sequence"):
            _link(Path(directory), f"{accession}.{version}{extension}", accession + extension)


def retrieve_assemblies(
    directory_input="./ncbi_annotation_releases",
    directory_output="./ncbi_annotation_models",
    directory_index="./ncbi_assembly_index",
    assembly_id_start=None,
    ref_id_start=None,
    downloaded=False,
    write_downloaded=False,
    include_sequence=False,
    workers=1,
    skip_existing=False,
    update=False,
    update_ref_ids=None,
    add_releases=None,
):
    """
    Retrieve the models (including historical transcripts) from the NCBI FTP locations.

    :param directory_input: Where to write the release files.
    :param directory_output: Where to write the annotation (and sequence) files.
    :param directory_index: Where to write the sequences index of each assembly.
    :param assembly_id_start: Restrict only to certain assemblies.
    :param ref_id_start: Restrict only to certain reference ids.
    :param downloaded: The release files are already downloaded in the directory_input.
    :param write_downloaded: Write the release files locally in the in directory_input.
    :param include_sequence: Download also the sequence and write it in the directory_output.
    :param workers: Number of processes building the models.
    :param skip_existing: Skip the references with a model (and sequence) already written (to
        continue a run).
    :param update: Bring the models already written in the directory_output up to date (see
        write_annotation_models).
    :param update_ref_ids: With add_releases, the references whose models to update.
    :param add_releases: Only add these releases to the models of the update_ref_ids (see
        write_annotation_models).
    """
    # Adding releases needs only their GFF3 (the other files of all, for the release details).
    gff3_releases = add_releases or None
    if downloaded:
        metadata = load_metadata(directory_input, assembly_id_start, gff3_releases=gff3_releases)
    else:
        metadata = download_annotation_releases(
            _annotations_urls(), assembly_id_start, gff3_releases
        )
        if write_downloaded:
            write_annotations_releases(metadata, directory_input)

    ref_ids = write_annotation_models(
        metadata, directory_output, ref_id_start, workers=workers, skip_existing=skip_existing,
        update=update,
        update_ref_ids=update_ref_ids,
        add_releases=add_releases,
    )

    write_sequences_index(metadata, directory_index)
    write_references_indices(directory_output, directory_index)

    if include_sequence:
        print("\nDownloading and writing the sequences:")
        for r_id in ref_ids:
            file_path = f"{directory_output}/{r_id}"
            if skip_existing and Path(f"{file_path}.sequence").exists():
                continue
            print(f" - download the sequence for: {r_id}")
            seq = parse(fetch(r_id, "fasta")[0], "fasta")["seq"]
            print(f"  - writing: {file_path}.sequence")
            _write_file(f"{file_path}.sequence", seq)
