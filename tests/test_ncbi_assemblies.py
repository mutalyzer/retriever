import json
import os
from pathlib import Path

import pytest

from mutalyzer_retriever.configuration import settings
from mutalyzer_retriever.reference import (
    get_gene_references_index,
    get_transcript_references_index,
)
from mutalyzer_retriever.retriever import get_gene_references, get_transcript_references
from mutalyzer_retriever.sources import ncbi_assemblies
from mutalyzer_retriever.sources.ncbi_assemblies import (
    _annotation_name,
    _merge,
    _report_info,
    _start_history,
    get_annotation_models,
    get_sequences_index,
    load_metadata,
    merge_assemblies,
    retrieve_assemblies,
    write_annotation_models,
)

from .commons import _get_content, patch_retriever, references


def _expected_model(ref_id):
    p = Path(Path(__file__).parent) / "data" / str(ref_id + ".annotations")
    return json.load(p.open())


def test_ncbi_assemblies_general():
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    )
    models = get_annotation_models(metadata)
    for ref_id in ["NT_113901.1", "NT_167208.1", "NT_167222.1"]:
        assert models["GRCh37"][ref_id] == _expected_model(ref_id)
    assert models["GRCh38"]["NT_167214.1"] == _expected_model("NT_167214.1")
    # tRNA genes in 26.70-26.82 Mb only: two TRNAM-CAU genes (one id, two
    # loci) renamed after 20190607, both kept as history.
    assert models["GRCh38"]["NC_000006.12"] == _expected_model("NC_000006.12")
    # RNU2-2 only: its snRNA NR_199791.1 appears in 20250801, as an ncRNA.
    assert models["GRCh38"]["NC_000011.10"] == _expected_model("NC_000011.10")
    # RMRP only: RNase_MRP_RNA NR_003051.3, replaced by NR_003051.4 in 20250801.
    assert models["GRCh38"]["NC_000009.12"] == _expected_model("NC_000009.12")
    # One gene per ncRNA type not found elsewhere (snoRNA, scaRNA, Y_RNA, ...);
    # NC_000007.14 also has the CFAP144P1 transcribed pseudogene (NR_028347.1).
    for ref_id in ["NC_000003.12", "NC_000014.9", "NC_000005.10", "NC_000007.14"]:
        assert models["GRCh38"][ref_id] == _expected_model(ref_id)
    # MIR21 only: its primary_transcript NR_029493.1, without the mature miRNAs.
    assert models["GRCh38"]["NC_000017.11"] == _expected_model("NC_000017.11")


def test_ncbi_assemblies_restrict_ref_id_grch38():
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")), "GRCh38"
    )
    ref_id = "NT_167214.1"
    models = get_annotation_models(metadata, ref_id_start=ref_id)
    assert models["GRCh38"][ref_id] == _expected_model(ref_id)


def test_ncbi_assemblies_restrict_ref_id():
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    )
    ref_id = "NT_113901.1"
    models = get_annotation_models(metadata, ref_id_start=ref_id)
    assert models["GRCh37"][ref_id] == _expected_model(ref_id)


def test_ncbi_assemblies_restrict_ref_id_and_assembly_id():
    assembly_id = "GRCh37"
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")), assembly_id
    )
    ref_id = "NT_113901.1"
    models = get_annotation_models(metadata, ref_id_start=ref_id)
    assert models[assembly_id][ref_id] == _expected_model(ref_id)


def test_merge_keeps_the_most_recent_copy_first():
    # NM_1.1 (oldest) and NM_1.2 share the protein NP_1.1; the newest release has
    # neither, so the first NP_1.1 found must be the one of NM_1.2.
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, transcript_id):
        transcript = {"id": transcript_id, "type": "mRNA", "location": location(0, 10),
                      "features": [{"id": "NP_1.1", "type": "CDS", "location": location(2, 8)}]}
        gene = {"id": "G", "type": "gene", "location": location(0, 10), "features": [transcript]}
        annotations = {"freeze_date_id": freeze_date_id, "full_assembly_name": "A",
                       "full_assembly_accession": "A.1"}
        return {"id": "REF", "type": "record", "location": location(0, 10),
                "qualifiers": {"annotations": annotations}, "features": [gene]}

    model = release("1", "NM_1.1")
    for freeze_date_id, transcript_id in (("2", "NM_1.2"), ("3", "NM_2.1")):
        newer = release(freeze_date_id, transcript_id)
        _merge(newer, model)
        model = newer
    assert [t["id"] for t in model["features"][0]["features"]] == ["NM_2.1", "NM_1.2", "NM_1.1"]


def test_sequences_index():
    # GRCh38: an alt locus and a fix patch in PRAME_REGION_1, the MUCIN_REGION_1 patch updated in
    # p14 (NW_015148966.1 -> .2), and KI270721.1 without a RefSeq accession in p14 (NT_187376.1 before).
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")), gff3=False
    )
    indices = get_sequences_index(metadata)
    assert sorted(indices) == ["GRCh37", "GRCh38"]
    for assembly_id, index in indices.items():
        p = Path(__file__).parent / "data" / f"{assembly_id}.sequences.json"
        assert index == json.load(p.open())


@pytest.mark.parametrize(
    "xml,expected",
    [
        ("<R><BuildInfo><FreezeDateId>20261107</FreezeDateId><AnnotationName>RS_2026_11</AnnotationName>"
         "</BuildInfo></R>", "RS_2026_11"),
        ("<R><BuildInfo><AnnotationReleaseId>109</AnnotationReleaseId><FreezeDateId>20200228</FreezeDateId>"
         "</BuildInfo></R>", "109.20200228"),
        ("<R><BuildInfo><FreezeDateId>20190906</FreezeDateId></BuildInfo></R>", None),
    ],
)
def test_annotation_name(xml, expected):
    assert _annotation_name(xml) == expected


def test_merge_history():
    # NM_1.1 changes its exons in release 2 (A -> B) and back in release 3 (B -> A); NM_2.1 is
    # only in release 1. Releases: assembly "A", freeze dates "1" to "3".
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, exons, transcript_ids=("NM_1.1",), mismatch=None):
        transcripts = []
        for transcript_id in transcript_ids:
            transcript = {"id": transcript_id, "type": "mRNA", "location": location(0, 100),
                          "features": [{"type": "exon", "location": location(*e)} for e in exons]}
            if mismatch:
                transcript["qualifiers"] = {"sequence_mismatch": True, "sequence_mismatch_details": mismatch}
            transcripts.append(transcript)
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": transcripts}
        annotations = {"freeze_date_id": freeze_date_id, "full_assembly_name": "A",
                       "full_assembly_accession": "A.1"}
        model = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": annotations}, "features": [gene]}
        _start_history(model, "A", freeze_date_id)
        return model

    shape_a = [(0, 10), (20, 30)]
    shape_b = [(0, 10), (40, 50)]
    model = release("1", shape_a, ("NM_1.1", "NM_2.1"))
    newer = release("2", shape_b, mismatch="The RefSeq transcript has 1 substitution")
    _merge(newer, model)
    model = newer
    histories = {t["id"]: t["qualifiers"]["history"] for t in model["features"][0]["features"]}
    assert histories["NM_1.1"] == {
        "releases": {"A": ["1", "2"]},
        "older_shapes": [{"releases": {"A": ["1"]}, "exons": [[0, 10], [20, 30]], "cds": []}],
    }
    assert histories["NM_2.1"] == {"releases": {"A": ["1"]}}  # only in release 1

    newer = release("3", shape_a)
    _merge(newer, model)
    history = newer["features"][0]["features"][0]["qualifiers"]["history"]
    # Back to shape A: release 2 (shape B, with its mismatch) is the older shape now.
    assert history == {
        "releases": {"A": ["1", "2", "3"]},
        "older_shapes": [
            {"releases": {"A": ["2"]}, "exons": [[0, 10], [40, 50]], "cds": [],
             "sequence_mismatch": True,
             "sequence_mismatch_details": "The RefSeq transcript has 1 substitution"}
        ],
    }


def test_merge_history_mismatch_only():
    # The same exons in both releases, but only release 1 reports a sequence mismatch.
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, mismatch=None):
        transcript = {"id": "NM_1.1", "type": "mRNA", "location": location(0, 100),
                      "features": [{"type": "exon", "location": location(0, 10)}]}
        if mismatch:
            transcript["qualifiers"] = {"sequence_mismatch": True, "sequence_mismatch_details": mismatch}
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": [transcript]}
        model = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": {"freeze_date_id": freeze_date_id}}, "features": [gene]}
        _start_history(model, "A", freeze_date_id)
        return model

    model = release("1", mismatch="The RefSeq transcript has 1 substitution")
    newer = release("2")
    _merge(newer, model)
    assert newer["features"][0]["features"][0]["qualifiers"]["history"] == {
        "releases": {"A": ["1", "2"]},
        "older_shapes": [
            {"releases": {"A": ["1"]}, "exons": [[0, 10]], "cds": [],
             "sequence_mismatch": True,
             "sequence_mismatch_details": "The RefSeq transcript has 1 substitution"}
        ],
    }


def test_merge_history_mismatch_without_details():
    # The same exons in both releases; only release 1 has a sequence mismatch, without details
    # (an exception without a Note, e.g., for a few differing bases after the poly-A tail).
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, mismatch):
        transcript = {"id": "NM_1.1", "type": "mRNA", "location": location(0, 100),
                      "features": [{"type": "exon", "location": location(0, 10)}]}
        if mismatch:
            transcript["qualifiers"] = {"sequence_mismatch": True}
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": [transcript]}
        model = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": {"freeze_date_id": freeze_date_id}}, "features": [gene]}
        _start_history(model, "A", freeze_date_id)
        return model

    model = release("1", mismatch=True)
    newer = release("2", mismatch=False)
    _merge(newer, model)
    assert newer["features"][0]["features"][0]["qualifiers"]["history"] == {
        "releases": {"A": ["1", "2"]},
        "older_shapes": [
            {"releases": {"A": ["1"]}, "exons": [[0, 10]], "cds": [], "sequence_mismatch": True}
        ],
    }


def test_retrieve_assemblies_merges_a_shared_reference(tmp_path):
    # NT_113901.1 is in GRCh37 and GRCh38: one file, with the releases and history of both.
    retrieve_assemblies(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")),
        str(tmp_path / "models"),
        str(tmp_path / "index"),
        downloaded=True,
    )
    model = json.load((tmp_path / "models" / "NT_113901.1.annotations").open())
    assert [(r["full_assembly_name"], r["freeze_date_id"]) for r in model["qualifiers"]["annotations"]] == [
        ("GRCh37.p13", "20190906"), ("GRCh37.p13", "20220307"), ("GRCh37.p13", "20240902"),
        ("GRCh38.p13", "20190607"), ("GRCh38.p13", "20211119"), ("GRCh38.p14", "20250801"),
    ]
    transcripts = {t["id"]: t["qualifiers"] for g in model["features"] for t in g.get("features", [])
                   if "history" in t.get("qualifiers", {})}
    # In both assemblies, only in GRCh37 (its newest release kept as the last one seen), only in GRCh38.
    assert transcripts["NR_144628.2"]["history"] == {
        "releases": {"GRCh37": ["20220307"], "GRCh38": ["20211119", "20250801"]}
    }
    assert transcripts["NR_188603.1"]["history"] == {"releases": {"GRCh37": ["20240902"]}}
    assert transcripts["NR_188603.1"]["annotation_added_from"]["freeze_date_id"] == "20240902"
    assert transcripts["NR_187193.1"]["history"] == {"releases": {"GRCh38": ["20250801"]}}


def _assembly_model(assembly_id, releases):
    """A model of REF built from releases [(freeze date id, exons of NM_1.1)] of an assembly."""
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    model = None
    for freeze_date_id, exons in releases:
        transcript = {"id": "NM_1.1", "type": "mRNA", "location": location(0, 100),
                      "features": [{"type": "exon", "location": location(*e)} for e in exons]}
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": [transcript]}
        annotations = {"freeze_date_id": freeze_date_id, "full_assembly_name": assembly_id,
                       "full_assembly_accession": assembly_id}
        newer = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": annotations}, "features": [gene]}
        _start_history(newer, assembly_id, freeze_date_id)
        if model:
            _merge(newer, model)
        model = newer
    model["qualifiers"]["annotations"] = [
        {"freeze_date_id": d, "full_assembly_name": assembly_id, "full_assembly_accession": assembly_id}
        for d, _ in releases
    ]
    return model


def test_merge_assemblies_keeps_the_older_shapes_of_both():
    # NM_1.1 in B: [0, 10] in release 2, [0, 20] in release 4; in A: [0, 20] in release 1.
    merged = merge_assemblies({
        "A": {"REF": _assembly_model("A", [("1", [(0, 20)])])},
        "B": {"REF": _assembly_model("B", [("2", [(0, 10)]), ("4", [(0, 20)])])},
    })
    transcript = merged["REF"]["features"][0]["features"][0]
    assert transcript["qualifiers"]["history"] == {
        "releases": {"A": ["1"], "B": ["2", "4"]},
        "older_shapes": [{"releases": {"B": ["2"]}, "exons": [[0, 10]], "cds": []}],
    }


def test_merge_assemblies_same_newest_release():
    # A and B both have release 3, with different exons: the result does not depend on the order.
    def merged(order):
        models = {
            "A": {"REF": _assembly_model("A", [("3", [(0, 10)])])},
            "B": {"REF": _assembly_model("B", [("3", [(0, 20)])])},
        }
        return merge_assemblies({a: models[a] for a in order})["REF"]

    assert merged(["A", "B"]) == merged(["B", "A"])


# pytest runs threads of its own; the retriever CLI process forking the workers has only one.
@pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")
@pytest.mark.parametrize("workers", [1, 2])
def test_write_annotation_models(tmp_path, workers):
    # Releases split once and the references built one at a time: the same models as
    # get_annotation_models and merge_assemblies give.
    releases = str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    expected = merge_assemblies(get_annotation_models(load_metadata(releases)))
    written = write_annotation_models(load_metadata(releases), str(tmp_path), workers=workers)
    assert sorted(written) == sorted(expected)
    for ref_id, model in expected.items():
        assert json.load((tmp_path / f"{ref_id}.annotations").open()) == model


def test_write_annotation_models_skip_existing(tmp_path):
    releases = str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    (tmp_path / "NT_113901.1.annotations").write_text("{}")
    selected = write_annotation_models(load_metadata(releases), str(tmp_path), skip_existing=True)
    assert "NT_113901.1" in selected and len(selected) == 12
    assert (tmp_path / "NT_113901.1.annotations").read_text() == "{}"
    assert len(list(tmp_path.glob("*.annotations"))) == 12 and not list(tmp_path.glob("*.tmp"))


def test_retrieve_assemblies_skip_existing_sequences(tmp_path, monkeypatch):
    # Interrupted during the sequences: the run continued writes only the missing ones.
    monkeypatch.setattr(ncbi_assemblies, "fetch", lambda r_id, _: (r_id, "fasta"))
    monkeypatch.setattr(ncbi_assemblies, "parse", lambda r_id, _: {"seq": f"sequence of {r_id}"})
    releases = str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    models = tmp_path / "models"
    write_annotation_models(load_metadata(releases), str(models))
    (models / "NT_113901.1.sequence").write_text("ACGT")
    retrieve_assemblies(
        releases, str(models), str(tmp_path / "index"), downloaded=True, include_sequence=True,
        skip_existing=True,
    )
    assert (models / "NT_113901.1.sequence").read_text() == "ACGT"
    assert len(list(models.glob("*.sequence"))) == 12
    assert (models / "NC_000003.12.sequence").read_text() == "sequence of NC_000003.12"


def test_write_annotation_models_clears_work_after_failure(tmp_path, monkeypatch):
    # A failed write still frees the split releases.
    def fail_write(ref_id):
        assert ref_id in ncbi_assemblies._WORK["blocks"]
        raise OSError("write failed")

    monkeypatch.setattr(ncbi_assemblies, "_write_reference", fail_write)
    releases = Path(__file__).parent / "data" / "annotation_releases"
    with pytest.raises(OSError, match="write failed"):
        write_annotation_models(load_metadata(releases), tmp_path)
    assert not ncbi_assemblies._WORK


def _releases(*keep):
    """The test releases (assembly id, freeze date id) to keep."""
    metadata = load_metadata(str(Path(__file__).parent.joinpath("data/annotation_releases/")))
    for assembly_id in list(metadata):
        for freeze_date_id in list(metadata[assembly_id]):
            if (assembly_id, freeze_date_id) not in keep:
                del metadata[assembly_id][freeze_date_id]
        if not metadata[assembly_id]:
            del metadata[assembly_id]
    return metadata


G37 = [("GRCh37", "20190906"), ("GRCh37", "20220307"), ("GRCh37", "20240902")]
G38 = [("GRCh38", "20190607"), ("GRCh38", "20211119"), ("GRCh38", "20250801")]


def _assert_same_files(directory_1, directory_2):
    assert sorted(p.name for p in directory_1.iterdir()) == sorted(p.name for p in directory_2.iterdir())
    for path in directory_1.iterdir():
        assert path.read_text() == (directory_2 / path.name).read_text()


@pytest.mark.parametrize(
    "steps",
    [
        [G37 + G38],
        [G38[:1], G38[:2], G38],
        [G37[:1], G37],
        # NT_113901.1, in both, with GRCh38 the newest: the next GRCh38 release.
        [G37[:1] + G38[:2], G37[:1] + G38],
        # NT_113901.1, only in GRCh37 first: GRCh38 merged as the newest assembly.
        [G37, G37 + G38],
        # NT_113901.1 built again: with GRCh37 the newest, a GRCh38 release.
        [[r for r in G37 + G38 if r != G38[-1]], G37 + G38],
        # NT_113901.1 built again: older releases.
        [G38, G37 + G38],
    ],
)
def test_write_annotation_models_update(tmp_path, steps):
    # Updated with other releases: the same models as a full build.
    for releases in steps:
        write_annotation_models(_releases(*releases), str(tmp_path / "update"), update=True)
    write_annotation_models(_releases(*steps[-1]), str(tmp_path / "full"))
    _assert_same_files(tmp_path / "full", tmp_path / "update")


def test_write_annotation_models_update_one_behind(tmp_path):
    # Only NT_167208.1 (GRCh37) behind: NT_113901.1, with all the GRCh37 releases, untouched.
    write_annotation_models(_releases(*G37, *G38), str(tmp_path / "full"))
    write_annotation_models(_releases(*G37, *G38), str(tmp_path / "update"))
    write_annotation_models(_releases(*G37[:2]), str(tmp_path / "update"), "NT_167208.1")
    write_annotation_models(_releases(*G37, *G38), str(tmp_path / "update"), update=True)
    _assert_same_files(tmp_path / "full", tmp_path / "update")


def test_write_annotation_models_update_missing_models(tmp_path):
    # Only one model written before: the others are built.
    write_annotation_models(_releases(*G38), str(tmp_path / "full"))
    write_annotation_models(_releases(*G38), str(tmp_path / "update"), "NC_000017.11")
    write_annotation_models(_releases(*G38), str(tmp_path / "update"), update=True)
    _assert_same_files(tmp_path / "full", tmp_path / "update")


def test_write_annotation_models_add_releases(tmp_path):
    # Only the models of the references given are updated, as a full build.
    write_annotation_models(_releases(*G38), str(tmp_path / "full"))
    write_annotation_models(_releases(*G38[:2]), str(tmp_path / "update"))
    older = {p.name: p.read_text() for p in (tmp_path / "update").iterdir()}
    ref_ids = ["NC_000006.12", "NT_113901.1"]
    write_annotation_models(
        _releases(*G38), str(tmp_path / "update"), update_ref_ids=ref_ids, add_releases=G38[2:]
    )
    for path in (tmp_path / "update").iterdir():
        if path.name.removesuffix(".annotations") in ref_ids:
            assert path.read_text() == (tmp_path / "full" / path.name).read_text()
        else:
            assert path.read_text() == older[path.name]


def test_write_annotation_models_add_releases_without_model(tmp_path):
    write_annotation_models(_releases(*G38[:2]), str(tmp_path))
    with pytest.raises(ValueError, match="NC_000017.11: no model"):
        write_annotation_models(
            _releases(*G38), str(tmp_path), update_ref_ids=["NC_000017.11"], add_releases=G38[2:]
        )


@pytest.mark.parametrize(
    "older",
    [
        # NT_113901.1 with GRCh37 the newest: a GRCh38 release.
        [r for r in G37 + G38 if r != G38[-1]],
        # Older releases.
        G38,
    ],
)
def test_write_annotation_models_add_releases_needs_a_full_build(tmp_path, older):
    write_annotation_models(_releases(*older), str(tmp_path))
    written = {p.name: p.read_text() for p in tmp_path.iterdir()}
    with pytest.raises(ValueError, match="NT_113901.1: cannot add .* it needs a full build"):
        write_annotation_models(
            _releases(*G37, *G38), str(tmp_path), update_ref_ids=["NT_113901.1"],
            add_releases=[r for r in G37 + G38 if r not in older],
        )
    assert {p.name: p.read_text() for p in tmp_path.iterdir()} == written



@pytest.mark.parametrize("add", [False, True])
def test_write_annotation_models_release_without_gff3(tmp_path, add):
    # The release would be recorded in the models without its transcripts.
    write_annotation_models(_releases(*G38[:2]), str(tmp_path))
    written = {p.name: p.read_text() for p in tmp_path.iterdir()}
    metadata = _releases(*G38)
    del metadata["GRCh38"]["20250801"]["gff3"]
    options = {"update_ref_ids": ["NT_113901.1"], "add_releases": G38[2:]} if add else {"update": True}
    with pytest.raises(ValueError, match=r"without their GFF3 data: \[\('GRCh38', '20250801'\)\]"):
        write_annotation_models(metadata, str(tmp_path), **options)
    assert {p.name: p.read_text() for p in tmp_path.iterdir()} == written


def test_load_metadata_gff3_releases():
    directory = Path(__file__).parent / "data" / "annotation_releases"
    metadata = load_metadata(directory, gff3_releases=G38[2:])
    assert [(a, d) for a, ds in metadata.items() for d, r in ds.items() if "gff3" in r] == G38[2:]
    assert all("xml" in r for ds in metadata.values() for r in ds.values())


def test_download_annotation_releases_gff3_releases(monkeypatch):
    directory = Path(__file__).parent / "data" / "annotation_releases"
    xmls = {d: next(directory.glob(f"GRCh38__{d}__*.xml")).read_bytes() for _, d in G38[1:]}
    downloaded = []

    def download(url):
        downloaded.append(url)
        return xmls[url.split("/")[0]] if url.endswith(".xml") else b"content"

    monkeypatch.setattr(ncbi_assemblies, "download_ncbi_releases_file", download)
    urls = {"GRCh38": [(f"{d}/a_genomic.gff.gz", f"{d}/a.xml") for _, d in G38[1:]]}
    metadata = ncbi_assemblies.download_annotation_releases(urls, gff3_releases=G38[2:])

    assert [u for u in downloaded if u.endswith(".gz")] == ["20250801/a_genomic.gff.gz"]
    assert "gff3" not in metadata["GRCh38"]["20211119"]
    assert metadata["GRCh38"]["20250801"]["gff3"] == b"content"


def test_retrieve_assemblies_add_releases(tmp_path, monkeypatch):
    # Only the GFF3 of the releases added is read; the models as a full build.
    directory = Path(__file__).parent / "data" / "annotation_releases"
    write_annotation_models(_releases(*G37, *G38), str(tmp_path / "full"))
    write_annotation_models(_releases(*G37, *G38[:2]), str(tmp_path / "update"))
    loaded = []

    def load(*args, **kwargs):
        metadata = load_metadata(*args, **kwargs)
        loaded.extend((a, d) for a, ds in metadata.items() for d, r in ds.items() if "gff3" in r)
        return metadata

    monkeypatch.setattr(ncbi_assemblies, "load_metadata", load)
    retrieve_assemblies(
        str(directory), str(tmp_path / "update"), str(tmp_path / "index"), downloaded=True,
        update_ref_ids=["NC_000006.12"], add_releases=G38[2:],
    )
    assert loaded == G38[2:]
    path = "NC_000006.12.annotations"
    assert (tmp_path / "update" / path).read_text() == (tmp_path / "full" / path).read_text()


def test_report_info_assembly():
    # A report with several assemblies (e.g., RS_2026_11): the one of the assembly id.
    xml = (
        "<Report><BuildInfo><FreezeDateId>20261107</FreezeDateId></BuildInfo><AssembliesReport>"
        "<FullAssembly><Name>GRCh38.p14</Name><Accession>GCF_000001405.40</Accession></FullAssembly>"
        "<FullAssembly><Name>T2T-CHM13v2.0</Name><Accession>GCF_009914755.1</Accession></FullAssembly>"
        "</AssembliesReport></Report>"
    )
    assert _report_info(xml, "T2T-CHM13v2")["full_assembly_accession"] == "GCF_009914755.1"
    assert _report_info(xml, "GRCh38")["full_assembly_name"] == "GRCh38.p14"


def test_link_unversioned(tmp_path):
    for name in ["NC_000001.10", "NC_000001.11", "NC_012920.1"]:
        (tmp_path / f"{name}.annotations").write_text("{}")

    ncbi_assemblies.link_unversioned(tmp_path)
    ncbi_assemblies.link_unversioned(tmp_path)  # Again, e.g., after an update.

    links = {p.name: os.readlink(p) for p in tmp_path.iterdir() if p.is_symlink()}
    assert links == {
        "NC_000001.annotations": "NC_000001.11.annotations",
        "NC_000001.sequence": "NC_000001.11.sequence",
        "NC_012920.annotations": "NC_012920.1.annotations",
        "NC_012920.sequence": "NC_012920.1.sequence",
    }
    assert len(list(tmp_path.iterdir())) == 7


def test_link_unversioned_ascii_versions(tmp_path):
    (tmp_path / "NC_000001.11.annotations").write_text("{}")
    (tmp_path / "NC_000001.².annotations").write_text("{}")

    ncbi_assemblies.link_unversioned(tmp_path)

    assert os.readlink(tmp_path / "NC_000001.annotations") == "NC_000001.11.annotations"


def test_link_unversioned_canonical_names_only(tmp_path):
    # A file under another id than the canonical one is not a model to link to.
    (tmp_path / "NC_000001.10.annotations").write_text("{}")
    (tmp_path / "nc_000001.11.annotations").write_text("{}")

    ncbi_assemblies.link_unversioned(tmp_path)

    assert os.readlink(tmp_path / "NC_000001.annotations") == "NC_000001.10.annotations"


def test_write_references_indices_without_models(tmp_path):
    # E.g., a mistyped --models path: the existing indices are kept.
    (tmp_path / "GRCh38.sequences.json").write_text(json.dumps(
        {"assembly_id": "GRCh38", "sequences": {"NC_000011.10": {"releases": ["1"]}}}))
    (tmp_path / "gene_references.json").write_text('{"SDHD": []}\n')
    with pytest.raises(ValueError):
        ncbi_assemblies.write_references_indices(tmp_path / "missing", tmp_path)
    assert (tmp_path / "gene_references.json").read_text() == '{"SDHD": []}\n'
    assert not (tmp_path / "transcript_references.json").exists()


def test_write_references_indices(tmp_path, monkeypatch):
    def model(ref_id, *transcripts):
        genes = [{"id": f"G{i}", "type": "gene", "features": [t]} for i, t in enumerate(transcripts)]
        (tmp_path / f"{ref_id}.annotations").write_text(json.dumps({"id": ref_id, "features": genes}))

    model(
        "NC_000011.10",
        {"id": "NM_053005.5", "type": "mRNA", "qualifiers": {"partial": True, "sequence_mismatch": True}},
        {"id": "NM_000001.1", "type": "mRNA", "qualifiers": {"history": {"releases": {"GRCh38": ["1", "2"]}}}},
        # Only in older releases (e.g., NM_182705.2), its tag is not passed on.
        {"id": "NM_000002.1", "type": "mRNA", "qualifiers": {
            "annotation_added_from": {}, "tag": ["MANE Select"], "history": {"releases": {"GRCh38": ["1"]}}}},
    )
    model("NW_025791792.1", {"id": "NM_053005.5", "type": "mRNA", "qualifiers": {
        "sequence_mismatch": True, "sequence_mismatch_details": "2 substitutions", "tag": ["MANE Select"]}})
    # Only the CDS is partial.
    model("NT_2.1", {"id": "NM_000001.1", "type": "mRNA", "features": [
        {"id": "NP_000001.1", "type": "CDS", "qualifiers": {"partial": True}}]})
    # On both assemblies, only in the newest GRCh37 release: tag kept.
    (tmp_path / "NT_3.1.annotations").write_text(json.dumps({"id": "NT_3.1", "features": [
        {"id": "G9", "type": "gene", "features": [{"id": "NM_000003.1", "type": "mRNA", "qualifiers": {
            "tag": ["MANE Select"], "history": {"releases": {"GRCh37": ["7"]}}}}]}]}))
    index = {"assembly_id": "GRCh38", "sequences": {
        "NC_000011.10": {"releases": ["1", "2"]}, "NW_025791792.1": {}, "NT_3.1": {"releases": ["2"]}}}
    # The assemblies come from the sequences indices.
    with pytest.raises(ValueError):
        ncbi_assemblies.write_references_indices(tmp_path, tmp_path)
    (tmp_path / "GRCh38.sequences.json").write_text(json.dumps(index))
    (tmp_path / "GRCh37.sequences.json").write_text(json.dumps(
        {"assembly_id": "GRCh37", "sequences": {"NT_3.1": {"releases": ["7"]}}}))

    ncbi_assemblies.write_references_indices(tmp_path, tmp_path)

    monkeypatch.setitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(tmp_path))
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: None)
    get_transcript_references_index.cache_clear()
    assert get_transcript_references("NM_053005.5") == [
        {"id": "NC_000011.10", "assemblies": ["GRCh38"], "partial": True, "differences": "differences"},
        {"id": "NW_025791792.1", "assemblies": ["GRCh38"], "differences": "2 substitutions",
         "tag": "MANE Select"},
    ]
    assert get_transcript_references("NM_000001.1") == [
        {"id": "NC_000011.10", "assemblies": ["GRCh38"]},
        {"id": "NT_2.1", "assemblies": [], "partial": True},
    ]
    assert get_transcript_references("NM_000002.1") == [
        {"id": "NC_000011.10", "assemblies": ["GRCh38"], "last_annotation_release": {"GRCh38": "1"}}
    ]
    assert get_transcript_references("NM_000003.1") == [
        {"id": "NT_3.1", "assemblies": ["GRCh37", "GRCh38"], "tag": "MANE Select",
         "last_annotation_release": {"GRCh38": None}}
    ]
    assert list(json.loads((tmp_path / "transcript_references.json").read_text())) == [
        "NM_000001.1", "NM_000002.1", "NM_000003.1", "NM_053005.5"
    ]
    get_transcript_references_index.cache_clear()

    get_gene_references_index.cache_clear()
    assert get_gene_references("G0") == [
        {"id": "NC_000011.10", "assemblies": ["GRCh38"],
         "transcripts": [{"id": "NM_053005.5", "type": "mRNA", "partial": True}]},
        {"id": "NT_2.1", "assemblies": [], "transcripts": [{"id": "NM_000001.1", "type": "mRNA", "partial": True}]},
        {"id": "NW_025791792.1", "assemblies": ["GRCh38"],
         "transcripts": [{"id": "NM_053005.5", "type": "mRNA", "tag": "MANE Select"}]},
    ]
    # Also the transcripts only in older releases.
    assert get_gene_references("G2") == [
        {"id": "NC_000011.10", "assemblies": ["GRCh38"],
         "transcripts": [{"id": "NM_000002.1", "type": "mRNA", "last_annotation_release": {"GRCh38": "1"}}]}
    ]
    assert get_gene_references("G9") == [
        {"id": "NT_3.1", "assemblies": ["GRCh37", "GRCh38"],
         "transcripts": [{"id": "NM_000003.1", "type": "mRNA", "tag": "MANE Select", "last_annotation_release": {"GRCh38": None}}]}
    ]
    assert get_gene_references("G3") == []
    get_gene_references_index.cache_clear()
