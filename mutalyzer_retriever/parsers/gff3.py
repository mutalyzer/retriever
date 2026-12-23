"""
Module for gff files parsing.

GFF3 specifications:
- Official:
  - [1] https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
- NCBI:
  - [2]: ftp://ftp.ncbi.nlm.nih.gov/genomes/README_GFF3.txt
  - https://www.ncbi.nlm.nih.gov/genbank/genomes_gff/
- Ensembl:
  - ftp://ftp.ensembl.org/pub/release-98/gff3/homo_sapiens/README

Download ftp:
- ftp://ftp.ensembl.org/pub/current_gff3/homo_sapiens/
- ftp://ftp.ensembl.org/pub/release-98/gff3/homo_sapiens/

Sequence Ontology Feature Annotation (SOFA):
- http://www.sequenceontology.org/so_wiki/index.php/FAQ

Notes:
    - GFF files have 9 columns, not explicitly mentioned in the file, tab
    delimited, with the following order: seqid, source, type, start, end,
    score, strand, phase, and attributes.
    - According to the official specifications, there can be multiple parents
    for one entry, e.g., for exons. However, it seems like NCBI does not adhere
    to this practice.
    - Multiple entries can have the same parent.
    - There are entries with no parents.
    - '#' is used for comments.
    - mRNA and gene ID fields in the attributes column are unique.
    - CDS ID fields in the attributes column are not unique. However, the CDS
    entries with the same ID are part of the same protein. They are split like
    this in the same manner as the exons are.
"""

import io
import re

from BCBio.GFF import GFFParser
from Bio.SeqUtils import seq1

from ..util import get_range, make_location

# Examples are test references, as reference(selector): the NC_0000 ones in
# tests/data/annotation_releases, all others in tests/data.

# Transcript types in the model.
TRANSCRIPT_TYPES = ("mRNA", "ncRNA")

# Gene feature types, kept as such in the model (pseudogenes too, as by HGNC).
GENE_TYPES = (
    "gene",  # NG_012337.1(SDHD), ENSG00000141510
    "ncRNA_gene",  # ENSG00000147889(ENSG00000240498)
    "pseudogene",  # NR_163594.1(NR_163594.1), NC_000007.14(NR_028347.1)
)

# Non-coding RNA feature types, including source specific spellings.
NCRNA_TYPES = (
    "lnc_RNA",  # NG_007485.1(NR_003529.3), ENSG00000141510(ENST00000505014)
    "lncRNA",  # PV394717.1(PV394717.1), PZ268039.1(PZ268039.1)
    "tRNA",  # NC_012920.1(TRNF)
    "rRNA",  # NC_012920.1(RNR1)
    "snRNA",  # NG_008047.2(NR_023317.1), ENST00000383925
    "snoRNA",  # NC_000003.12(NR_002582.1)
    "miRNA",  # ENSG00000284190(ENST00000362134)
    "scaRNA",  # NC_000003.12(NR_003001.1)
    "antisense_RNA",  # NC_000003.12(NR_148359.2)
    "RNase_MRP_RNA",  # NC_000009.12(NR_003051.4)
    "RNase_P_RNA",  # NC_000014.9(NR_002312.1)
    "telomerase_RNA",  # NC_000003.12(NR_001566.3)
    "Y_RNA",  # NC_000007.14(NR_001571.2)
    "vault_RNA",  # NC_000005.10(NR_030583.3)
    "scRNA",  # NC_000014.9(NR_002715.1)
    "piRNA",  # NR_055330.1 (C. elegans)
    "pseudogenic_transcript",  # In ENST00000642887 (Ensembl)
    "unconfirmed_transcript",  # ENST00000456687 (Ensembl, biotype TEC)
    "processed_transcript",  # ENST00000642887 (Ensembl)
    "precursor_RNA",  # NG_012232.1(NR_031646.1), miRNA precursor
    "primary_transcript",  # NC_000017.11(NR_029493.1) in NCBI annotation releases
    "ncRNA",  # NC_001806.2(HHV1gp00s01)
)
# Only kept under a gene (e.g. not the p53 pre-mRNA in X54156.1).
PRECURSOR_TYPES = ("precursor_RNA", "primary_transcript")

CONSIDERED_TYPES = (
    *GENE_TYPES,
    "mRNA",  # NG_012337.1(NM_003002.2), ENSG00000141510(ENST00000413465)
    "exon",  # In NG_012337.1(NM_003002.2), ENSG00000141510(ENST00000413465)
    "CDS",  # NG_012337.1(NP_002993.1), ENSG00000141510(ENSP00000410739)
    *NCRNA_TYPES,
    "polypeptide",  # NP_060665.3(NP_060665.3)
    "transcript",  # NG_008047.2(NR_126035.2), ENSG00000141510(ENST00000574684)
)
QUALIFIERS = {
    **{
        t: {
            "Name": "name",
            "gene_synonym": "synonym",
            "version": "version",
            "assembly_name": "assembly_name",
        }
        for t in GENE_TYPES
    },
    "region": {
        "organism": "organism",
        "mol_type": "mol_type",
        "chromosome": "chromosome",
        "map": "map",
        "Dbxref": "dbxref",
        "Is_circular": "is_circular",
        "transl_table": "transl_table",  # This may be dead, we need to check it.
        "Name": "name",
        "genome": "genome",
    },
    "CDS": {
        "version": "version",  # Ensembl, e.g., ENSP00000307101 version 5
        "transl_except": "translation_exception",
        "exception": "exception",
        "transl_table": "translation_table",
        "pseudo": "pseudo",
        "partial": "partial",
    },
    # exception/Note: NCBI marks a placement that differs from the transcript record,
    # e.g. "annotated by transcript or proteomic data" + "The RefSeq transcript has 2 substitutions".
    # Turned into sequence_mismatch(_details) with parse(sequence_mismatch=True), else dropped.
    "mRNA": {
        "version": "version",
        "assembly_name": "assembly_name",
        "tag": "tag",
        "exception": "exception",
        "Note": "note",
        "partial": "partial",
    },
    "transcript": {
        "version": "version",
        "assembly_name": "assembly_name",
        "tag": "tag",
        "biotype": "biotype",  # mostly for Ensembl
        "gbkey": "gbkey",  # mostly for NCBI
        "exception": "exception",
        "Note": "note",
        "partial": "partial",
    },
    # Biotype from Ensembl, e.g., Mt_tRNA, lncRNA, processed_transcript.
    **{
        t: {
            "version": "version",
            "assembly_name": "assembly_name",
            "biotype": "biotype",
            "exception": "exception",
            "Note": "note",
            "partial": "partial",
        }
        for t in NCRNA_TYPES
    },
    "polypeptide": {"gbkey": "gbkey", "product": "product"},
}
SO_IDS = {
    "gene": "SO:0000704",
    "mRNA": "SO:0000234",
    "ncRNA": "SO:0000655",
    "exon": "SO:0000147",
    "CDS": "SO:0000316",
}


def _get_feature_id(feature):
    if feature.type in GENE_TYPES:
        if feature.qualifiers.get("gene_id"):
            return feature.qualifiers["gene_id"][0]
        if feature.qualifiers.get("Name"):
            return feature.qualifiers["Name"][0]
        if (
            feature.qualifiers.get("description")
            and " " not in feature.qualifiers["description"][0]
        ):
            # Short gene codes with no Name (e.g. NC_011507.2's VP1); free-text
            # descriptions are excluded by the whitespace check.
            return feature.qualifiers["description"][0]
    elif feature.type in ["mRNA", "transcript", *NCRNA_TYPES]:
        # Fall back to the GFF3 local id, stripped of NCBI's "rna-" prefix,
        # unless it's of this form "rna-NC_...:1..69", unusable in HGVS
        if feature.qualifiers.get("transcript_id"):
            return feature.qualifiers["transcript_id"][0]
        if feature.id and ":" not in feature.id:
            if feature.id.startswith("rna-"):
                return feature.id[len("rna-"):]
            return feature.id
    elif feature.type == "CDS":
        # As for transcripts, fall back to the GFF3 local id, stripped of the
        # "cds-" prefix (no protein_id: pseudo in L78833.1, rearrangement in
        # NG_000016.1).
        if feature.qualifiers.get("protein_id"):
            return feature.qualifiers["protein_id"][0]
        if feature.id and ":" not in feature.id:
            if feature.id.startswith("cds-"):
                return feature.id[len("cds-"):]
            return feature.id
    elif feature.type == "exon":
        if feature.qualifiers.get("exon_id"):
            return feature.qualifiers["exon_id"][0]
        if feature.id:
            return feature.id
    elif feature.type == "polypeptide":
        return feature.id.split("-")[1].split(":")[0]


def _merge_split_features(features):
    """
    Merge the lines sharing a GFF3 ID into a single feature, as the GFF3
    specification defines them as one discontinuous feature (e.g., the two
    NS1 gene lines in LC832987.1). The GFF3 parser keeps them apart.
    https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
    (the ID attribute in Column 9: "attributes").

    Keep CDS slices separate here so their boundaries remain available for
    ribosomal slippage handling and exon reconstruction. CDS merging is
    handled by _combine_cdses() and _add_split_cds_exons(). Exon lines
    are left apart as well: an exon is a single interval, so lines sharing an
    exon ID are not merged into a span that would include the gap between them.
    """
    merged = []
    by_id = {}
    for feature in features:
        gff3_id = None
        if feature.type not in ("CDS", "exon"):
            gff3_id = feature.qualifiers.get("ID", [None])[0]
        if gff3_id in by_id:
            first = by_id[gff3_id]
            first.location = first.location + feature.location
            first.sub_features.extend(feature.sub_features)
            continue
        if gff3_id:
            by_id[gff3_id] = feature
        merged.append(feature)
    for feature in merged:
        if feature.sub_features:
            feature.sub_features = _merge_split_features(feature.sub_features)
    return merged


def _add_split_cds_exons(features):
    """
    For a gene with no transcript and one CDS split over non-overlapping
    slices (e.g., NS1 in LC832987.1), create an exon for each slice and
    combine the CDS into a single span. This preserves the splice structure
    while representing the CDS as a span, as _combine_cdses() does for mRNA.
    Slices annotated with ribosomal slippage are left unchanged. The gene's
    own exons are kept instead when they cover all the slices (e.g., with the
    UTRs of HLA-A in PZ706538.1).
    """
    for gene in features:
        if gene["type"] != "gene":
            continue
        children = gene.get("features", [])
        cdses = [c for c in children if c["type"] == "CDS"]
        if (
            len(cdses) < 2
            or len({c.get("id") for c in cdses}) != 1
            or not cdses[0].get("id")
            or any(c["type"] in TRANSCRIPT_TYPES for c in children)
            or any(
                (c.get("qualifiers") or {}).get("exception") == "ribosomal slippage"
                for c in cdses
            )
        ):
            continue
        slices = sorted(get_range(c) for c in cdses)
        if any(a[1] > b[0] for a, b in zip(slices, slices[1:])):
            continue
        strand = cdses[0]["location"].get("strand")
        cds = cdses[0]
        _combine_partial(cds, cdses)
        cds["location"] = make_location(slices[0][0], slices[-1][1], strand)
        _combine_translation_exceptions(cds, cdses)
        exons = [c for c in children if c["type"] == "exon"]
        exon_ranges = [get_range(e) for e in exons]
        if not all(
            any(e_start <= start and end <= e_end for e_start, e_end in exon_ranges)
            for start, end in slices
        ):
            exons = [
                {
                    "type": "exon",
                    "location": make_location(start, end, strand),
                    "id": f"exon-{cds['id']}-{i}",
                }
                for i, (start, end) in enumerate(slices, start=1)
            ]
        others = [c for c in children if c["type"] not in ("CDS", "exon")]
        gene["features"] = others + exons + [cds]


def _combine_partial(cds, cdses):
    """Mark `cds` partial if any of its `cdses` slices is."""
    if any((c.get("qualifiers") or {}).get("partial") for c in cdses):
        cds["qualifiers"] = {**(cds.get("qualifiers") or {}), "partial": True}


def _combine_translation_exceptions(cds, cdses):
    """
    Collect translation exceptions from all `cdses` slices on `cds`, removing duplicates.
    """
    exceptions = []
    for c in cdses:
        qualifiers = c.get("qualifiers") or {}
        for e in qualifiers.get("translation_exception", {}).get("exceptions", []):
            if e not in exceptions:
                exceptions.append(e)
    if exceptions:
        cds.setdefault("qualifiers", {})["translation_exception"] = {
            "exceptions": exceptions
        }


def _combine_cdses(mrna):
    """
    Combine all the cds features into a single one.
    """
    positions = []
    exons = []
    cdses = []
    for feature in mrna["features"]:
        if feature["type"] == "CDS":
            positions.extend(get_range(feature))
            cdses.append(feature)
        elif feature["type"] == "exon":
            exons.append(feature)
    positions = sorted(positions)
    for feature in mrna["features"]:
        if feature["type"] == "CDS":
            _combine_partial(feature, cdses)
            feature["location"]["start"]["position"] = positions[0]
            feature["location"]["end"]["position"] = positions[-1]
            _combine_translation_exceptions(feature, cdses)
            mrna["features"] = exons + [feature]
            return


def _extract_translation_exception(translation_exception):
    output = []

    if isinstance(translation_exception, str):
        translation_exception = [translation_exception]

    for t_e in translation_exception:
        pos, aa = t_e.strip("()").rsplit(",", 1)

        strand = -1 if "complement" in pos else 1
        # A codon split by an intron is given as join(...) of several parts.
        positions = [int(p) for p in re.findall(r"\d+", pos.split(":", 1)[1])]
        pos_start = min(positions) - 1
        pos_end = max(positions) if len(positions) > 1 else None

        if ":" in aa:
            aa = aa.split(":")[1]
        elif "=" in aa:
            aa = aa.split("=")[1]

        output.append(
            {
                "location": make_location(pos_start, pos_end, strand),
                "amino_acid": seq1(aa),
            }
        )
    return output


def _extract_special_qualifiers(qs):
    for q in qs:
        if q == "translation_exception":
            qs[q] = {"exceptions": _extract_translation_exception(qs[q])}
    for flag in ("partial", "pseudo"):
        if flag in qs:
            qs[flag] = qs[flag] == "true"


def _get_qualifiers(feature):
    q = feature.qualifiers
    t = feature.type
    if feature.type in QUALIFIERS.keys():
        # Tags are always a list: Ensembl gives several, NCBI usually one.
        qs = {
            QUALIFIERS[t][k]: q[k] if k == "tag" else q[k][0] if len(q[k]) == 1 else q[k]
            for k in q.keys()
            if k in QUALIFIERS[t].keys()
        }
        if t in GENE_TYPES:
            if q.get("Dbxref"):
                for dbxref_entry in q["Dbxref"]:
                    if "HGNC" in dbxref_entry:
                        qs["HGNC"] = dbxref_entry.split(":")[-1]
        if t in ["mRNA", "CDS"]:
            if q.get("Dbxref"):
                for dbxref_entry in q["Dbxref"]:
                    if "Ensembl" in dbxref_entry:
                        qs["Ensembl"] = dbxref_entry.split(":")[-1]
        if t in NCRNA_TYPES and "biotype" not in qs:
            # NCBI has no biotype qualifier; the type itself already names
            # the RNA class, so use it as the closest equivalent to Ensembl.
            qs["biotype"] = t
        elif t == "transcript" and "biotype" not in qs and qs.get("gbkey"):
            # "transcript" is generic, unlike the types above, so the type itself is
            # not informative; gbkey (e.g. misc_RNA) is NCBI's closest equivalent to
            # Ensembl's biotype here.
            qs["biotype"] = qs["gbkey"]
        _extract_special_qualifiers(qs)
        return qs


def _is_ncbi_ncrna_transcript(feature):
    # misc_RNA + NR_/XR_ accession confidently non-coding.
    gbkey = feature.qualifiers.get("gbkey", [None])[0]
    transcript_id = feature.qualifiers.get("transcript_id", [None])[0]
    return (
        gbkey in ["misc_RNA"]
        and transcript_id is not None
        and transcript_id.startswith(("NR_", "XR_"))
    )


def _get_feature_type(feature):
    if feature.type in ["gene"]:
        return "gene"
    if feature.type in ["mRNA"]:
        return "mRNA"
    if feature.type in NCRNA_TYPES:
        return "ncRNA"
    if feature.type in ["exon"]:
        return "exon"
    if feature.type in ["CDS"]:
        return "CDS"
    if feature.type == "transcript" and feature.qualifiers.get("biotype", [None])[
        0
    ] in ["protein_coding_CDS_not_defined"]:
        # Ensembl coding, but CDS just not annotated yet. Other (bio)types stay "transcript".
        return "mRNA"
    if feature.type == "transcript" and _is_ncbi_ncrna_transcript(feature):
        return "ncRNA"
    return feature.type


def _get_feature_model(feature, considered_types=CONSIDERED_TYPES):
    """
    Recursively get the model for a particular feature.

    The method to combine CDSes into a single feature is also called.
    """

    if feature.type in considered_types:
        model = {
            "type": _get_feature_type(feature),
            "location": make_location(
                feature.location.start, feature.location.end, feature.location.strand
            ),
        }
        feature_id = _get_feature_id(feature)
        if feature_id:
            model["id"] = feature_id
        qualifiers = _get_qualifiers(feature)
        if qualifiers:
            model["qualifiers"] = qualifiers
        if feature.sub_features:
            model["features"] = []
            for sub_feature in feature.sub_features:
                sub_feature_model = _get_feature_model(
                    feature=sub_feature,
                    considered_types=considered_types,
                )
                if not sub_feature_model:
                    continue
                # tRNA/rRNA can have no ids, so drop them here
                if sub_feature.type in ("tRNA", "rRNA") and not sub_feature_model.get("id"):
                    continue
                # An RNA within an RNA, e.g. the mature miRNAs of NR_029493.1.
                if model["type"] in TRANSCRIPT_TYPES and sub_feature_model["type"] in TRANSCRIPT_TYPES:
                    continue
                model["features"].append(sub_feature_model)
        if feature.type == "mRNA":
            _combine_cdses(model)
        return model


def _get_record_features_model(record, considered_types=CONSIDERED_TYPES):
    features = []
    if record.features:
        for feature in record.features:
            if feature.type in PRECURSOR_TYPES:
                continue
            feature_model = _get_feature_model(
                feature=feature,
                considered_types=considered_types,
            )
            if feature_model and feature_model.get("id"):
                features.append(feature_model)
    return features


def _get_region_model(features):
    """
    Multiple `region` features can be present in the file. According to
    the NCBI [2], the one that corresponds to the `source` feature that
    appears in a GenBank flatfile format can be identified by the
    `gbkey=Src` attribute and is the first feature row for every seqid.
    """
    for feature in features:
        if feature.type == "region" and feature.qualifiers.get("gbkey"):
            if feature.qualifiers["gbkey"][0] == "Src":
                return _get_feature_model(feature=feature, considered_types=["region"])


def _get_bare_rna_feature(record):
    """
    Exceptional case for transcripts with no gene id, but with some sort of
    RNA and exons (e.g. NR_114042.1), or an mRNA with its CDS (X55027.1).
    """
    for feature in record.features:
        if feature.type not in [*NCRNA_TYPES, "mRNA"]:
            continue

        exons = []
        cdses = []
        for sub_feature in feature.sub_features:
            if sub_feature.type in ("exon", "CDS"):
                sub_model = _get_feature_model(sub_feature, considered_types=[sub_feature.type])
                if sub_model:
                    (exons if sub_feature.type == "exon" else cdses).append(sub_model)
        if not exons:
            continue

        exon_positions = []
        for exon in exons:
            exon_positions.extend(get_range(exon))

        rna_model = {
            "id": record.id,
            "type": _get_feature_type(feature),
            "location": make_location(
                sorted(exon_positions)[0], sorted(exon_positions)[-1]
            ),
            "features": exons + cdses,
        }
        qualifiers = _get_qualifiers(feature)
        if qualifiers:
            rna_model["qualifiers"] = qualifiers
        if rna_model["type"] == "mRNA":
            _combine_cdses(rna_model)
        return [rna_model]
    return []


def _get_rna_features(record, mol_type):
    if mol_type == "mRNA":
        feature_type = "mRNA"
    else:
        # e.g., snRNA (NR_023343.1), rRNA (NR_003286.4)
        feature_type = "ncRNA"
    rna_model = {"id": record.id, "type": feature_type}

    features = _get_record_features_model(
        record=record,
        considered_types=[*GENE_TYPES, "exon", "CDS", "mRNA", *NCRNA_TYPES],
    )

    if not features:
        return _get_bare_rna_feature(record)
    if mol_type == "mRNA" and len(features) == 1 and features[0]["type"] == "CDS":
        # A lone CDS with no gene or mRNA (AF188703.1): the record is its mRNA.
        rna_model["location"] = make_location(
            record.annotations["sequence-region"][0][1],
            record.annotations["sequence-region"][0][2],
        )
        rna_model["features"] = features
        return [rna_model]
    if features[0].get("type") in TRANSCRIPT_TYPES:
        # Use the reference accession as the bare RNA's selector ID.
        features[0]["id"] = record.id
        return features
    # Take the RNA feature's own qualifiers (e.g. biotype) onto the rna_model.
    rna_feature = next(
        (
            f
            for f in features[0].get("features", [])
            if f.get("type") in TRANSCRIPT_TYPES
        ),
        None,
    )
    if rna_feature and rna_feature.get("qualifiers"):
        rna_model["qualifiers"] = rna_feature["qualifiers"]

    if features[0].get("features"):
        if (
            len(features[0]["features"]) == 1
            and features[0]["features"][0].get("type") in TRANSCRIPT_TYPES
        ):
            # Use the RNA's children (e.g. M65131.1, XR_948219.2).
            rna_children = features[0]["features"][0].get("features", [])
        else:
            # Prefer direct gene exons/CDS: they capture the splice structure
            # in NR_002196.2, though they can be incomplete (NR_037934.1).
            rna_children = [
                f for f in features[0]["features"] if f["type"] in ("exon", "CDS")
            ]
    else:
        rna_children = []
    if not rna_children:
        # E.g. an RNA type not considered (transcript in NR_047663.1) or two RNAs
        # (NR_002761.3): use the gene's first child with exons.
        rna_children, qualifiers = _get_first_rna_with_exons(record, features[0]["id"])
        if qualifiers and not rna_model.get("qualifiers"):
            rna_model["qualifiers"] = qualifiers

    exon_positions = []
    for sub_feature in rna_children:
        if sub_feature["type"] == "exon":
            exon_positions.extend(get_range(sub_feature))
    if exon_positions:
        rna_model["location"] = make_location(
            sorted(exon_positions)[0], sorted(exon_positions)[-1]
        )
    else:
        rna_model["location"] = make_location(
            record.annotations["sequence-region"][0][1],
            record.annotations["sequence-region"][0][2],
        )
    if rna_children:
        rna_model["features"] = rna_children
    if rna_children or (
        features[0]["type"] in GENE_TYPES
        and not any(
            f["type"] in TRANSCRIPT_TYPES for f in features[0].get("features", [])
        )
    ):
        # A gene without any RNA (e.g. NR_002716.1) gets the record itself.
        features[0]["features"] = [rna_model]
    return features


def _get_first_rna_with_exons(record, gene_id):
    """
    Exons and qualifiers of the gene's first child with exons, of any type.
    """
    for feature in record.features:
        if _get_feature_id(feature) != gene_id:
            continue
        for sub_feature in feature.sub_features:
            exons = [
                _get_feature_model(f, considered_types=["exon"])
                for f in sub_feature.sub_features
                if f.type == "exon"
            ]
            if exons:
                # As for the considered types, the type names the RNA class.
                return exons, _get_qualifiers(sub_feature) or {"biotype": sub_feature.type}
    return [], None


def _set_mt_translation_table(features):
    for feature in features:
        if feature["type"] == "CDS":
            feature.setdefault("qualifiers", {}).setdefault("translation_table", "2")
        if feature.get("features"):
            _set_mt_translation_table(feature["features"])


def _sequence_mismatch(features, keep):
    """
    Replace exception/note of the transcript features by sequence_mismatch and
    sequence_mismatch_details (the note) if kept and the exception is a mismatch.
    """
    for feature in features:
        qualifiers = feature.get("qualifiers", {})
        if feature["type"] != "CDS":
            exception = qualifiers.pop("exception", None)
            note = qualifiers.pop("note", None)
            if keep and exception in (
                "annotated by transcript or proteomic data",
                "unclassified transcription discrepancy",
            ):
                qualifiers["sequence_mismatch"] = True
                if note:
                    # One text, also if the GFF3 reader split a Note at an unescaped comma.
                    qualifiers["sequence_mismatch_details"] = (
                        ", ".join(note) if isinstance(note, list) else note
                    )
            if not qualifiers:
                feature.pop("qualifiers", None)
        if feature.get("features"):
            _sequence_mismatch(feature["features"], keep)


def _create_record_model(record, source=None):
    """
    Our model follows the gene-mRNA-CDS/exon and gene-ncRNA-exon conventions.
    Annotations in GFF3 files also conform to this, with some exceptions:
    - Transcript NCBI references (`mol_type` mRNA, rRNA, tRNA, ncRNA or
       transcribed RNA, e.g., NM_/XM, NR_/XR), for which the RNA may be
       missing, leaving something like: gene-(CDS)/exon. In this
       case we create the '*RNA' feature between the gene and the CDS/exons.
       We observed that for mRNAs (e.g., NMs) the gene children consist of
       only the CDS and exons, while for other RNAs (e.g., NRs) there are
       other features as well (which we do not consider).
         - There are also examples where the gene-mRNA-(CDS)/exon nesting is
           present (M65131.1, XR_948219.2) or where gene-exon/lnc_RNA-exon
           (NR_002196.2).
    - There may be some floating exons attached directly to a gene. We only
      add them to our model when the gene has no transcript (e.g., PZ706538.1).
    """

    record.features = _merge_split_features(record.features)

    features = None
    region_model = _get_region_model(record.features)
    if region_model and region_model.get("qualifiers"):
        if region_model["qualifiers"].get("mol_type"):
            mol_type = region_model["qualifiers"]["mol_type"]
            if mol_type in ("mRNA", "rRNA", "tRNA", "ncRNA", "transcribed RNA"):
                # "genomic RNA" (e.g. NC_003468.2) uses the general parser below.
                features = _get_rna_features(record, mol_type)
    if not features:
        # e.g., ENST
        features = _get_record_features_model(record)

    # Drop parentless exons and direct gene exons when the gene also contains
    # a transcript with its own exons (e.g., NG_012337.1). Preserve exons of
    # genes without transcripts (e.g., the UTRs of HLA-A in PZ706538.1).
    # Do this after RNA reconstruction, which can move direct gene exons
    # into a transcript (e.g., NM_078467.2).
    features = [feature for feature in features if feature["type"] != "exon"]
    for feature in features:
        children = feature.get("features")
        if (
            feature["type"] in GENE_TYPES
            and children
            and any(c["type"] in TRANSCRIPT_TYPES for c in children)
        ):
            feature["features"] = [c for c in children if c["type"] != "exon"]
    _add_split_cds_exons(features)

    if record.id == "MT" and features:
        # Ensembl's GFF3 carries no transl_table attribute anywhere (unlike
        # NCBI's, which has it per CDS); the seq id is the only indication
        # available, matching the same heuristic used for the rark route.
        _set_mt_translation_table(features)

    model = {
        "id": record.id,
        "type": "record",
        "location": make_location(
            record.annotations["sequence-region"][0][1],
            record.annotations["sequence-region"][0][2],
        ),
    }

    if region_model and region_model.get("qualifiers"):
        model["qualifiers"] = region_model["qualifiers"]

    if features:
        model["features"] = features

    return model


class GFF3ParseError(ValueError):
    """
    The GFF3 parser could not read the content (e.g., the NC_037304.1 CDS
    lines outside the lines of their trans-spliced nad5 gene).
    """


def parse(gff_content, source=None, sequence_mismatch=False):
    gff_parser = GFFParser()
    try:
        gff = list(gff_parser.parse(io.StringIO(gff_content)))
    except ValueError as e:
        raise GFF3ParseError(str(e)) from e

    records = []
    for record in gff:
        model = _create_record_model(record, source)
        _sequence_mismatch(model.get("features", []), sequence_mismatch)
        records.append(model)
    if len(records) >= 1:
        return records[0]
    # TODO: Decide what to do when there are multiple records.
