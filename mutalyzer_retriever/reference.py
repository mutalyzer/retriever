import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

from .configuration import settings

T2T = {
    "1": "NC_060925.1",
    "2": "NC_060926.1",
    "3": "NC_060927.1",
    "4": "NC_060928.1",
    "5": "NC_060929.1",
    "6": "NC_060930.1",
    "7": "NC_060931.1",
    "8": "NC_060932.1",
    "9": "NC_060933.1",
    "10": "NC_060934.1",
    "11": "NC_060935.1",
    "12": "NC_060936.1",
    "13": "NC_060937.1",
    "14": "NC_060938.1",
    "15": "NC_060939.1",
    "16": "NC_060940.1",
    "17": "NC_060941.1",
    "18": "NC_060942.1",
    "19": "NC_060943.1",
    "20": "NC_060944.1",
    "21": "NC_060945.1",
    "22": "NC_060946.1",
    "23": "NC_060947.1",
    "X": "NC_060947.1",
    "24": "NC_060948.1",
    "Y": "NC_060948.1",
    "M": "CP068254.1",
    "MT": "CP068254.1",
}

GRCH38 = {
    "1": "NC_000001.11",
    "2": "NC_000002.12",
    "3": "NC_000003.12",
    "4": "NC_000004.12",
    "5": "NC_000005.10",
    "6": "NC_000006.12",
    "7": "NC_000007.14",
    "8": "NC_000008.11",
    "9": "NC_000009.12",
    "10": "NC_000010.11",
    "11": "NC_000011.10",
    "12": "NC_000012.12",
    "13": "NC_000013.11",
    "14": "NC_000014.9",
    "15": "NC_000015.10",
    "16": "NC_000016.10",
    "17": "NC_000017.11",
    "18": "NC_000018.10",
    "19": "NC_000019.10",
    "20": "NC_000020.11",
    "21": "NC_000021.9",
    "22": "NC_000022.11",
    "23": "NC_000023.11",
    "X": "NC_000023.11",
    "24": "NC_000024.10",
    "Y": "NC_000024.10",
    "M": "NC_012920.1",
    "MT": "NC_012920.1",
}

GRCH37 = {
    "1": "NC_000001.10",
    "2": "NC_000002.11",
    "3": "NC_000003.11",
    "4": "NC_000004.11",
    "5": "NC_000005.9",
    "6": "NC_000006.11",
    "7": "NC_000007.13",
    "8": "NC_000008.10",
    "9": "NC_000009.11",
    "10": "NC_000010.10",
    "11": "NC_000011.9",
    "12": "NC_000012.11",
    "13": "NC_000013.10",
    "14": "NC_000014.8",
    "15": "NC_000015.9",
    "16": "NC_000016.9",
    "17": "NC_000017.10",
    "18": "NC_000018.9",
    "19": "NC_000019.9",
    "20": "NC_000020.10",
    "21": "NC_000021.8",
    "22": "NC_000022.10",
    "23": "NC_000023.10",
    "X": "NC_000023.10",
    "24": "NC_000024.9",
    "Y": "NC_000024.9",
    # chrM: we opt for the newer NC_012920.1 (rCRS), although UCSC hg19 chrM is
    # still the older NC_001807.4, which NCBI suppressed in favour of NC_012920.1
    "M": "NC_012920.1",
    "MT": "NC_012920.1",
}

ASSEMBLY_ALIASES = {
    "T2T-CHM": "T2T",
    "T2T-CHM13": "T2T",
    "T2T-CHM13V2": "T2T",
    "T2T-CHM13V2.0": "T2T",
    "HS1": "T2T",
    "HG38": "GRCH38",
    "HG19": "GRCH37",
}

ASSEMBLIES = {
    "T2T": T2T,
    "GRCH38": GRCH38,
    "GRCH37": GRCH37,
}

# The organism of the assemblies above, all human (as given in the NCBI assembly reports).
ASSEMBLY_ORGANISMS = {
    assembly_id: {"taxon": "9606", "organism": "Homo sapiens (human)"} for assembly_id in ASSEMBLIES
}


def get_model_qualifier(model, qualifier):
    if (
        model.get("annotations")
        and model["annotations"].get("qualifiers")
        and model["annotations"]["qualifiers"]
    ):
        return model["annotations"]["qualifiers"].get(qualifier)


def get_reference_mol_type(model):
    return get_model_qualifier(model, "mol_type")


def get_chromosome_accession_from_mrna_model(ref_id, model):
    if get_reference_mol_type(model) == "mRNA" and ref_id.startswith("NM"):
        chromosome_number = get_model_qualifier(model, "chromosome")
        if chromosome_number is not None:
            chromosome_accessions = []
            for assembly, accessions in ASSEMBLIES.items():
                chromosome_accession = accessions.get(chromosome_number)
                if chromosome_accession is not None:
                    chromosome_accessions.append((assembly, chromosome_accession))
            if chromosome_accessions:
                return chromosome_accessions


def get_assembly_id(assembly_id):
    if assembly_id is not None:
        a_id = assembly_id.upper()
    else:
        return None
    a_id = ASSEMBLY_ALIASES.get(a_id, a_id)
    if a_id in ASSEMBLIES:
        return a_id
    return None


def get_assembly_order(assembly_id):
    """
    The position of an assembly in ASSEMBLIES (T2T, GRCh38, GRCh37), unknown ones last.
    """
    assembly_id = get_assembly_id(assembly_id)
    return list(ASSEMBLIES).index(assembly_id) if assembly_id else len(ASSEMBLIES)


def _resolve_in_assembly(assembly, name):
    """
    The sequence to use for a name in an assembly (see resolve_reference_id): chromosomes from the
    stored tables, the rest from the sequences index; None if the name is not known there.
    """
    chr_number = _normalize_chromosome_name(name)
    if chr_number in ASSEMBLIES[assembly]:
        return {"selector_type": "chromosome", "accession": ASSEMBLIES[assembly][chr_number]}

    match = _chromosome_ids().get(assembly, {}).get(name.upper())
    return _resolved(*match, "selector_type") if match else None


def _resolved(accession, name_type, name, type_key):
    """
    The result for an indexed name (see resolve_reference_id), with its type of name under
    type_key ("reference_type" or "selector_type").
    """
    if name_type != "genbank":
        return {type_key: name_type, "accession": accession}
    resolved = {type_key: "genbank", "accession": name}
    if accession != name:
        resolved["refseq"] = accession
    return resolved


def get_assembly_chromosome_accession(r_id, s_id):
    assembly = get_assembly_id(r_id)
    if assembly is None or s_id is None:
        return None
    resolved = _resolve_in_assembly(assembly, s_id)
    return resolved["accession"] if resolved else None


@lru_cache
def _chromosome_ids():
    """
    Like ASSEMBLIES, but from the sequences indices and also for the patches, alt loci and
    scaffolds: per assembly, the names of its sequences (UCSC, GRC, GenBank, upper case) to their
    accession (RefSeq, or GenBank without one), the type of name ("ucsc", "grc" or "genbank") and
    the name as written, from the `*.sequences.json` files in the MUTALYZER_ASSEMBLY_INDEX_DIR
    setting (if present).
    A name kept under two accessions (e.g., chr11_KI270721v1_random, NT_187376.1 in GRCh38.p13 and
    KI270721.1 in p14) goes to the one in the newest release.
    """
    names = {}
    if not settings.get("MUTALYZER_ASSEMBLY_INDEX_DIR"):
        return names
    for path in Path(settings["MUTALYZER_ASSEMBLY_INDEX_DIR"]).glob("*.sequences.json"):
        index = json.loads(path.read_text(encoding="utf-8"))
        assembly_names = names.setdefault(get_assembly_id(index["assembly_id"]), {})
        for accession, sequence in sorted(
            index["sequences"].items(), key=lambda item: max(item[1]["releases"])
        ):
            for name_type, key in (("ucsc", "ucsc"), ("grc", "name"), ("genbank", "genbank")):
                if sequence.get(key):
                    assembly_names[sequence[key].upper()] = (accession, name_type, sequence[key])
    return names


def _get_index(name):
    """The index file `name` in the MUTALYZER_ASSEMBLY_INDEX_DIR setting, else empty."""
    if not settings.get("MUTALYZER_ASSEMBLY_INDEX_DIR"):
        return {}
    path = Path(settings["MUTALYZER_ASSEMBLY_INDEX_DIR"]) / name
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}


@lru_cache
def get_transcript_references_index():
    """
    The transcript references index in the MUTALYZER_ASSEMBLY_INDEX_DIR setting (see
    ncbi_assemblies.write_references_indices), empty without it. Per transcript, a list
    of {"id", "assemblies", "partial", "differences", "tag", "last_annotation_release"},
    the last four only if present.
    """
    return _get_index("transcript_references.json")


@lru_cache
def get_gene_references_index():
    """
    The gene references index in the MUTALYZER_ASSEMBLY_INDEX_DIR setting (see
    ncbi_assemblies.write_references_indices), empty without it. Per gene name, a list of
    {"id", "assemblies", "transcripts"}.
    """
    return _get_index("gene_references.json")


@lru_cache
def get_sequences_indices():
    """
    The sequences indices in the MUTALYZER_ASSEMBLY_INDEX_DIR setting (see
    ncbi_assemblies.write_sequences_index) per assembly (e.g., "GRCh38"), empty without
    it.
    """
    if not settings.get("MUTALYZER_ASSEMBLY_INDEX_DIR"):
        return {}
    indices = {}
    directory = Path(settings["MUTALYZER_ASSEMBLY_INDEX_DIR"])
    for path in sorted(directory.glob("*.sequences.json")):
        index = json.loads(path.read_text(encoding="utf-8"))
        indices[index["assembly_id"]] = index
    return indices


def get_indexed_sequence(accession):
    """Per assembly, the entry of a sequence in the sequences indices, if any."""
    return {
        assembly_id: index["sequences"][accession]
        for assembly_id, index in get_sequences_indices().items()
        if accession in index["sequences"]
    }


def get_assemblies_overview():
    """
    Per assembly of the sequences indices: its organism and taxon, the number of its
    sequences per role and, per release, NCBI's name of the annotation release (if
    known) and the assembly name with its patch. E.g., for GRCh38, "20261107":
    {"annotation_release": "RS_2026_11", "assembly": "GRCh38.p14"}.
    """
    overview = {}
    for assembly_id, index in get_sequences_indices().items():
        roles = Counter(sequence.get("role") for sequence in index["sequences"].values())
        releases = {}
        for freeze_date_id, assembly in sorted(index.get("releases", {}).items()):
            release = {"assembly": assembly}
            name = index.get("annotation_releases", {}).get(freeze_date_id)
            if name:
                release = {"annotation_release": name, **release}
            releases[freeze_date_id] = release
        overview[assembly_id] = {
            "organism": index.get("organism"),
            "taxon": index.get("taxon"),
            "sequences": dict(roles),
            "releases": releases,
        }
    return overview


def get_sequence_in_assembly(assembly_id, sequence_id):
    """
    The RefSeq accession of a sequence of an assembly, given by its accession or one of
    its names, None if it is not in the assembly. E.g., NW_017363817.1 in GRCh38 for
    NW_017363817.1, chr17_KV766196v1_fix, HG2285_HG106_HG2252_PATCH or KV766196.1.
    """
    assembly_id = get_assembly_id(assembly_id)
    if assembly_id is None or sequence_id is None:
        return None
    if sequence_id in ASSEMBLIES[assembly_id].values():
        return sequence_id
    if any(get_assembly_id(a) == assembly_id for a in get_indexed_sequence(sequence_id)):
        return sequence_id
    resolved = _resolve_in_assembly(assembly_id, sequence_id)
    if resolved:
        return resolved.get("refseq", resolved["accession"])
    return None


def _accession_version(transcript_id):
    """E.g., ("NM_003002", 4) for NM_003002.4, and ("ATP6", 0) without a version."""
    accession, dot, version = transcript_id.rpartition(".")
    return (accession, int(version)) if dot and version.isdigit() else (transcript_id, 0)


@lru_cache
def _transcript_versions():
    """The transcript ids of the transcript references index per accession."""
    versions = {}
    for transcript_id in get_transcript_references_index():
        accession, _ = _accession_version(transcript_id)
        versions.setdefault(accession, []).append(transcript_id)
    return versions


def get_transcript_versions_from_index(transcript_id):
    """
    The versions of the accession of a transcript in the transcript references index,
    oldest first, each with its references. E.g., NM_003002.3 and NM_003002.4 for
    NM_003002.3.
    """
    index = get_transcript_references_index()
    accession, _ = _accession_version(transcript_id)
    ids = _transcript_versions().get(accession, [])
    return [
        {"id": t, "references": index[t]}
        for t in sorted(ids, key=lambda t: _accession_version(t)[1])
    ]


@lru_cache
def _annotation_releases():
    """
    From the sequences indices in the MUTALYZER_ASSEMBLY_INDEX_DIR setting:
    - the release names, {assembly_id: {freeze_date_id: name}}, e.g., "RS_2026_11";
    - the assembly names, {assembly_id: {freeze_date_id: name}}, e.g., "GRCh38.p14";
    - the newest release of each sequence, {accession: {assembly_id: freeze_date_id}}.
    """
    release_names, assembly_names, newest_releases = {}, {}, {}
    if settings.get("MUTALYZER_ASSEMBLY_INDEX_DIR"):
        directory = Path(settings["MUTALYZER_ASSEMBLY_INDEX_DIR"])
        for path in directory.glob("*.sequences.json"):
            index = json.loads(path.read_text(encoding="utf-8"))
            assembly_id = index["assembly_id"]
            release_names[assembly_id] = index.get("annotation_releases", {})
            assembly_names[assembly_id] = index.get("releases", {})
            for accession, sequence in index["sequences"].items():
                releases = sequence.get("releases")
                if not releases:
                    continue
                newest_releases.setdefault(accession, {})[assembly_id] = max(releases)
    return release_names, assembly_names, newest_releases


def get_last_annotation_release(qualifiers, newest):
    """
    The last release that annotates the transcript, for each assembly whose newest
    release with the reference (`newest`, {assembly_id: freeze_date_id}) does not. None
    if no release of that assembly did. Empty without a history.

    E.g., {"GRCh38": "20250801"} for NM_000077.5 on NC_000009.12 (now NM_000077.6).
    """
    releases = (qualifiers.get("history") or {}).get("releases")
    if not releases:
        return {}
    last_release = {}
    for assembly_id, newest_release in newest.items():
        if newest_release not in releases.get(assembly_id, []):
            last_release[assembly_id] = max(releases.get(assembly_id, []), default=None)
    return last_release


def is_still_annotated(last_release, newest):
    """
    Whether the transcript is in the newest release of at least one assembly of the
    reference. Also without a history.
    """
    # last_release only has the assemblies whose newest release does not annotate it.
    return not last_release or any(a not in last_release for a in newest)


def _release_names(names, newest, assemblies, last_release):
    """
    Per assembly, the name in `names` of the last release of the transcript, else of the
    newest release of the reference (`newest`). Only the named ones.
    """
    releases = {}
    for assembly_id in assemblies:
        if assembly_id in (last_release or {}):
            freeze_date_id = last_release[assembly_id]
        else:
            freeze_date_id = newest.get(assembly_id)
        name = names.get(assembly_id, {}).get(freeze_date_id)
        if name:
            releases[assembly_id] = name
    return releases


def get_annotation_releases(reference_id, assemblies, last_annotation_release=None):
    """
    Per assembly, NCBI's name of the release that annotates the transcript on the
    reference: its last one (see get_last_annotation_release), else the newest one.
    E.g., {"GRCh38": "RS_2023_03"} for NM_182705.2 on NC_000017.11.
    """
    release_names, _, newest_releases = _annotation_releases()
    newest = newest_releases.get(reference_id, {})
    return _release_names(release_names, newest, assemblies, last_annotation_release)


def get_annotation_assemblies(reference_id, assemblies, last_annotation_release=None):
    """
    Per assembly, the assembly name with its patch of that release (see
    get_annotation_releases). E.g., {"GRCh38": "GRCh38.p14"}.
    """
    _, assembly_names, newest_releases = _annotation_releases()
    newest = newest_releases.get(reference_id, {})
    return _release_names(assembly_names, newest, assemblies, last_annotation_release)


def get_transcript_annotation(reference_id, qualifiers):
    """
    The NCBI annotation of a transcript on an assembly sequence, from the history in its
    qualifiers, as in the transcript references index: {"assemblies",
    "last_annotation_release", "annotation_releases", "annotation_assemblies"}, the last
    three only if present. Empty for other references (e.g., NG_, LRG, ENST).
    """
    release_names, assembly_names, newest_releases = _annotation_releases()
    if reference_id not in newest_releases:
        return {}
    newest = newest_releases[reference_id]
    annotation = {"assemblies": sorted(newest)}
    last_release = get_last_annotation_release(qualifiers, newest)
    if last_release:
        annotation["last_annotation_release"] = last_release
    for key, names in (
        ("annotation_releases", release_names),
        ("annotation_assemblies", assembly_names),
    ):
        named = _release_names(names, newest, annotation["assemblies"], last_release)
        if named:
            annotation[key] = named
    return annotation


def get_annotation_age(reference):
    """
    How old the annotation of a transcript in a references entry is:
    - 0: in the newest release of the first assembly of the reference (see
      get_assembly_order);
    - 1: only in the newest release of another one (e.g., GRCh37 on a sequence also in
      GRCh38);
    - 2: only in older releases.
    """
    last_release = reference.get("last_annotation_release", {})
    historical = {get_assembly_id(a) for a in last_release}
    if not historical:
        return 0
    assemblies = {get_assembly_id(a) for a in reference.get("assemblies", [])}
    current = assemblies - historical
    if not current:
        return 2
    if min(assemblies, key=get_assembly_order) in current:
        return 0
    return 1


def select_transcript_references(references, assembly_ids=(), exclude=None):
    """
    The references a transcript is not partial on, best first (see
    get_transcript_references_index). Left out: `exclude`, and those with differences if
    there are references without. Best first:
    - in one of `assembly_ids`;
    - newer annotation (see get_annotation_age);
    - with a MANE tag;
    - a chromosome.
    """
    non_partial = [r for r in references if r["id"] != exclude and not r.get("partial")]
    return sorted(
        [r for r in non_partial if "differences" not in r] or non_partial,
        key=lambda r: (
            not any(get_assembly_id(a) in assembly_ids for a in r["assemblies"]),
            get_annotation_age(r),
            not r.get("tag"),
            not r["id"].startswith("NC_"),
        ),
    )


def get_reference_in_assembly(references, assembly_id):
    """
    The reference to describe a transcript or gene on in the assembly: its chromosome, unless
    the transcript is partial there and not on another sequence of the assembly (e.g., a
    patch); for a gene only on other sequences (e.g., alt loci), the first of those.
    """
    assembly_id = get_assembly_id(assembly_id)
    in_assembly = [
        r for r in references if any(get_assembly_id(a) == assembly_id for a in r["assemblies"])
    ]
    chromosomes = [r for r in in_assembly if r["id"] in ASSEMBLIES[assembly_id].values()]
    non_partial = [r for r in chromosomes if not r.get("partial")]
    if non_partial:
        return non_partial[0]["id"]
    best = select_transcript_references(in_assembly, {assembly_id}) or chromosomes or in_assembly
    return best[0]["id"] if best else None


def _normalize_chromosome_name(name):
    """Uppercase the name and remove one leading CHR prefix."""
    name = name.upper()
    return name[3:] if name.startswith("CHR") else name


def is_chromosome_name(name):
    """A chromosome name of the stored tables (e.g., chr7, 7, chrX, chrM) given without its assembly."""
    chromosome = _normalize_chromosome_name(name)
    return any(chromosome in table for table in ASSEMBLIES.values())


def get_chromosome_options(name):
    """
    For a chromosome name given without its assembly (chr7, 7, chrM), per assembly its accession
    and organism, e.g., {"GRCH38": {"chromosome_id": "NC_000007.14", "taxon": "9606",
    "organism": "Homo sapiens (human)"}, ...}; empty for other names.
    """
    key = _normalize_chromosome_name(name)
    return {
        assembly_id: {"chromosome_id": table[key], **ASSEMBLY_ORGANISMS[assembly_id]}
        for assembly_id, table in ASSEMBLIES.items()
        if key in table
    }


def get_chromosome_assembly(chr_id):
    """
    The assembly and organism of a chromosome accession of the stored tables, e.g.,
    {"assembly_id": "GRCH38", "taxon": "9606", "organism": "Homo sapiens (human)"} for
    NC_000007.14; the first one in ASSEMBLIES for one shared by assemblies (NC_012920.1).
    """
    for assembly_id, table in ASSEMBLIES.items():
        if chr_id in table.values():
            return {"assembly_id": assembly_id, **ASSEMBLY_ORGANISMS[assembly_id]}
    return None


def _lookup_sequence_name(name):
    """
    The sequence to use for an indexed name given without its assembly (see
    resolve_reference_id), if the name points to one sequence in all the indexed assemblies. If
    they give that sequence under different types of name, "genbank" goes first (the name is an
    accession then).
    """
    key = name.upper()
    matches = {names[key] for names in _chromosome_ids().values() if key in names}
    if len({accession for accession, _, _ in matches}) == 1:
        accession, name_type, indexed_name = min(
            matches, key=lambda match: ("genbank", "grc", "ucsc").index(match[1])
        )
        return _resolved(accession, name_type, indexed_name, "reference_type")
    return None


def resolve_reference_id(reference_id, selector_id=None):
    """
    What a reference id that names an assembly sequence (instead of being a RefSeq accession)
    points to, with the assembly as reference id and the name as selector id, or without an
    assembly; None for other ids (e.g., NM_003002.4, or GRCh38(NM_003002.4), a transcript).

    The types describe the input: reference_type is "assembly", "chromosome" (a chromosome name
    without an assembly), "ucsc", "grc" or "genbank"; selector_type, with an assembly, is
    "chromosome", "ucsc", "grc" or "genbank". The output is the accession of the sequence to use
    (a GenBank accession is the sequence itself; if the same sequence also has a RefSeq
    accession, that one is in refseq) or, for
    a chromosome name without an assembly, the options per assembly (see get_chromosome_options):

        GRCh38(chr1)                 {"reference_type": "assembly", "selector_type": "chromosome",
                                      "accession": "NC_000001.11"}
        GRCh38(chr1_KQ031383v1_fix)  {"reference_type": "assembly", "selector_type": "ucsc",
                                      "accession": "NW_012132914.1"}
        GRCh38(HG1342_HG2282_PATCH)  {"reference_type": "assembly", "selector_type": "grc",
                                      "accession": "NW_012132914.1"}
        GRCh38(KQ031383.1)           {"reference_type": "assembly", "selector_type": "genbank",
                                      "accession": "KQ031383.1", "refseq": "NW_012132914.1"}
        GRCh38(KI270721.1)           {"reference_type": "assembly", "selector_type": "genbank",
                                      "accession": "KI270721.1"}
        chr7                         {"reference_type": "chromosome", "options": {...}}
        chr1_KQ031383v1_fix          {"reference_type": "ucsc", "accession": "NW_012132914.1"}
        KQ031383.1                   {"reference_type": "genbank", "accession": "KQ031383.1",
                                      "refseq": "NW_012132914.1"}
    """
    assembly = get_assembly_id(reference_id)
    if assembly:
        resolved = _resolve_in_assembly(assembly, selector_id) if selector_id else None
        return {"reference_type": "assembly", **resolved} if resolved else None
    options = get_chromosome_options(reference_id)
    if options:
        return {"reference_type": "chromosome", "options": options}
    return _lookup_sequence_name(reference_id)
