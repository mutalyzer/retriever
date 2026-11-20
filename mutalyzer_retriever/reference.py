import json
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


def get_assembly_chromosome_accession(r_id, s_id):
    if r_id is not None:
        assembly = r_id.upper()
    else:
        return None
    if assembly in ASSEMBLY_ALIASES:
        assembly = ASSEMBLY_ALIASES[assembly]
    elif assembly not in ASSEMBLIES:
        return None

    if s_id is not None:
        if s_id.upper().startswith("CHR"):
            chr_number = s_id.upper().split("CHR")[1]
        else:
            chr_number = s_id.upper()
    else:
        return None

    if chr_number in ASSEMBLIES[assembly]:
        return ASSEMBLIES[assembly][chr_number]

    return _chromosome_ids().get(assembly, {}).get(s_id.upper())


@lru_cache
def _chromosome_ids():
    """
    Like ASSEMBLIES, but from the sequences indices and also for the patches, alt loci and
    scaffolds: per assembly, the names of its sequences (UCSC, GRC, GenBank, upper case) to their
    accession, from the `*.sequences.json` files in the MUTALYZER_ASSEMBLY_INDEX_DIR setting (if present).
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
            for key in ("ucsc", "name", "genbank"):
                if sequence.get(key):
                    assembly_names[sequence[key].upper()] = accession
    return names


def get_accession_from_name(name):
    """
    The accession of a sequence name (UCSC, GRC or GenBank) given without its assembly, if it
    points to one accession in the indexed assemblies (e.g., chr1_KQ031383v1_fix). The stored
    chromosome tables are counted as well, so chromosome names (chr1, 1, chrM) always need the
    assembly, whichever indices are present.
    """
    name = name.upper()
    chromosome = name[3:] if name.startswith("CHR") else name
    accessions = {names[name] for names in _chromosome_ids().values() if name in names}
    accessions |= {table[chromosome] for table in ASSEMBLIES.values() if chromosome in table}
    if len(accessions) == 1:
        return accessions.pop()
    return None
