"""
Reference ids, recognised from their form only (not checked against the sources).
"""

import re

from .util import MoleculeType

# https://www.ncbi.nlm.nih.gov/books/NBK21091/table/ch18.T.refseq_accession_numbers_and_mole/
REFSEQ_MOLTYPES = {
    "AC": MoleculeType.DNA,
    "NC": MoleculeType.DNA,
    "NG": MoleculeType.DNA,
    "NT": MoleculeType.DNA,
    "NW": MoleculeType.DNA,
    "NZ": MoleculeType.DNA,
    "NM": MoleculeType.RNA,
    "XM": MoleculeType.RNA,
    "NR": MoleculeType.RNA,
    "XR": MoleculeType.RNA,
    "AP": MoleculeType.PROTEIN,
    "NP": MoleculeType.PROTEIN,
    "WP": MoleculeType.PROTEIN,
    "XP": MoleculeType.PROTEIN,
    "YP": MoleculeType.PROTEIN,
    "ZP": MoleculeType.PROTEIN,
}

# ENS[species prefix][feature type prefix][eleven digits]
# https://www.ensembl.org/info/genome/stable_ids/index.html
ENSEMBL_MOLTYPES = {
    "E": "exon",
    "FM": "protein family",
    "G": MoleculeType.DNA,
    "GT": "gene tree",
    "P": MoleculeType.PROTEIN,
    "R": "regulatory feature",
    "T": MoleculeType.RNA,
}

# Letters + digits (https://www.ncbi.nlm.nih.gov/genbank/acc_prefix/): nucleotide 1+5,
# 2+6, 2+8; protein 3+5, 3+7; WGS/TSA 4+8 and 6+9 or more; MGA 5+7.
GENBANK = (
    r"[A-Z][0-9]{5}|[A-Z]{2}([0-9]{6}|[0-9]{8})|[A-Z]{3}([0-9]{5}|[0-9]{7})"
    r"|[A-Z]{4}[0-9]{8,}|[A-Z]{5}[0-9]{7}|[A-Z]{6}[0-9]{9,}"
)


def parse_reference_id(reference_id):
    """
    Recognise a reference id from its form, in any case.

    :arg str reference_id: The reference id.
    :returns dict:
        - type: "refseq", "genbank", "ensembl", "lrg", or None;
        - moltype: of a RefSeq or Ensembl id (MoleculeType.UNKNOWN for a prefix not
          known), None otherwise;
        - id: in uppercase for a known id (all but the RefSeq and Ensembl ones with an
          unknown prefix), as given otherwise;
        - accession: the id without its version;
        - version: the version (int), or None.
    """
    upper = reference_id.upper()
    moltype = None
    # [0-9], not \d or str.isdigit(), which also take other digits (int("²") fails).
    if upper.startswith("ENS"):
        id_type = "ensembl"
        match = re.fullmatch(r"ENS[A-Z]*?(FM|GT|G|T|P|R|E)[0-9]{11}(\.[0-9]+)?", upper)
        moltype = ENSEMBL_MOLTYPES[match.group(1)] if match else MoleculeType.UNKNOWN
    elif re.fullmatch(r"[A-Z]{2}_[0-9]+(\.[0-9]+)?", upper):
        id_type = "refseq"
        moltype = REFSEQ_MOLTYPES.get(upper[:2], MoleculeType.UNKNOWN)
    elif re.fullmatch(r"LRG_[0-9]+", upper):
        id_type = "lrg"
    elif re.fullmatch(rf"({GENBANK})(\.[0-9]+)?", upper):
        id_type = "genbank"
    else:
        id_type = None

    known = id_type is not None and moltype != MoleculeType.UNKNOWN
    canonical = upper if known else reference_id
    accession, _, version = canonical.rpartition(".")
    if not (accession and re.fullmatch(r"[0-9]+", version)) or "." in accession:
        accession, version = canonical, None
    return {
        "type": id_type,
        "moltype": moltype,
        "id": canonical,
        "accession": accession,
        "version": int(version) if version else None,
    }
