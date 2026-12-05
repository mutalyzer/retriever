import pytest

from mutalyzer_retriever.ids import parse_reference_id
from mutalyzer_retriever.util import MoleculeType

DNA, RNA, PROTEIN, UNKNOWN = (
    MoleculeType.DNA,
    MoleculeType.RNA,
    MoleculeType.PROTEIN,
    MoleculeType.UNKNOWN,
)


@pytest.mark.parametrize(
    "reference_id, id_type, moltype, canonical, accession, version",
    [
        ("NM_000088.4", "refseq", RNA, "NM_000088.4", "NM_000088", 4),
        ("nm_000088", "refseq", RNA, "NM_000088", "NM_000088", None),
        ("NC_000001.11", "refseq", DNA, "NC_000001.11", "NC_000001", 11),
        ("zp_123.1", "refseq", PROTEIN, "ZP_123.1", "ZP_123", 1),
        # A RefSeq form, but an unknown prefix: as given.
        ("zz_123", "refseq", UNKNOWN, "zz_123", "zz_123", None),
        ("enst00000269305.9", "ensembl", RNA, "ENST00000269305.9", "ENST00000269305", 9),
        ("ENSMUSG00000017167", "ensembl", DNA,
         "ENSMUSG00000017167", "ENSMUSG00000017167", None),
        ("ENSP00000269305", "ensembl", PROTEIN,
         "ENSP00000269305", "ENSP00000269305", None),
        # Not an Ensembl id, but its prefix.
        ("ENSX1", "ensembl", UNKNOWN, "ENSX1", "ENSX1", None),
        ("ENSG1.2.3", "ensembl", UNKNOWN, "ENSG1.2.3", "ENSG1.2.3", None),
        ("lrg_1", "lrg", None, "LRG_1", "LRG_1", None),
        ("ab009973.1", "genbank", None, "AB009973.1", "AB009973", 1),
        ("u12345", "genbank", None, "U12345", "U12345", None),
        ("qhd43416.1", "genbank", None, "QHD43416.1", "QHD43416", 1),
        ("aekp01000001", "genbank", None, "AEKP01000001", "AEKP01000001", None),
        # Not reference ids.
        ("tp53", None, None, "tp53", "tp53", None),
        ("chr1", None, None, "chr1", "chr1", None),
        ("lrg_1t1", None, None, "lrg_1t1", "lrg_1t1", None),
        ("17", None, None, "17", "17", None),
        # Only ASCII digits (int("²") fails, "²".isdigit() is True).
        ("NM_000088.²", None, None, "NM_000088.²", "NM_000088.²", None),
        ("NM_000088.٣", None, None, "NM_000088.٣", "NM_000088.٣", None),
    ],
)
def test_parse_reference_id(
    reference_id, id_type, moltype, canonical, accession, version
):
    assert parse_reference_id(reference_id) == {
        "type": id_type,
        "moltype": moltype,
        "id": canonical,
        "accession": accession,
        "version": version,
    }
