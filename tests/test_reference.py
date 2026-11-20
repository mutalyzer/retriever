from pathlib import Path

import pytest

from mutalyzer_retriever.configuration import settings
from mutalyzer_retriever.reference import (
    _chromosome_ids,
    get_accession_from_name,
    get_assembly_chromosome_accession,
    get_assembly_id,
)


@pytest.mark.parametrize(
    "assembly_id,chromosome,expected",
    [
        ("GRCh38", "chr1", "NC_000001.11"),
        ("hg19", "1", "NC_000001.10"),
        ("T2T-CHM13v2.0", "chr1", "NC_060925.1"),
        ("hs1", "chr1", "NC_060925.1"),
        ("GRCh38", "chrM", "NC_012920.1"),
        ("hg38", "MT", "NC_012920.1"),
        ("t2t", "chrM", "CP068254.1"),
        ("GRCh37", "MT", "NC_012920.1"),
        ("GRCh37", "chrM", "NC_012920.1"),
        ("hg19", "chrMT", "NC_012920.1"),
        ("hg19", "chrM", "NC_012920.1"),
    ],
)
def test_get_assembly_chromosome_accession(assembly_id, chromosome, expected):
    assert get_assembly_chromosome_accession(assembly_id, chromosome) == expected


@pytest.mark.parametrize(
    "assembly_id,expected",
    [("T2T-CHM13v2.0", "T2T"), ("hs1", "T2T"), ("hg38", "GRCH38"), ("hg18", None)],
)
def test_get_assembly_id(assembly_id, expected):
    assert get_assembly_id(assembly_id) == expected


@pytest.fixture
def assembly_index(monkeypatch):
    """The sequences indices in tests/data (trimmed GRCh37 and GRCh38)."""
    monkeypatch.setitem(
        settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(Path(__file__).parent / "data")
    )
    _chromosome_ids.cache_clear()
    yield
    _chromosome_ids.cache_clear()


@pytest.mark.parametrize(
    "assembly_id,name,expected",
    [
        ("GRCh38", "chr1", "NC_000001.11"),  # the stored table first
        ("GRCh38", "chr1_KQ031383v1_fix", "NW_012132914.1"),  # UCSC name
        ("hg38", "CHR1_KQ031383V1_FIX", "NW_012132914.1"),
        ("GRCh38", "HG1342_HG2282_PATCH", "NW_012132914.1"),  # GRC name
        ("GRCh38", "KQ031383.1", "NW_012132914.1"),  # GenBank accession
        ("GRCh38", "chr11_KI270721v1_random", "KI270721.1"),  # newest release (no RefSeq in p14)
        ("GRCh38", "chrUn_GL000195v1", "NT_113901.1"),
        ("GRCh37", "chr7_gl000195_random", "NT_113901.1"),
        ("GRCh37", "chr1_KQ031383v1_fix", None),  # a GRCh38 patch
        ("GRCh38", "chr1_unknown", None),
    ],
)
def test_get_assembly_chromosome_accession_indexed(assembly_index, assembly_id, name, expected):
    assert get_assembly_chromosome_accession(assembly_id, name) == expected


def test_get_assembly_chromosome_accession_no_index(monkeypatch):
    monkeypatch.delitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", raising=False)
    _chromosome_ids.cache_clear()
    assert get_assembly_chromosome_accession("GRCh38", "chr1_KQ031383v1_fix") is None
    _chromosome_ids.cache_clear()


@pytest.mark.parametrize(
    "name,expected",
    [
        ("chr1_KQ031383v1_fix", "NW_012132914.1"),
        ("KQ031383.1", "NW_012132914.1"),
        ("GL000195.1", "NT_113901.1"),  # in GRCh37 and GRCh38, the same accession
        ("chr17", None),  # NC_000017.10 in GRCh37, NC_000017.11 in GRCh38
        ("chr1_unknown", None),
    ],
)
def test_get_accession_from_name(assembly_index, name, expected):
    assert get_accession_from_name(name) == expected


def test_get_accession_from_name_one_index(monkeypatch, tmp_path):
    # Only the GRCh38 index present: chromosome names still need the assembly.
    (tmp_path / "GRCh38.sequences.json").write_text(
        (Path(__file__).parent / "data" / "GRCh38.sequences.json").read_text()
    )
    monkeypatch.setitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(tmp_path))
    _chromosome_ids.cache_clear()
    assert get_accession_from_name("chr17") is None
    assert get_accession_from_name("17") is None
    assert get_accession_from_name("chrM") is None
    assert get_accession_from_name("chr1_KQ031383v1_fix") == "NW_012132914.1"
    _chromosome_ids.cache_clear()
