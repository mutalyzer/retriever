import json
from pathlib import Path

import pytest

from mutalyzer_retriever.configuration import settings
from mutalyzer_retriever.reference import (
    ASSEMBLIES,
    ASSEMBLY_ORGANISMS,
    _chromosome_ids,
    get_assembly_chromosome_accession,
    get_assembly_id,
    get_chromosome_assembly,
    get_chromosome_options,
    is_chromosome_name,
    resolve_reference_id,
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
        ("GRCh38", "KQ031383.1", "KQ031383.1"),  # GenBank accession: the sequence itself
        ("GRCh38", "chr11_KI270721v1_random", "KI270721.1"),  # newest release (no RefSeq in p14)
        ("GRCh38", "chrUn_GL000195v1", "NT_113901.1"),
        ("GRCh37", "chr7_gl000195_random", "NT_113901.1"),
        ("GRCh37", "chr1_KQ031383v1_fix", None),  # a GRCh38 patch
        ("GRCh38", "chr1_unknown", None),
        ("GRCh38", "chr1chr2", None),  # one leading chr removed, as for chromosome names
    ],
)
def test_get_assembly_chromosome_accession_indexed(assembly_index, assembly_id, name, expected):
    assert get_assembly_chromosome_accession(assembly_id, name) == expected


def test_get_assembly_chromosome_accession_no_index(monkeypatch):
    monkeypatch.delitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", raising=False)
    _chromosome_ids.cache_clear()
    assert get_assembly_chromosome_accession("GRCh38", "chr1_KQ031383v1_fix") is None
    _chromosome_ids.cache_clear()


def test_assembly_organisms():
    assert ASSEMBLY_ORGANISMS.keys() == ASSEMBLIES.keys()
    assert ASSEMBLY_ORGANISMS["GRCH38"] == {"taxon": "9606", "organism": "Homo sapiens (human)"}


@pytest.mark.parametrize(
    "name,expected",
    [("chr7", True), ("7", True), ("X", True), ("chrM", True), ("MT", True), ("23", True),
     ("chr25", False), ("chr1_KQ031383v1_fix", False), ("NC_000007.14", False), ("chr", False)],
)
def test_is_chromosome_name(name, expected):
    assert is_chromosome_name(name) is expected


def test_get_chromosome_options():
    human = {"taxon": "9606", "organism": "Homo sapiens (human)"}
    assert get_chromosome_options("chr7") == {
        "T2T": {"chromosome_id": "NC_060931.1", **human},
        "GRCH38": {"chromosome_id": "NC_000007.14", **human},
        "GRCH37": {"chromosome_id": "NC_000007.13", **human},
    }
    assert get_chromosome_options("MT")["T2T"]["chromosome_id"] == "CP068254.1"
    assert get_chromosome_options("chr1_KQ031383v1_fix") == {}


def test_get_chromosome_assembly():
    human = {"taxon": "9606", "organism": "Homo sapiens (human)"}
    assert get_chromosome_assembly("NC_000007.14") == {"assembly_id": "GRCH38", **human}
    assert get_chromosome_assembly("NC_060931.1") == {"assembly_id": "T2T", **human}
    assert get_chromosome_assembly("NC_012920.1")["assembly_id"] == "GRCH38"  # also in GRCh37
    assert get_chromosome_assembly("NG_012337.1") is None


KQ = {"accession": "KQ031383.1", "refseq": "NW_012132914.1"}
IN_GRCH38 = {"reference_type": "assembly"}


@pytest.mark.parametrize(
    "reference_id,selector_id,expected",
    [
        # With the assembly as reference id.
        ("GRCh38", "chr1", {**IN_GRCH38, "selector_type": "chromosome", "accession": "NC_000001.11"}),
        ("hg38", "chr1_KQ031383v1_fix", {**IN_GRCH38, "selector_type": "ucsc", "accession": "NW_012132914.1"}),
        ("GRCh38", "HG1342_HG2282_PATCH", {**IN_GRCH38, "selector_type": "grc", "accession": "NW_012132914.1"}),
        ("GRCh38", "KQ031383.1", {**IN_GRCH38, "selector_type": "genbank", **KQ}),
        ("GRCh38", "kq031383.1", {**IN_GRCH38, "selector_type": "genbank", **KQ}),  # as in the index
        # no RefSeq accession
        ("GRCh38", "KI270721.1", {**IN_GRCH38, "selector_type": "genbank", "accession": "KI270721.1"}),
        ("GRCh37", "KQ031383.1", None),  # a GRCh38 patch
        ("GRCh38", "NM_003002.4", None),  # a transcript, not an assembly sequence
        ("GRCh38", None, None),
        # Without an assembly.
        ("chr1_KQ031383v1_fix", None, {"reference_type": "ucsc", "accession": "NW_012132914.1"}),
        ("HG1342_HG2282_PATCH", None, {"reference_type": "grc", "accession": "NW_012132914.1"}),
        ("KQ031383.1", None, {"reference_type": "genbank", **KQ}),
        ("KI270721.1", None, {"reference_type": "genbank", "accession": "KI270721.1"}),
        # In GRCh37 and GRCh38, the same sequence.
        ("GL000195.1", None, {"reference_type": "genbank", "accession": "GL000195.1", "refseq": "NT_113901.1"}),
        ("chr1_unknown", None, None),
        ("NM_003002.4", None, None),
    ],
)
def test_resolve_reference_id(assembly_index, reference_id, selector_id, expected):
    assert resolve_reference_id(reference_id, selector_id) == expected


def test_resolve_reference_id_chromosome_name(monkeypatch, tmp_path):
    # Only the GRCh38 index present: chromosome names still give the options of all assemblies.
    (tmp_path / "GRCh38.sequences.json").write_text(
        (Path(__file__).parent / "data" / "GRCh38.sequences.json").read_text()
    )
    monkeypatch.setitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(tmp_path))
    _chromosome_ids.cache_clear()
    for name in ("chr17", "17", "chrM"):
        assert resolve_reference_id(name) == {
            "reference_type": "chromosome", "options": get_chromosome_options(name)
        }
    assert resolve_reference_id("chr1_KQ031383v1_fix") == {
        "reference_type": "ucsc", "accession": "NW_012132914.1"
    }
    _chromosome_ids.cache_clear()


def test_resolve_reference_id_type_precedence(monkeypatch, tmp_path):
    # The same sequence as a GenBank accession in one assembly and a GRC name in another:
    # GenBank goes first (the name is an accession then).
    for assembly_id, key in (("GRCh37", "genbank"), ("GRCh38", "name")):
        index = {"assembly_id": assembly_id, "releases": {"1": "x"},
                 "sequences": {"NT_1.1": {key: "AB000001.1", "releases": ["1"]}}}
        (tmp_path / f"{assembly_id}.sequences.json").write_text(json.dumps(index))
    monkeypatch.setitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(tmp_path))
    _chromosome_ids.cache_clear()
    assert resolve_reference_id("AB000001.1") == {
        "reference_type": "genbank", "accession": "AB000001.1", "refseq": "NT_1.1"
    }
    _chromosome_ids.cache_clear()
