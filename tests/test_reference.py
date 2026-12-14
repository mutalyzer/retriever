import json
from pathlib import Path

import pytest

from mutalyzer_retriever.configuration import settings
from mutalyzer_retriever.reference import (
    ASSEMBLIES,
    ASSEMBLY_ORGANISMS,
    _annotation_releases,
    _chromosome_ids,
    _transcript_versions,
    get_annotation_age,
    get_annotation_assemblies,
    get_annotation_releases,
    get_assemblies_overview,
    get_assembly_chromosome_accession,
    get_assembly_id,
    get_assembly_order,
    get_chromosome_assembly,
    get_chromosome_options,
    get_indexed_sequence,
    get_reference_in_assembly,
    get_sequence_in_assembly,
    get_sequences_indices,
    get_transcript_annotation,
    get_transcript_versions_from_index,
    is_chromosome_name,
    is_still_annotated,
    resolve_reference_id,
    select_transcript_references,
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


@pytest.mark.parametrize(
    "assembly_id,expected",
    [
        ("T2T", 0),
        ("T2T-CHM13v2.0", 0),
        ("GRCh38", 1),
        ("hg38", 1),
        ("GRCh37", 2),
        ("hg19", 2),
        # Unknown ones last.
        ("hg18", 3),
        (None, 3),
    ],
)
def test_get_assembly_order(assembly_id, expected):
    assert get_assembly_order(assembly_id) == expected


@pytest.fixture
def assembly_index(monkeypatch):
    """The sequences indices in tests/data (trimmed GRCh37 and GRCh38)."""
    monkeypatch.setitem(
        settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(Path(__file__).parent / "data")
    )
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()
    yield
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()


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


# NM_182705.3 (RFLNB): partial on the GRCh37 and GRCh38 chromosomes, complete on a GRCh38
# patch.
RFLNB = [
    {
        "id": "NC_000017.10",
        "assemblies": ["GRCh37"],
        "partial": True,
        "differences": "90% coverage",
    },
    {
        "id": "NC_000017.11",
        "assemblies": ["GRCh38"],
        "partial": True,
        "differences": "90% coverage",
    },
    {
        "id": "NC_060941.1",
        "assemblies": ["T2T-CHM13v2"],
        "differences": "7 substitutions",
    },
    {
        "id": "NW_003315951.1",
        "assemblies": ["GRCh37"],
        "partial": True,
        "differences": "90% coverage",
    },
    {"id": "NW_017363817.1", "assemblies": ["GRCh38"], "tag": "MANE Select"},
]
TP53 = [
    {"id": "NC_000017.10", "assemblies": ["GRCh37"]},
    {"id": "NC_000017.11", "assemblies": ["GRCh38"], "tag": "MANE Select"},
    # Made up: the chromosome is kept.
    {"id": "NW_017363817.1", "assemblies": ["GRCh38"]},
]


@pytest.mark.parametrize(
    "references,assembly_id,expected",
    [
        (RFLNB, "GRCh38", "NW_017363817.1"),
        (RFLNB, "hg38", "NW_017363817.1"),
        (RFLNB, "GRCh37", "NC_000017.10"),  # complete nowhere in the assembly
        (RFLNB, "T2T", "NC_060941.1"),
        (TP53, "GRCh38", "NC_000017.11"),
        (TP53, "T2T", None),
        # On both chromosomes X and Y (pseudoautosomal), the complete one is used.
        (
            [
                {"id": "NC_000023.11", "assemblies": ["GRCh38"], "partial": True},
                {"id": "NC_000024.10", "assemblies": ["GRCh38"]},
            ],
            "GRCh38",
            "NC_000024.10",
        ),
    ],
)
def test_get_reference_in_assembly(references, assembly_id, expected):
    assert get_reference_in_assembly(references, assembly_id) == expected


# The newest assembly of the references below is GRCh38.
@pytest.mark.parametrize(
    "reference,expected",
    [
        ({"id": "NC_000009.12", "assemblies": ["GRCh38"]}, 0),
        # Replaced by NM_000077.6 in the newest GRCh38 release.
        (
            {
                "id": "NC_000009.12",
                "assemblies": ["GRCh38"],
                "last_annotation_release": {"GRCh38": "20250801"},
            },
            2,
        ),
        # On a sequence of both assemblies: only in the newest GRCh37 release, or only
        # not in it.
        (
            {
                "id": "NC_012920.1",
                "assemblies": ["GRCh37", "GRCh38"],
                "last_annotation_release": {"GRCh38": None},
            },
            1,
        ),
        (
            {
                "id": "NC_012920.1",
                "assemblies": ["GRCh37", "GRCh38"],
                "last_annotation_release": {"GRCh37": "1"},
            },
            0,
        ),
        (
            {
                "id": "NC_012920.1",
                "assemblies": ["GRCh37", "GRCh38"],
                "last_annotation_release": {"GRCh37": "1", "GRCh38": "2"},
            },
            2,
        ),
    ],
)
def test_get_annotation_age(reference, expected):
    assert get_annotation_age(reference) == expected


@pytest.mark.parametrize(
    "last_release,newest,expected",
    [
        # No history: in the newest release.
        ({}, {"GRCh38": "2"}, True),
        ({}, {}, True),
        # Only in the newest GRCh37 release, on a sequence of both assemblies.
        ({"GRCh38": None}, {"GRCh38": "2", "GRCh37": "7"}, True),
        # Only in older releases, in every assembly.
        ({"GRCh38": "1"}, {"GRCh38": "2"}, False),
        ({"GRCh38": "1", "GRCh37": None}, {"GRCh38": "2", "GRCh37": "7"}, False),
    ],
)
def test_is_still_annotated(last_release, newest, expected):
    assert is_still_annotated(last_release, newest) == expected


@pytest.fixture
def annotation_index(monkeypatch, tmp_path):
    """
    A GRCh38 sequences index with the release names: NC_1.1 in both releases, NW_1.1 (a
    replaced patch) only in the first one.
    """
    index = {
        "assembly_id": "GRCh38",
        "annotation_releases": {"20230315": "RS_2023_03", "20261107": "RS_2026_11"},
        "releases": {"20230315": "GRCh38.p13", "20261107": "GRCh38.p14"},
        "sequences": {
            "NC_1.1": {"releases": ["20230315", "20261107"]},
            "NW_1.1": {"releases": ["20230315"]},
        },
    }
    (tmp_path / "GRCh38.sequences.json").write_text(json.dumps(index))
    monkeypatch.setitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(tmp_path))
    _annotation_releases.cache_clear()
    get_sequences_indices.cache_clear()
    yield
    _annotation_releases.cache_clear()
    get_sequences_indices.cache_clear()


@pytest.mark.parametrize(
    "reference_id,assemblies,last_release,expected",
    [
        ("NC_1.1", ["GRCh38"], None, {"GRCh38": "RS_2026_11"}),
        ("NC_1.1", ["GRCh38"], {"GRCh38": "20230315"}, {"GRCh38": "RS_2023_03"}),
        ("NW_1.1", ["GRCh38"], None, {"GRCh38": "RS_2023_03"}),
        # Never annotated in GRCh37.
        ("NC_1.1", ["GRCh37", "GRCh38"], {"GRCh37": None}, {"GRCh38": "RS_2026_11"}),
    ],
)
def test_get_annotation_releases(
    annotation_index, reference_id, assemblies, last_release, expected
):
    assert get_annotation_releases(reference_id, assemblies, last_release) == expected


@pytest.mark.parametrize(
    "last_release,expected",
    [
        (None, {"GRCh38": "GRCh38.p14"}),
        ({"GRCh38": "20230315"}, {"GRCh38": "GRCh38.p13"}),
    ],
)
def test_get_annotation_assemblies(annotation_index, last_release, expected):
    assert get_annotation_assemblies("NC_1.1", ["GRCh38"], last_release) == expected


@pytest.mark.parametrize(
    "reference_id,releases,expected",
    [
        (
            "NC_1.1",
            ["20230315", "20261107"],
            {
                "assemblies": ["GRCh38"],
                "annotation_releases": {"GRCh38": "RS_2026_11"},
                "annotation_assemblies": {"GRCh38": "GRCh38.p14"},
            },
        ),
        (
            "NC_1.1",
            ["20230315"],
            {
                "assemblies": ["GRCh38"],
                "last_annotation_release": {"GRCh38": "20230315"},
                "annotation_releases": {"GRCh38": "RS_2023_03"},
                "annotation_assemblies": {"GRCh38": "GRCh38.p13"},
            },
        ),
        # Not an assembly sequence (e.g., NG_, LRG, ENST).
        ("NG_1.1", ["20230315", "20261107"], {}),
    ],
)
def test_get_transcript_annotation(annotation_index, reference_id, releases, expected):
    # The history in the model qualifiers.
    qualifiers = {"history": {"releases": {"GRCh38": releases}}}
    assert get_transcript_annotation(reference_id, qualifiers) == expected


def test_get_assemblies_overview(assembly_index):
    assert get_assemblies_overview()["GRCh37"] == {
        "organism": "Homo sapiens (human)",
        "taxon": "9606",
        "sequences": {
            "assembled-molecule": 2,
            "unlocalized-scaffold": 1,
            "unplaced-scaffold": 3,
            "fix-patch": 1,
        },
        # Without the release names in the index.
        "releases": {
            "20190906": {"assembly": "GRCh37.p13"},
            "20220307": {"assembly": "GRCh37.p13"},
            "20240902": {"assembly": "GRCh37.p13"},
        },
    }


def test_get_assemblies_overview_release_names(annotation_index):
    assert get_assemblies_overview()["GRCh38"]["releases"] == {
        "20230315": {"annotation_release": "RS_2023_03", "assembly": "GRCh38.p13"},
        "20261107": {"annotation_release": "RS_2026_11", "assembly": "GRCh38.p14"},
    }


def test_get_indexed_sequence(assembly_index):
    assert list(get_indexed_sequence("NC_012920.1")) == ["GRCh37", "GRCh38"]
    patch = get_indexed_sequence("NW_012132914.1")
    assert patch["GRCh38"]["ucsc"] == "chr1_KQ031383v1_fix"
    assert get_indexed_sequence("NM_182705.3") == {}


@pytest.mark.parametrize(
    "assembly_id,sequence_id,expected",
    [
        ("GRCh38", "NC_000017.11", "NC_000017.11"),
        ("GRCh37", "NC_000017.11", None),
        ("hg38", "NW_012132914.1", "NW_012132914.1"),
        ("GRCh38", "chr1_KQ031383v1_fix", "NW_012132914.1"),
        # A GenBank name: its RefSeq accession.
        ("GRCh38", "KQ031383.1", "NW_012132914.1"),
        ("GRCh38", "chr17", "NC_000017.11"),
        ("T2T", "chr17", "NC_060941.1"),
        ("GRCh37", "chr1_KQ031383v1_fix", None),
        ("hg18", "chr17", None),
        ("GRCh38", "NM_182705.3", None),
    ],
)
def test_get_sequence_in_assembly(assembly_index, assembly_id, sequence_id, expected):
    assert get_sequence_in_assembly(assembly_id, sequence_id) == expected


def test_get_sequence_in_assembly_no_index(monkeypatch):
    monkeypatch.delitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", raising=False)
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()
    # Chromosomes from the stored tables, the rest only with the index.
    assert get_sequence_in_assembly("GRCh38", "chr17") == "NC_000017.11"
    assert get_sequence_in_assembly("GRCh38", "chr1_KQ031383v1_fix") is None
    assert get_assemblies_overview() == {}
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()


@pytest.fixture
def transcript_references_index(monkeypatch):
    index = {
        "NM_003002.4": [{"id": "NC_000011.10"}],
        "NM_003002.10": [{"id": "NC_1.1"}],
        "NM_003002.3": [{"id": "NC_000011.10"}],
        "NM_000001.1": [],
        "ATP6": [{"id": "NC_012920.1"}],
    }
    monkeypatch.setattr(
        "mutalyzer_retriever.reference.get_transcript_references_index", lambda: index
    )
    _transcript_versions.cache_clear()
    yield
    _transcript_versions.cache_clear()


@pytest.mark.parametrize(
    "transcript_id,expected",
    [
        # Oldest first, by version number (10 after 4).
        (
            "NM_003002.4",
            [
                {"id": "NM_003002.3", "references": [{"id": "NC_000011.10"}]},
                {"id": "NM_003002.4", "references": [{"id": "NC_000011.10"}]},
                {"id": "NM_003002.10", "references": [{"id": "NC_1.1"}]},
            ],
        ),
        ("ATP6", [{"id": "ATP6", "references": [{"id": "NC_012920.1"}]}]),
        ("NM_999999.1", []),
    ],
)
def test_get_transcript_versions_from_index(
    transcript_references_index, transcript_id, expected
):
    assert get_transcript_versions_from_index(transcript_id) == expected


def test_select_transcript_references_still_annotated_first():
    references = [
        {
            "id": "NC_000009.12",
            "assemblies": ["GRCh38"],
            "last_annotation_release": {"GRCh38": "20250801"},
        },
        {
            "id": "NT_1.1",
            "assemblies": ["GRCh37", "GRCh38"],
            "last_annotation_release": {"GRCh38": None},
        },
        {"id": "NW_1.1", "assemblies": ["GRCh38"]},
    ]
    assert [r["id"] for r in select_transcript_references(references)] == [
        "NW_1.1",
        "NT_1.1",
        "NC_000009.12",
    ]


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
