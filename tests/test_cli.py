import json
from pathlib import Path

import pytest

from mutalyzer_retriever.cli import (
    _assembly,
    _assembly_index,
    _endpoint,
    _from_file,
    _ncbi_references_index,
    _related,
    _retrieve_assemblies,
    _retrieve_model,
    _retrieve_raw,
    _transcript_versions,
    parse_args,
)
from mutalyzer_retriever.configuration import DEFAULT_TIMEOUT, settings
from mutalyzer_retriever.reference import _chromosome_ids, get_sequences_indices


def test_retrieve_raw():
    command = "--id ref_id"
    args = parse_args(command.split())

    assert args.id == "ref_id"
    assert args.parse is False

    assert args.command is None
    assert args.indent is None
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _retrieve_raw


def test_retrieve_model():
    command = "--id ref_id --parse"
    args = parse_args(command.split())

    assert args.id == "ref_id"
    assert args.parse is True

    assert args.command is None
    assert args.indent is None
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _retrieve_model


def test_retrieve_model_indent():
    command = "--id ref_id --parse --indent 2"
    args = parse_args(command.split())

    assert args.id == "ref_id"
    assert args.parse is True
    assert args.indent == 2

    assert args.command is None
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _retrieve_model


def test_related():
    command = "--id ref_id --related"
    args = parse_args(command.split())

    assert args.id == "ref_id"
    assert args.related is True

    assert args.parse is False
    assert args.indent is None
    assert args.command is None
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _related


def test_from_file():
    command = "from_file --paths some.gff3 some.fasta"
    args = parse_args(command.split())

    assert args.command == "from_file"
    assert args.paths == ["some.gff3", "some.fasta"]

    assert args.id is None
    assert args.indent is None
    assert args.parse is False
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _from_file


def test_from_file_indent():
    command = "--indent 2 from_file --paths some.gff3 some.fasta"
    args = parse_args(command.split())

    assert args.command == "from_file"
    assert args.paths == ["some.gff3", "some.fasta"]

    assert args.id is None
    assert args.indent == 2
    assert args.parse is False
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _from_file


def test_ncbi_assemblies():
    command = "ncbi_assemblies --input downloads --output models"
    args = parse_args(command.split())

    assert args.command == "ncbi_assemblies"
    assert args.downloaded is False
    assert args.input == "downloads"
    assert args.output == "models"

    assert args.id is None
    assert args.indent is None
    assert args.parse is False
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _retrieve_assemblies


def test_ncbi_assemblies_downloaded():
    command = "ncbi_assemblies --input downloads --output models --downloaded"
    args = parse_args(command.split())

    assert args.command == "ncbi_assemblies"
    assert args.downloaded is True
    assert args.input == "downloads"
    assert args.output == "models"
    assert args.index_output == "./ncbi_assembly_index"

    assert args.id is None
    assert args.indent is None
    assert args.parse is False
    assert args.related is False
    assert args.sizeoff is False
    assert args.source is None
    assert args.timeout == DEFAULT_TIMEOUT
    assert args.type is None

    assert _endpoint(args) == _retrieve_assemblies


def test_ncbi_references_index():
    command = "ncbi_references_index --models models --output index"
    args = parse_args(command.split())

    assert args.command == "ncbi_references_index"
    assert args.models == "models"
    assert args.output == "index"

    assert _endpoint(args) == _ncbi_references_index


@pytest.mark.parametrize(
    "command,endpoint",
    [
        ("--id NM_182705.3 --assembly_index", _assembly_index),
        ("--assembly_index", _assembly_index),
        ("--id NM_003002.3 --transcript_versions", _transcript_versions),
        ("--id NM_182705.3 --assembly GRCh38", _assembly),
    ],
)
def test_assembly_index_options(command, endpoint):
    assert _endpoint(parse_args(command.split())) == endpoint


@pytest.mark.parametrize(
    "command",
    [
        # One operation on the id at a time.
        "--id NM_003002.3 --transcript_versions --assembly GRCh38",
        "--id NM_003002.3 --assembly_index --related",
        "--id NG_012337.1 -p --related",
        # Without the id.
        "--transcript_versions",
        "--assembly GRCh38",
        # With a command.
        "--assembly_index ncbi_assemblies",
        "--id X --assembly GRCh38 ncbi_references_index",
        "--id X -p from_file --paths some.gff3",
    ],
)
def test_assembly_index_options_errors(command):
    with pytest.raises(SystemExit):
        parse_args(command.split())


def test_assembly_empty():
    # E.g., from an empty shell variable.
    with pytest.raises(SystemExit):
        parse_args(["--id", "X", "--assembly", ""])


@pytest.fixture
def index(monkeypatch):
    """The trimmed sequences indices in tests/data, without the cache API."""
    monkeypatch.setitem(
        settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(Path(__file__).parent / "data")
    )
    monkeypatch.delitem(settings, "MUTALYZER_API_URL", raising=False)
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()
    yield
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()


def _run(command, capsys):
    """The output and the notes of a command."""
    args = parse_args(command.split())
    _endpoint(args)(args)
    captured = capsys.readouterr()
    return json.loads(captured.out), captured.err


def test_assembly_index_every_index(index, capsys, monkeypatch):
    # An id known to all the indices.
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_transcript_references",
        lambda i, t: [{"id": "NC_1.1"}],
    )
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_gene_references", lambda i, t: [{"id": "NC_2.1"}]
    )
    output, _ = _run("--id NC_012920.1 --assembly_index", capsys)
    assert output["transcript_references"] == [{"id": "NC_1.1"}]
    assert output["gene_references"] == [{"id": "NC_2.1"}]
    assert list(output["sequences"]) == ["GRCh37", "GRCh38"]


def test_assembly_index_unknown(index, capsys, monkeypatch):
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_transcript_references", lambda i, t: []
    )
    monkeypatch.setattr("mutalyzer_retriever.cli.get_gene_references", lambda i, t: [])
    output, notes = _run("--id XYZ1 --assembly_index", capsys)
    assert output == {}
    # The references indices are not in tests/data.
    assert notes.startswith("No transcript_references.json, gene_references.json in ")


def test_assembly_index_overview(index, capsys):
    output, _ = _run("--assembly_index", capsys)
    assert list(output) == ["GRCh37", "GRCh38"]
    assert output["GRCh38"]["releases"]["20250801"] == {"assembly": "GRCh38.p14"}


def test_transcript_versions(index, capsys, monkeypatch):
    versions = [{"id": "NM_003002.3", "references": []}]
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_transcript_versions", lambda i, t: versions
    )
    output, _ = _run("--id NM_003002.3 --transcript_versions", capsys)
    assert output == versions


@pytest.mark.parametrize(
    "command,expected",
    [
        ("--id NC_000017.11 --assembly GRCh38", "NC_000017.11"),
        ("--id NC_000017.11 --assembly GRCh37", None),
        ("--id chr1_KQ031383v1_fix --assembly hg38", "NW_012132914.1"),
        ("--id KQ031383.1 --assembly GRCh38", "NW_012132914.1"),
        ("--id chr17 --assembly T2T", "NC_060941.1"),
        # Not a sequence: a transcript or a gene.
        ("--id NM_182705.3 --assembly GRCh38", "NW_017363817.1"),
    ],
)
def test_assembly(index, capsys, monkeypatch, command, expected):
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_chromosome_from_selector",
        lambda a, s, t: (
            "NW_017363817.1" if s == "NM_182705.3" and a == "GRCH38" else None
        ),
    )
    output, _ = _run(command, capsys)
    assert output == {"id": expected}


def test_assembly_unknown(index, capsys):
    output, notes = _run("--id chr17 --assembly hg18", capsys)
    assert output == {"id": None}
    assert "Unknown assembly: hg18." in notes


def test_assembly_index_not_set(capsys, monkeypatch):
    monkeypatch.delitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", raising=False)
    monkeypatch.delitem(settings, "MUTALYZER_API_URL", raising=False)
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_chromosome_from_selector", lambda a, s, t: None
    )
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()
    # Chromosomes from the stored tables: found, so no note.
    assert _run("--id chr17 --assembly GRCh38", capsys) == ({"id": "NC_000017.11"}, "")
    # A patch only with the index.
    output, notes = _run("--id chr1_KQ031383v1_fix --assembly GRCh38", capsys)
    assert output == {"id": None}
    assert notes.startswith("MUTALYZER_ASSEMBLY_INDEX_DIR is not set")
    _chromosome_ids.cache_clear()
    get_sequences_indices.cache_clear()


def test_transcript_versions_api_cache(capsys, monkeypatch):
    # No local index needed: the cache API reads it.
    monkeypatch.delitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", raising=False)
    monkeypatch.setitem(settings, "MUTALYZER_API_URL", "http://cache")
    monkeypatch.setattr(
        "mutalyzer_retriever.cli.get_transcript_versions", lambda i, t: []
    )
    output, notes = _run("--id NM_003002.3 --transcript_versions", capsys)
    assert output == []
    assert notes == ""
