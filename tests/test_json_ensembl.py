import pytest
import requests

from mutalyzer_retriever import parser
from mutalyzer_retriever.parsers.json_ensembl import _seq_from_rest


def _tark_results(biotype="protein_coding"):
    return {
        "results": [
            {
                "stable_id": "ENST00000000000",
                "stable_id_version": 1,
                "assembly": "GRCh38",
                "loc_region": "1",
                "loc_start": 10,
                "loc_end": 20,
                "loc_strand": 1,
                "exons": [],
                "translations": [],
                "genes": [
                    {
                        "stable_id": "ENSG00000000000",
                        "stable_id_version": 1,
                        "assembly": "GRCh38",
                        "loc_start": 10,
                        "loc_end": 20,
                        "loc_strand": 1,
                        "name": "GENE",
                    }
                ],
                "biotype": biotype,
            }
        ]
    }


def test_json_parse_does_not_fetch_sequence(monkeypatch):
    def seq_from_rest(*args, **kwargs):
        raise AssertionError("json_ensembl.parse() should not fetch sequence")

    monkeypatch.setattr(
        "mutalyzer_retriever.parsers.json_ensembl._seq_from_rest", seq_from_rest
    )

    model = parser.parse(_tark_results(), "json")

    assert model["type"] == "record"


@pytest.mark.parametrize(
    "biotype, transcript_type, qualifier",
    [
        ("nonsense_mediated_decay", "mRNA", None),
        # As written as transcript in the GFF3: the biotype is kept.
        ("protein_coding_CDS_not_defined", "mRNA", "protein_coding_CDS_not_defined"),
        # E.g., ENST00000421469.3; ENST00000421469.2 is lincRNA, lncRNA since Ensembl 97.
        ("lncRNA", "ncRNA", "lncRNA"),
        ("lincRNA", "ncRNA", "lincRNA"),
        ("processed_transcript", "ncRNA", "processed_transcript"),
        ("processed_pseudogene", "ncRNA", "processed_pseudogene"),
        ("polymorphic_pseudogene", "mRNA", None),
        ("TEC", "ncRNA", "TEC"),
        # Gene segments: not decided yet, as in Tark.
        ("TR_V_gene", "TR_V_gene", "TR_V_gene"),
    ],
)
def test_json_parse_transcript_type(biotype, transcript_type, qualifier):
    model = parser.parse(_tark_results(biotype), "json")

    transcript = model["features"][0]["features"][0]
    assert transcript["type"] == transcript_type
    assert transcript["qualifiers"].get("biotype") == qualifier


def _unavailable(*args, **kwargs):
    response = requests.Response()
    response.status_code = 503
    return response


def _timeout(*args, **kwargs):
    raise requests.exceptions.ReadTimeout("Read timed out.")


@pytest.mark.parametrize("get", [_unavailable, _timeout])
def test_seq_from_rest_connection_error(get, monkeypatch):
    monkeypatch.setattr("mutalyzer_retriever.parsers.json_ensembl.requests.get", get)

    with pytest.raises(ConnectionError):
        _seq_from_rest("GRCh38", "1", 1, 10, 20, timeout=1)
