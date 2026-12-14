import json
import os
from concurrent.futures import ThreadPoolExecutor

import pytest
import requests

from mutalyzer_retriever.configuration import DEFAULT_TIMEOUT
from mutalyzer_retriever.retriever import (
    InvalidReferenceId,
    NoReferenceError,
    NoReferenceRetrieved,
    _fetch_unknown_source,
    _link,
    _raise_error,
    extract_feature_model,
    get_annotations_from_file_cache,
    get_chromosome_from_selector,
    get_from_file_cache,
    get_gene_references,
    get_gene_suggestions,
    get_overlap_models,
    get_reference_model,
    get_reference_model_segmented,
    get_transcript_references,
    get_transcript_versions,
    retrieve_raw,
)


def test_raise_error_all_name_errors_means_not_retrieved():
    status = {
        "lrg": {"errors": [NameError("not lrg")]},
        "ncbi": {"errors": [NameError("not found")]},
        "ensembl": {"errors": [NameError("not found")]},
    }
    with pytest.raises(NoReferenceRetrieved):
        _raise_error(status)


def test_raise_error_non_name_error_means_uncertain():
    status = {
        "lrg": {"errors": [NameError("not lrg")]},
        "ncbi": {"errors": [ConnectionError("network down")]},
        "ensembl": {"errors": [NameError("not found")]},
    }
    with pytest.raises(NoReferenceError) as exc_info:
        _raise_error(status)
    assert exc_info.value.uncertain_sources == ["ncbi"]


def test_fetch_unknown_source_lrg_succeeds_first(monkeypatch):
    def fetch_lrg(reference_id, timeout):
        return "lrg content"

    def fail(*args, **kwargs):
        raise AssertionError("should not be reached once lrg succeeds")

    monkeypatch.setattr("mutalyzer_retriever.retriever.lrg.fetch_lrg", fetch_lrg)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ncbi.fetch", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ensembl.fetch", fail)

    assert _fetch_unknown_source("LRG_1", None, None) == ("lrg content", "lrg", "lrg")


def test_fetch_unknown_source_falls_back_lrg_to_ncbi(monkeypatch):
    def fail_lrg(reference_id, timeout):
        raise NameError("not an lrg id")

    def fetch_ncbi(reference_id, reference_type, size_off, timeout):
        return "ncbi content", "gff3"

    def fail_ensembl(*args, **kwargs):
        raise AssertionError("should not be reached once ncbi succeeds")

    monkeypatch.setattr("mutalyzer_retriever.retriever.lrg.fetch_lrg", fail_lrg)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ncbi.fetch", fetch_ncbi)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ensembl.fetch", fail_ensembl)

    assert _fetch_unknown_source("NM_1.1", None, None) == (
        "ncbi content",
        "gff3",
        "ncbi",
    )


def test_fetch_unknown_source_falls_back_ncbi_to_ensembl(monkeypatch):
    def fail(*args, **kwargs):
        raise NameError("not found")

    def fetch_ensembl(reference_id, reference_type, reference_source, timeout):
        return "ensembl content", "gff3"

    monkeypatch.setattr("mutalyzer_retriever.retriever.lrg.fetch_lrg", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ncbi.fetch", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ensembl.fetch", fetch_ensembl)

    assert _fetch_unknown_source("ENST00000000000", None, None) == (
        "ensembl content",
        "gff3",
        "ensembl",
    )


def test_fetch_unknown_source_all_fail_raises_not_retrieved(monkeypatch):
    def fail(*args, **kwargs):
        raise NameError("not found")

    monkeypatch.setattr("mutalyzer_retriever.retriever.lrg.fetch_lrg", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ncbi.fetch", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ensembl.fetch", fail)

    with pytest.raises(NoReferenceRetrieved):
        _fetch_unknown_source("BOGUS_ID", None, None)


@pytest.mark.parametrize(
    "r_id, position, character",
    [
        ("NM_006231,4:C.133C>T", 9, ","),
        ("NG_017003,", 9, ","),
        ("NM_006231 NM_000059", 9, " "),
        ("1018191682", None, None),
    ],
)
def test_retrieve_raw_rejects_non_ids_without_fetching(
    monkeypatch, r_id, position, character
):
    def fail(*args, **kwargs):
        raise AssertionError("nothing should be fetched")

    monkeypatch.setattr("mutalyzer_retriever.retriever.lrg.fetch_lrg", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ncbi.fetch", fail)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ensembl.fetch", fail)

    with pytest.raises(InvalidReferenceId) as e:
        retrieve_raw(r_id)
    assert (e.value.position, e.value.character) == (position, character)
    assert isinstance(e.value, NoReferenceRetrieved)


def test_fetch_unknown_source_unexpected_ncbi_error_propagates(monkeypatch):
    def fail_lrg(reference_id, timeout):
        raise NameError("not an lrg id")

    def broken_ncbi(*args, **kwargs):
        raise RuntimeError("something genuinely broke")

    def fail_ensembl(*args, **kwargs):
        raise AssertionError("should not be reached, ncbi error must propagate")

    monkeypatch.setattr("mutalyzer_retriever.retriever.lrg.fetch_lrg", fail_lrg)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ncbi.fetch", broken_ncbi)
    monkeypatch.setattr("mutalyzer_retriever.retriever.ensembl.fetch", fail_ensembl)

    with pytest.raises(RuntimeError, match="something genuinely broke"):
        _fetch_unknown_source("NM_1.1", None, None)


def _sample_annotations():
    return {
        "id": "NC_000001.1",
        "type": "record",
        "features": [
            {
                "id": "gene1",
                "type": "gene",
                "features": [
                    {
                        "id": "mrna1",
                        "type": "mRNA",
                        "features": [
                            {"id": "exon1", "type": "exon"},
                            {"id": "cds1", "type": "CDS"},
                        ],
                    },
                    {
                        "id": "mrna2",
                        "type": "mRNA",
                        "features": [{"id": "exon2", "type": "exon"}],
                    },
                ],
            }
        ],
    }


def test_extract_feature_model_not_found():
    assert extract_feature_model(_sample_annotations(), "nonexistent") == (
        None,
        False,
        False,
    )


def test_extract_feature_model_keeps_ancestors_and_descendants_by_default():
    model, _, _ = extract_feature_model(_sample_annotations(), "mrna1")
    # ancestor chain (record -> gene) is kept, mrna2 is pruned, mrna1 keeps its exons
    gene = model["features"][0]
    assert [f["id"] for f in gene["features"]] == ["mrna1"]
    assert [f["id"] for f in gene["features"][0]["features"]] == ["exon1", "cds1"]


def test_extract_feature_model_descendants_false_drops_matched_features():
    model, _, _ = extract_feature_model(
        _sample_annotations(), "mrna1", descendants=False
    )
    mrna = model["features"][0]["features"][0]
    assert mrna["id"] == "mrna1"
    assert "features" not in mrna


def test_extract_feature_model_ancestors_false_returns_match_only():
    model, _, _ = extract_feature_model(_sample_annotations(), "mrna1", ancestors=False)
    assert model["id"] == "mrna1"
    assert [f["id"] for f in model["features"]] == ["exon1", "cds1"]


def test_extract_feature_model_siblings_true_keeps_unmatched_siblings():
    model, _, _ = extract_feature_model(_sample_annotations(), "mrna1", siblings=True)
    gene = model["features"][0]
    assert [f["id"] for f in gene["features"]] == ["mrna1", "mrna2"]


class _Response:
    def __init__(self, status_code, text):
        self.status_code = status_code
        self.text = text

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(self.status_code)


def test_get_reference_model_segmented_api_cache(monkeypatch):
    calls = []
    responses = [
        _Response(200, '{"id": "NC_000011.10"}'),
        _Response(500, '{"error": "unavailable"}'),
    ]

    def get(url, params, timeout):
        calls.append((requests.Request("GET", url, params=params).prepare().url, timeout))
        return responses.pop(0)

    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: "http://cache")
    monkeypatch.setattr("mutalyzer_retriever.retriever.requests.get", get)
    monkeypatch.setattr(
        "mutalyzer_retriever.retriever.get_from_file_cache",
        lambda r_id: {"annotations": {"id": r_id}, "sequence": {}},
    )

    assert get_reference_model_segmented(
        "NC_000011.10", "NM_003002.4&x=1", timeout=20
    ) == {"id": "NC_000011.10"}
    # An HTTP error falls back to the file cache (which has no NM_Y).
    assert get_reference_model_segmented("NC_000011.10", "NM_Y") is None
    # Without a feature the file cache is used, which also gives the sequence.
    assert get_reference_model_segmented("NC_000011.10") == {
        "annotations": {"id": "NC_000011.10"},
        "sequence": {},
    }
    assert calls == [
        (
            "http://cache/reference_model_segmented/NC_000011.10?feature_id=NM_003002.4%26x%3D1"
            "&siblings=False&ancestors=True&descendants=True",
            20,
        ),
        (
            "http://cache/reference_model_segmented/NC_000011.10?feature_id=NM_Y"
            "&siblings=False&ancestors=True&descendants=True",
            DEFAULT_TIMEOUT,
        ),
    ]


def test_annotations_file_cache_miss_not_cached(monkeypatch, tmp_path):
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_dir", lambda: str(tmp_path))

    assert get_annotations_from_file_cache("NM_000000.1") is None
    (tmp_path / "NM_000000.1.annotations").write_text('{"id": "NM_000000.1"}')
    assert get_annotations_from_file_cache("NM_000000.1") == {"id": "NM_000000.1"}


ENSEMBL_MODEL = {
    "id": "17",
    "features": [
        {
            "id": "ENSG00000141510",
            "qualifiers": {"version": "21"},
            "features": [{"id": "ENST00000269305", "qualifiers": {"version": "9"}}],
        }
    ],
}


def _file_cache(monkeypatch, tmp_path, annotations, link=None, seq="ACGT"):
    """A file cache in tmp_path, to which get_reference_model adds this model."""
    retriever = "mutalyzer_retriever.retriever"
    monkeypatch.setattr(f"{retriever}.cache_dir", lambda: str(tmp_path))
    monkeypatch.setattr(f"{retriever}.cache_add", lambda: True)
    monkeypatch.setattr(f"{retriever}.cache_link", lambda: link)
    monkeypatch.setattr(f"{retriever}.get_from_api_cache", lambda *args: None)
    monkeypatch.setattr(
        f"{retriever}.retrieve_model",
        lambda r_id, timeout: {"annotations": annotations, "sequence": {"seq": seq}},
    )


def _write_annotations(path, ref_id):
    path.write_text(json.dumps({"id": ref_id}))


@pytest.mark.parametrize(
    "r_id, annotations, link, cached",
    [
        # Under the id retrieved; with links, the unversioned id asked points to it.
        ("NM_032373", {"id": "NM_032373.5"}, True,
         {"NM_032373.5": None, "NM_032373": "NM_032373.5"}),
        ("NM_032373", {"id": "NM_032373.5"}, None, {"NM_032373.5": None}),
        ("ENST00000269305", ENSEMBL_MODEL, True,
         {"ENST00000269305.9": None, "ENST00000269305": "ENST00000269305.9"}),
        ("ENSG00000141510", ENSEMBL_MODEL, True,
         {"ENSG00000141510.21": None, "ENSG00000141510": "ENSG00000141510.21"}),
        ("ENST00000269305.9", ENSEMBL_MODEL, None, {"ENST00000269305.9": None}),
        ("NM_032373.5", {"id": "NM_032373.5"}, True, {"NM_032373.5": None}),
        ("LRG_1", {"id": "LRG_1"}, True, {"LRG_1": None}),
        ("ab009973.1", {"id": "AB009973.1"}, None, {"AB009973.1": None}),
        # Another version than the one asked: no alias.
        ("NM_032373.4", {"id": "NM_032373.5"}, True, {"NM_032373.5": None}),
        # Not the accession asked: not cached.
        ("NM_032373", {"id": "NC_000001.11"}, True, {}),
    ],
)
def test_file_cache_retrieved_id(monkeypatch, tmp_path, r_id, annotations, link, cached):
    _file_cache(monkeypatch, tmp_path, annotations, link)

    get_reference_model(r_id)

    extensions = (".annotations", ".sequence")
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(
        name + extension for name in cached for extension in extensions
    )
    for name, target in cached.items():
        for extension in extensions:
            path = tmp_path / (name + extension)
            assert (os.readlink(path) if path.is_symlink() else None) == (
                target and target + extension
            )


@pytest.mark.parametrize("with_sequence", [True, False])
def test_file_cache_link_keeps_versioned_model(monkeypatch, tmp_path, with_sequence):
    _file_cache(monkeypatch, tmp_path, {"id": "NC_000001.11"}, link=True)
    # E.g., the merged model of an assembly build, with historical transcripts.
    merged = {"id": "NC_000001.11", "merged": True}
    (tmp_path / "NC_000001.11.annotations").write_text(json.dumps(merged))
    if with_sequence:
        (tmp_path / "NC_000001.11.sequence").write_text("ACGT")

    model = get_reference_model("NC_000001")

    assert (tmp_path / "NC_000001.annotations").is_symlink()
    assert json.loads((tmp_path / "NC_000001.annotations").read_text()) == merged
    assert (tmp_path / "NC_000001.11.sequence").read_text() == "ACGT"
    # The first request gives what the next ones read from the cache.
    assert model["annotations"] == merged


def test_file_cache_link_concurrent(tmp_path):
    (tmp_path / "NM_000001.1.annotations").write_text("{}")
    target, name = "NM_000001.1.annotations", "NM_000001.annotations"
    with ThreadPoolExecutor(8) as executor:
        futures = [executor.submit(_link, tmp_path, target, name) for _ in range(200)]
        for future in futures:
            future.result()

    assert os.readlink(tmp_path / name) == target
    assert sorted(p.name for p in tmp_path.iterdir()) == [target, name]


def test_file_cache_link_repointed_is_read_again(monkeypatch, tmp_path):
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_dir", lambda: str(tmp_path))
    for ref_id in ("NM_000001.1", "NM_000001.2"):
        _write_annotations(tmp_path / f"{ref_id}.annotations", ref_id)

    _link(tmp_path, "NM_000001.1.annotations", "NM_000001.annotations")
    assert get_annotations_from_file_cache("NM_000001") == {"id": "NM_000001.1"}
    _link(tmp_path, "NM_000001.2.annotations", "NM_000001.annotations")
    assert get_annotations_from_file_cache("NM_000001") == {"id": "NM_000001.2"}


def test_api_cache_sequence_of_the_returned_version(monkeypatch, tmp_path):
    retriever = "mutalyzer_retriever.retriever"
    monkeypatch.setattr(f"{retriever}.cache_dir", lambda: str(tmp_path))
    monkeypatch.setattr(f"{retriever}.cache_url", lambda: "http://cache")
    monkeypatch.setattr(
        f"{retriever}.requests.get",
        lambda url, params, timeout: _Response(200, '{"id": "NC_000011.10"}'),
    )
    (tmp_path / "NC_000011.10.sequence").write_text("AAAA")
    (tmp_path / "NC_000011.9.sequence").write_text("CCCC")
    # A local alias pointing to another version than the one the API chose.
    os.symlink("NC_000011.9.sequence", tmp_path / "NC_000011.sequence")

    model = get_reference_model("NC_000011")

    assert model["annotations"] == {"id": "NC_000011.10", "source": "api_cache"}
    assert model["sequence"] == {"seq": "AAAA"}


def test_file_cache_alias_sequence_of_the_same_version(monkeypatch, tmp_path):
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_dir", lambda: str(tmp_path))
    for ref_id, seq in (("NC_000011.9", "CCCC"), ("NC_000011.10", "AAAA")):
        _write_annotations(tmp_path / f"{ref_id}.annotations", ref_id)
        (tmp_path / f"{ref_id}.sequence").write_text(seq)
    # Between the two replacements of link_unversioned: only the annotations repointed.
    os.symlink("NC_000011.10.annotations", tmp_path / "NC_000011.annotations")
    os.symlink("NC_000011.9.sequence", tmp_path / "NC_000011.sequence")

    assert get_from_file_cache("NC_000011") == {
        "annotations": {"id": "NC_000011.10"},
        "sequence": {"seq": "AAAA"},
    }


def test_file_cache_unversioned_file_left(monkeypatch, tmp_path):
    _file_cache(monkeypatch, tmp_path, {"id": "NC_000011.10"}, seq="AAAA")
    # An older version, cached once under the id asked, its sequence missing.
    _write_annotations(tmp_path / "NC_000011.annotations", "NC_000011.9")

    model = get_reference_model("NC_000011")

    assert model["annotations"] == {"id": "NC_000011.10"}
    assert json.loads((tmp_path / "NC_000011.annotations").read_text()) == {
        "id": "NC_000011.9"
    }
    assert (tmp_path / "NC_000011.10.sequence").read_text() == "AAAA"
    # Not the annotations read before: the retrieved version again.
    assert get_reference_model("NC_000011") == model


def test_file_cache_unversioned_alias_left(monkeypatch, tmp_path):
    _file_cache(monkeypatch, tmp_path, {"id": "NC_000011.10"}, seq="AAAA")
    # An alias of an earlier run with links, its sequence missing.
    _write_annotations(tmp_path / "NC_000011.9.annotations", "NC_000011.9")
    os.symlink("NC_000011.9.annotations", tmp_path / "NC_000011.annotations")

    get_reference_model("NC_000011")

    older = json.loads((tmp_path / "NC_000011.9.annotations").read_text())
    assert older == {"id": "NC_000011.9"}
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "NC_000011.10.annotations",
        "NC_000011.10.sequence",
        "NC_000011.9.annotations",
        "NC_000011.annotations",
    ]


@pytest.mark.parametrize(
    "reference_id, asked",
    [
        # Ensembl ids as given, for now (see _checked_id).
        ("enst00000269305.9", "enst00000269305.9"),
        ("Nm_032373", "NM_032373"),
        ("lrg_1", "LRG_1"),
        ("ab009973.1", "AB009973.1"),
        ("u12345", "U12345"),
        ("aekp01000001", "AEKP01000001"),
        # Not a known id: as it is.
        ("zz_123", "zz_123"),
        ("tp53", "tp53"),
    ],
)
def test_retrieve_raw_known_id_case(monkeypatch, reference_id, asked):
    fetched = []

    def fetch(reference_id, *args):
        fetched.append(reference_id)
        return "content", "gff3", "ncbi"

    monkeypatch.setattr("mutalyzer_retriever.retriever._fetch_unknown_source", fetch)
    retrieve_raw(reference_id)
    assert fetched == [asked]


def test_file_cache_known_id_case(monkeypatch, tmp_path):
    _file_cache(monkeypatch, tmp_path, {"id": "NM_032373.5"})

    assert get_reference_model("nm_032373.5")["annotations"] == {"id": "NM_032373.5"}
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "NM_032373.5.annotations", "NM_032373.5.sequence"
    ]
    # Read from the cache, also when asked in another case.
    monkeypatch.setattr("mutalyzer_retriever.retriever.retrieve_model", None)
    assert get_reference_model("Nm_032373.5")["annotations"] == {"id": "NM_032373.5"}


def test_get_transcript_references_api_cache(monkeypatch):
    urls = []
    responses = [_Response(200, '[{"id": "NW_017363817.1", "assemblies": ["GRCh38"]}]'), _Response(500, "")]

    def get(url, timeout):
        urls.append(url)
        return responses.pop(0)

    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: "http://cache")
    monkeypatch.setattr("mutalyzer_retriever.retriever.requests.get", get)
    # The local index is not read when the cache API is set.
    monkeypatch.setattr("mutalyzer_retriever.retriever.get_transcript_references_index", None)

    assert get_transcript_references("NM_182705.3") == [{"id": "NW_017363817.1", "assemblies": ["GRCh38"]}]
    assert get_transcript_references("NM_182705.3") == []
    assert urls == ["http://cache/transcript_references/NM_182705.3"] * 2


def test_get_gene_references_api_cache(monkeypatch):
    urls = []
    references = [{"id": "NC_000011.10", "assemblies": ["GRCh38"], "transcripts": [{"id": "NM_003002.4"}]}]
    responses = [_Response(200, json.dumps(references)), _Response(500, "")]

    def get(url, timeout):
        urls.append(url)
        return responses.pop(0)

    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: "http://cache")
    monkeypatch.setattr("mutalyzer_retriever.retriever.requests.get", get)
    monkeypatch.setattr("mutalyzer_retriever.retriever.get_gene_references_index", None)

    assert get_gene_references("SDHD") == references
    assert get_gene_references("SDHD") == []
    assert urls == ["http://cache/gene_references/SDHD"] * 2


def test_get_chromosome_from_selector_local(monkeypatch):
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: None)
    monkeypatch.setattr(
        "mutalyzer_retriever.retriever.get_transcript_references_index",
        lambda: {"NM_182705.3": [{"id": "NW_017363817.1", "assemblies": ["GRCh38"]}]},
    )
    monkeypatch.setattr(
        "mutalyzer_retriever.retriever.get_gene_references_index",
        lambda: {"RFLNB": [{"id": "NC_000017.11", "assemblies": ["GRCh38"], "transcripts": []}]},
    )
    assert get_chromosome_from_selector("GRCH38", "NM_182705.3") == "NW_017363817.1"
    assert get_chromosome_from_selector("GRCH37", "NM_182705.3") is None
    assert get_chromosome_from_selector("GRCH38", "RFLNB") == "NC_000017.11"
    assert get_chromosome_from_selector("GRCH38", "HGNC:1") is None  # needs the cache API


def test_get_transcript_versions_api_cache(monkeypatch):
    urls = []
    versions = [{"id": "NM_003002.3", "references": []}, {"id": "NM_003002.4", "references": []}]

    def get(url, timeout):
        urls.append(url)
        return _Response(200, json.dumps(versions))

    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: "http://cache")
    monkeypatch.setattr("mutalyzer_retriever.retriever.requests.get", get)
    monkeypatch.setattr("mutalyzer_retriever.retriever.get_transcript_versions_from_index", None)

    assert get_transcript_versions("NM_003002.3") == versions
    assert urls == ["http://cache/transcript_versions/NM_003002.3"]


def test_get_gene_suggestions_local(monkeypatch):
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: None)
    transcripts = [{"id": "NM_003002.4", "tag": "MANE Select"}]
    monkeypatch.setattr(
        "mutalyzer_retriever.retriever.get_gene_references_index",
        lambda: {"SDHD": [{"id": "NC_000011.10", "assemblies": ["GRCh38"], "transcripts": transcripts}]},
    )
    assert get_gene_suggestions("SDHD") == {"NC_000011.10": transcripts}
    assert get_gene_suggestions("XYZ") is None


def test_get_gene_suggestions_separate_loci(monkeypatch):
    # CNTNAP3B has two loci on NC_000009.11: the transcripts of both.
    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: None)
    monkeypatch.setattr(
        "mutalyzer_retriever.retriever.get_gene_references_index",
        lambda: {"CNTNAP3B": [
            {"id": "NC_000009.11", "assemblies": ["GRCh37"], "transcripts": [{"id": "NM_001201380.3"}]},
            {"id": "NC_000009.11", "assemblies": ["GRCh37"], "transcripts": [{"id": "NM_001201380.2"}]}]},
    )
    assert get_gene_suggestions("CNTNAP3B") == {
        "NC_000009.11": [{"id": "NM_001201380.3"}, {"id": "NM_001201380.2"}]}


def test_segmented_and_overlap_known_id_case(monkeypatch):
    urls = []

    def get(url, params, timeout):
        urls.append(url)
        return _Response(200, '{"id": "NC_000011.10"}')

    monkeypatch.setattr("mutalyzer_retriever.retriever.cache_url", lambda: "http://cache")
    monkeypatch.setattr("mutalyzer_retriever.retriever.requests.get", get)

    get_reference_model_segmented("nc_000011.10", "NM_003002.4")
    get_overlap_models("nc_000011.10", 1, 2)
    assert urls == [
        "http://cache/reference_model_segmented/NC_000011.10",
        "http://cache/overlap/NC_000011.10",
    ]


@pytest.mark.parametrize(
    "function",
    [
        get_reference_model,
        get_reference_model_segmented,
        lambda r_id: get_overlap_models(r_id, 1, 2),
        retrieve_raw,
    ],
)
def test_invalid_reference_id_checked_first(monkeypatch, function):
    # Before any cache lookup or parsing of the id.
    retriever = "mutalyzer_retriever.retriever"
    monkeypatch.setattr(f"{retriever}.cache_url", lambda: "http://cache")
    monkeypatch.setattr(f"{retriever}.requests.get", None)
    with pytest.raises(InvalidReferenceId):
        function("NM_000088.²")
