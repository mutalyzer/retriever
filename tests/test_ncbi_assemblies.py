import json
from pathlib import Path

import pytest

from mutalyzer_retriever.sources import ncbi_assemblies
from mutalyzer_retriever.sources.ncbi_assemblies import (
    _merge,
    _start_history,
    get_annotation_models,
    get_sequences_index,
    load_metadata,
    merge_assemblies,
    retrieve_assemblies,
    write_annotation_models,
)

from .commons import _get_content, patch_retriever, references


def _expected_model(ref_id):
    p = Path(Path(__file__).parent) / "data" / str(ref_id + ".annotations")
    return json.load(p.open())


def test_ncbi_assemblies_general():
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    )
    models = get_annotation_models(metadata)
    for ref_id in ["NT_113901.1", "NT_167208.1", "NT_167222.1"]:
        assert models["GRCh37"][ref_id] == _expected_model(ref_id)
    assert models["GRCh38"]["NT_167214.1"] == _expected_model("NT_167214.1")
    # tRNA genes in 26.70-26.82 Mb only: two TRNAM-CAU genes (one id, two
    # loci) renamed after 20190607, both kept as history.
    assert models["GRCh38"]["NC_000006.12"] == _expected_model("NC_000006.12")
    # RNU2-2 only: its snRNA NR_199791.1 appears in 20250801, as an ncRNA.
    assert models["GRCh38"]["NC_000011.10"] == _expected_model("NC_000011.10")
    # RMRP only: RNase_MRP_RNA NR_003051.3, replaced by NR_003051.4 in 20250801.
    assert models["GRCh38"]["NC_000009.12"] == _expected_model("NC_000009.12")
    # One gene per ncRNA type not found elsewhere (snoRNA, scaRNA, Y_RNA, ...);
    # NC_000007.14 also has the CFAP144P1 transcribed pseudogene (NR_028347.1).
    for ref_id in ["NC_000003.12", "NC_000014.9", "NC_000005.10", "NC_000007.14"]:
        assert models["GRCh38"][ref_id] == _expected_model(ref_id)
    # MIR21 only: its primary_transcript NR_029493.1, without the mature miRNAs.
    assert models["GRCh38"]["NC_000017.11"] == _expected_model("NC_000017.11")


def test_ncbi_assemblies_restrict_ref_id_grch38():
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")), "GRCh38"
    )
    ref_id = "NT_167214.1"
    models = get_annotation_models(metadata, ref_id_start=ref_id)
    assert models["GRCh38"][ref_id] == _expected_model(ref_id)


def test_ncbi_assemblies_restrict_ref_id():
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    )
    ref_id = "NT_113901.1"
    models = get_annotation_models(metadata, ref_id_start=ref_id)
    assert models["GRCh37"][ref_id] == _expected_model(ref_id)


def test_ncbi_assemblies_restrict_ref_id_and_assembly_id():
    assembly_id = "GRCh37"
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")), assembly_id
    )
    ref_id = "NT_113901.1"
    models = get_annotation_models(metadata, ref_id_start=ref_id)
    assert models[assembly_id][ref_id] == _expected_model(ref_id)


def test_merge_keeps_the_most_recent_copy_first():
    # NM_1.1 (oldest) and NM_1.2 share the protein NP_1.1; the newest release has
    # neither, so the first NP_1.1 found must be the one of NM_1.2.
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, transcript_id):
        transcript = {"id": transcript_id, "type": "mRNA", "location": location(0, 10),
                      "features": [{"id": "NP_1.1", "type": "CDS", "location": location(2, 8)}]}
        gene = {"id": "G", "type": "gene", "location": location(0, 10), "features": [transcript]}
        annotations = {"freeze_date_id": freeze_date_id, "full_assembly_name": "A",
                       "full_assembly_accession": "A.1"}
        return {"id": "REF", "type": "record", "location": location(0, 10),
                "qualifiers": {"annotations": annotations}, "features": [gene]}

    model = release("1", "NM_1.1")
    for freeze_date_id, transcript_id in (("2", "NM_1.2"), ("3", "NM_2.1")):
        newer = release(freeze_date_id, transcript_id)
        _merge(newer, model)
        model = newer
    assert [t["id"] for t in model["features"][0]["features"]] == ["NM_2.1", "NM_1.2", "NM_1.1"]


def test_sequences_index():
    # GRCh38: an alt locus and a fix patch in PRAME_REGION_1, the MUCIN_REGION_1 patch updated in
    # p14 (NW_015148966.1 -> .2), and KI270721.1 without a RefSeq accession in p14 (NT_187376.1 before).
    metadata = load_metadata(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")), gff3=False
    )
    indices = get_sequences_index(metadata)
    assert sorted(indices) == ["GRCh37", "GRCh38"]
    for assembly_id, index in indices.items():
        p = Path(__file__).parent / "data" / f"{assembly_id}.sequences.json"
        assert index == json.load(p.open())


def test_merge_history():
    # NM_1.1 changes its exons in release 2 (A -> B) and back in release 3 (B -> A); NM_2.1 is
    # only in release 1. Releases: assembly "A", freeze dates "1" to "3".
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, exons, transcript_ids=("NM_1.1",), mismatch=None):
        transcripts = []
        for transcript_id in transcript_ids:
            transcript = {"id": transcript_id, "type": "mRNA", "location": location(0, 100),
                          "features": [{"type": "exon", "location": location(*e)} for e in exons]}
            if mismatch:
                transcript["qualifiers"] = {"sequence_mismatch": True, "sequence_mismatch_details": mismatch}
            transcripts.append(transcript)
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": transcripts}
        annotations = {"freeze_date_id": freeze_date_id, "full_assembly_name": "A",
                       "full_assembly_accession": "A.1"}
        model = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": annotations}, "features": [gene]}
        _start_history(model, "A", freeze_date_id)
        return model

    shape_a = [(0, 10), (20, 30)]
    shape_b = [(0, 10), (40, 50)]
    model = release("1", shape_a, ("NM_1.1", "NM_2.1"))
    newer = release("2", shape_b, mismatch="The RefSeq transcript has 1 substitution")
    _merge(newer, model)
    model = newer
    histories = {t["id"]: t["qualifiers"]["history"] for t in model["features"][0]["features"]}
    assert histories["NM_1.1"] == {
        "releases": {"A": ["1", "2"]},
        "older_shapes": [{"releases": {"A": ["1"]}, "exons": [[0, 10], [20, 30]], "cds": []}],
    }
    assert histories["NM_2.1"] == {"releases": {"A": ["1"]}}  # only in release 1

    newer = release("3", shape_a)
    _merge(newer, model)
    history = newer["features"][0]["features"][0]["qualifiers"]["history"]
    # Back to shape A: release 2 (shape B, with its mismatch) is the older shape now.
    assert history == {
        "releases": {"A": ["1", "2", "3"]},
        "older_shapes": [
            {"releases": {"A": ["2"]}, "exons": [[0, 10], [40, 50]], "cds": [],
             "sequence_mismatch": True,
             "sequence_mismatch_details": "The RefSeq transcript has 1 substitution"}
        ],
    }


def test_merge_history_mismatch_only():
    # The same exons in both releases, but only release 1 reports a sequence mismatch.
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, mismatch=None):
        transcript = {"id": "NM_1.1", "type": "mRNA", "location": location(0, 100),
                      "features": [{"type": "exon", "location": location(0, 10)}]}
        if mismatch:
            transcript["qualifiers"] = {"sequence_mismatch": True, "sequence_mismatch_details": mismatch}
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": [transcript]}
        model = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": {"freeze_date_id": freeze_date_id}}, "features": [gene]}
        _start_history(model, "A", freeze_date_id)
        return model

    model = release("1", mismatch="The RefSeq transcript has 1 substitution")
    newer = release("2")
    _merge(newer, model)
    assert newer["features"][0]["features"][0]["qualifiers"]["history"] == {
        "releases": {"A": ["1", "2"]},
        "older_shapes": [
            {"releases": {"A": ["1"]}, "exons": [[0, 10]], "cds": [],
             "sequence_mismatch": True,
             "sequence_mismatch_details": "The RefSeq transcript has 1 substitution"}
        ],
    }


def test_merge_history_mismatch_without_details():
    # The same exons in both releases; only release 1 has a sequence mismatch, without details
    # (an exception without a Note, e.g., for a few differing bases after the poly-A tail).
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    def release(freeze_date_id, mismatch):
        transcript = {"id": "NM_1.1", "type": "mRNA", "location": location(0, 100),
                      "features": [{"type": "exon", "location": location(0, 10)}]}
        if mismatch:
            transcript["qualifiers"] = {"sequence_mismatch": True}
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": [transcript]}
        model = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": {"freeze_date_id": freeze_date_id}}, "features": [gene]}
        _start_history(model, "A", freeze_date_id)
        return model

    model = release("1", mismatch=True)
    newer = release("2", mismatch=False)
    _merge(newer, model)
    assert newer["features"][0]["features"][0]["qualifiers"]["history"] == {
        "releases": {"A": ["1", "2"]},
        "older_shapes": [
            {"releases": {"A": ["1"]}, "exons": [[0, 10]], "cds": [], "sequence_mismatch": True}
        ],
    }


def test_retrieve_assemblies_merges_a_shared_reference(tmp_path):
    # NT_113901.1 is in GRCh37 and GRCh38: one file, with the releases and history of both.
    retrieve_assemblies(
        str(Path(__file__).parent.joinpath("data/annotation_releases/")),
        str(tmp_path / "models"),
        str(tmp_path / "index"),
        downloaded=True,
    )
    model = json.load((tmp_path / "models" / "NT_113901.1.annotations").open())
    assert [(r["full_assembly_name"], r["freeze_date_id"]) for r in model["qualifiers"]["annotations"]] == [
        ("GRCh37.p13", "20190906"), ("GRCh37.p13", "20220307"), ("GRCh37.p13", "20240902"),
        ("GRCh38.p13", "20190607"), ("GRCh38.p13", "20211119"), ("GRCh38.p14", "20250801"),
    ]
    transcripts = {t["id"]: t["qualifiers"] for g in model["features"] for t in g.get("features", [])
                   if "history" in t.get("qualifiers", {})}
    # In both assemblies, only in GRCh37 (its newest release kept as the last one seen), only in GRCh38.
    assert transcripts["NR_144628.2"]["history"] == {
        "releases": {"GRCh37": ["20220307"], "GRCh38": ["20211119", "20250801"]}
    }
    assert transcripts["NR_188603.1"]["history"] == {"releases": {"GRCh37": ["20240902"]}}
    assert transcripts["NR_188603.1"]["annotation_added_from"]["freeze_date_id"] == "20240902"
    assert transcripts["NR_187193.1"]["history"] == {"releases": {"GRCh38": ["20250801"]}}


def _assembly_model(assembly_id, releases):
    """A model of REF built from releases [(freeze date id, exons of NM_1.1)] of an assembly."""
    def location(start, end):
        return {"type": "range", "start": {"type": "point", "position": start},
                "end": {"type": "point", "position": end}}

    model = None
    for freeze_date_id, exons in releases:
        transcript = {"id": "NM_1.1", "type": "mRNA", "location": location(0, 100),
                      "features": [{"type": "exon", "location": location(*e)} for e in exons]}
        gene = {"id": "G", "type": "gene", "location": location(0, 100), "features": [transcript]}
        annotations = {"freeze_date_id": freeze_date_id, "full_assembly_name": assembly_id,
                       "full_assembly_accession": assembly_id}
        newer = {"id": "REF", "type": "record", "location": location(0, 100),
                 "qualifiers": {"annotations": annotations}, "features": [gene]}
        _start_history(newer, assembly_id, freeze_date_id)
        if model:
            _merge(newer, model)
        model = newer
    model["qualifiers"]["annotations"] = [
        {"freeze_date_id": d, "full_assembly_name": assembly_id, "full_assembly_accession": assembly_id}
        for d, _ in releases
    ]
    return model


def test_merge_assemblies_keeps_the_older_shapes_of_both():
    # NM_1.1 in B: [0, 10] in release 2, [0, 20] in release 4; in A: [0, 20] in release 1.
    merged = merge_assemblies({
        "A": {"REF": _assembly_model("A", [("1", [(0, 20)])])},
        "B": {"REF": _assembly_model("B", [("2", [(0, 10)]), ("4", [(0, 20)])])},
    })
    transcript = merged["REF"]["features"][0]["features"][0]
    assert transcript["qualifiers"]["history"] == {
        "releases": {"A": ["1"], "B": ["2", "4"]},
        "older_shapes": [{"releases": {"B": ["2"]}, "exons": [[0, 10]], "cds": []}],
    }


def test_merge_assemblies_same_newest_release():
    # A and B both have release 3, with different exons: the result does not depend on the order.
    def merged(order):
        models = {
            "A": {"REF": _assembly_model("A", [("3", [(0, 10)])])},
            "B": {"REF": _assembly_model("B", [("3", [(0, 20)])])},
        }
        return merge_assemblies({a: models[a] for a in order})["REF"]

    assert merged(["A", "B"]) == merged(["B", "A"])


# pytest runs threads of its own; the retriever CLI process forking the workers has only one.
@pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")
@pytest.mark.parametrize("workers", [1, 2])
def test_write_annotation_models(tmp_path, workers):
    # Releases split once and the references built one at a time: the same models as
    # get_annotation_models and merge_assemblies give.
    releases = str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    expected = merge_assemblies(get_annotation_models(load_metadata(releases)))
    written = write_annotation_models(load_metadata(releases), str(tmp_path), workers=workers)
    assert sorted(written) == sorted(expected)
    for ref_id, model in expected.items():
        assert json.load((tmp_path / f"{ref_id}.annotations").open()) == model


def test_write_annotation_models_skip_existing(tmp_path):
    releases = str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    (tmp_path / "NT_113901.1.annotations").write_text("{}")
    selected = write_annotation_models(load_metadata(releases), str(tmp_path), skip_existing=True)
    assert "NT_113901.1" in selected and len(selected) == 12
    assert (tmp_path / "NT_113901.1.annotations").read_text() == "{}"
    assert len(list(tmp_path.glob("*.annotations"))) == 12 and not list(tmp_path.glob("*.tmp"))


def test_retrieve_assemblies_skip_existing_sequences(tmp_path, monkeypatch):
    # Interrupted during the sequences: the run continued writes only the missing ones.
    monkeypatch.setattr(ncbi_assemblies, "fetch", lambda r_id, _: (r_id, "fasta"))
    monkeypatch.setattr(ncbi_assemblies, "parse", lambda r_id, _: {"seq": f"sequence of {r_id}"})
    releases = str(Path(__file__).parent.joinpath("data/annotation_releases/"))
    models = tmp_path / "models"
    write_annotation_models(load_metadata(releases), str(models))
    (models / "NT_113901.1.sequence").write_text("ACGT")
    retrieve_assemblies(
        releases, str(models), str(tmp_path / "index"), downloaded=True, include_sequence=True,
        skip_existing=True,
    )
    assert (models / "NT_113901.1.sequence").read_text() == "ACGT"
    assert len(list(models.glob("*.sequence"))) == 12
    assert (models / "NC_000003.12.sequence").read_text() == "sequence of NC_000003.12"


def test_write_annotation_models_clears_work_after_failure(tmp_path, monkeypatch):
    # A failed write still frees the split releases.
    def fail_write(ref_id):
        assert ref_id in ncbi_assemblies._WORK["blocks"]
        raise OSError("write failed")

    monkeypatch.setattr(ncbi_assemblies, "_write_reference", fail_write)
    releases = Path(__file__).parent / "data" / "annotation_releases"
    with pytest.raises(OSError, match="write failed"):
        write_annotation_models(load_metadata(releases), tmp_path)
    assert not ncbi_assemblies._WORK
