import json
import os
import re
import uuid
from copy import deepcopy
from functools import lru_cache
from pathlib import Path

import requests

from . import parser
from .configuration import (
    DEFAULT_TIMEOUT,
    cache_add,
    cache_dir,
    cache_link,
    cache_url,
    lru_cache_maxsize,
)
from .ids import parse_reference_id
from .parsers import json_ensembl
from .parsers.gff3 import GFF3ParseError
from .reference import (
    get_assembly_id,
    get_gene_references_index,
    get_reference_in_assembly,
    get_transcript_references_index,
    get_transcript_versions_from_index,
)
from .sources import ensembl, lrg, ncbi


class NoReferenceRetrieved(Exception):
    pass


class ReferenceParseError(NoReferenceRetrieved):
    """The reference was retrieved, but its content could not be parsed."""


class InvalidReferenceId(NoReferenceRetrieved):
    """
    The reference id is invalid: it has a character other than a letter, digit, "_",
    "." or "-", or no letter. NCBI reads "," or " " as a list of ids and a number as a GI
    number, returning other records (e.g., "NM_006231,3").
    """

    def __init__(self, reference_id):
        self.reference_id = reference_id
        unexpected = re.search(r"[^A-Za-z0-9_.-]", reference_id)
        # 0-based, as in Python; None when the id only lacks letters.
        self.position = unexpected.start() if unexpected else None
        self.character = unexpected.group() if unexpected else None
        if unexpected:
            message = (
                f"Unexpected character {self.character!r} at position "
                f"{self.position + 1} in reference id {reference_id!r}"
            )
        else:
            message = f"Reference id {reference_id!r} contains no letters"
        super().__init__(message)


class NoReferenceError(Exception):
    def __init__(self, status, uncertain_sources):
        self.uncertain_sources = uncertain_sources
        message = ""
        if uncertain_sources:
            message = f"\n\nUncertain sources: {', '.join(uncertain_sources)}\n"

        for source in status:
            source_errors = []
            message += f"\n{source}:"
            for error in status[source]["errors"]:
                if isinstance(error, ValueError):
                    detail = {"type": "ValueError", "details": str(error)}
                elif isinstance(error, NameError):
                    detail = {"type": "NameError", "details": str(error)}
                elif isinstance(error, ConnectionError):
                    detail = {"type": "ConnectionError", "details": str(error)}
                else:
                    detail = {"type": "Unknown", "details": str(error)}
                source_errors.append(detail)
                message += f"\n {detail['type']}: {detail['details']}"

        self.message = message

    def __str__(self):
        return self.message


def _raise_error(status):
    uncertain_sources = []
    for source in status:
        if not (
            len(status[source]["errors"]) == 1
            and isinstance(status[source]["errors"][0], NameError)
        ):
            uncertain_sources.append(source)
    if uncertain_sources == []:
        raise NoReferenceRetrieved
    raise NoReferenceError(status, uncertain_sources)


def _fetch_unknown_source(
    reference_id,
    reference_type,
    reference_source,
    size_off=True,
    timeout=DEFAULT_TIMEOUT,
):

    status = {"lrg": {"errors": []}, "ncbi": {"errors": []}, "ensembl": {"errors": []}}

    # LRG
    if reference_type in [None, "lrg"]:
        try:
            reference_content = lrg.fetch_lrg(reference_id, timeout=timeout)
        except (NameError, ConnectionError) as e:
            status["lrg"]["errors"].append(e)
        else:
            return reference_content, "lrg", "lrg"
    else:
        status["lrg"]["errors"].append(
            ValueError(f"Lrg fetch does not support '{reference_type}' reference type.")
        )

    # NCBI
    try:
        reference_content, reference_type = ncbi.fetch(
            reference_id, reference_type, size_off, timeout
        )
    except (NameError, ConnectionError, ValueError) as e:
        status["ncbi"]["errors"].append(e)
    else:
        return reference_content, reference_type, "ncbi"

    # Ensembl
    try:
        reference_content, reference_type = ensembl.fetch(
            reference_id, reference_type, reference_source, timeout
        )
    except (NameError, ConnectionError, ValueError) as e:
        status["ensembl"]["errors"].append(e)
    else:
        return reference_content, reference_type, "ensembl"

    _raise_error(status)


@lru_cache(maxsize=lru_cache_maxsize())
def retrieve_raw(
    reference_id,
    reference_source=None,
    reference_type=None,
    size_off=True,
    timeout=DEFAULT_TIMEOUT,
):
    """
    Retrieve a reference based on the provided id.

    :arg str reference_id: The id of the reference to retrieve.
    :arg str reference_source: A dedicated retrieval source.
    :arg str reference_type: A dedicated retrieval type.
    :arg bool size_off: Download large files.
    :arg float timeout: Timeout.
    :returns: Reference content.
    :rtype: str
    """
    reference_id = _checked_id(reference_id)

    reference_content = None

    if reference_source is None:
        reference_content, reference_type, reference_source = _fetch_unknown_source(
            reference_id, reference_type, reference_source, size_off, timeout
        )
    elif reference_source == "ncbi":
        reference_content, reference_type = ncbi.fetch(
            reference_id, reference_type, size_off, timeout
        )
    elif reference_source in ["ensembl", "ensembl_tark", "ensembl_rest"]:
        reference_content, reference_type = ensembl.fetch(
            reference_id, reference_type, reference_source, timeout
        )
    elif reference_source == "lrg":
        reference_content = lrg.fetch_lrg(reference_id, timeout=timeout)
        if reference_content:
            reference_type = "lrg"
    return reference_content, reference_type, reference_source


def _checked_id(reference_id):
    """
    The reference id to retrieve, checked first (see InvalidReferenceId). A known id
    given in another case in uppercase (e.g., nm_000088.4 as NM_000088.4), as the sources
    are chosen on uppercase prefixes. Ensembl ids as given, for now: Mutalyzer applies
    _fix_ensembl only to ids asked as ENS..., so the source refuses the others.
    """
    # Two checks: a single pattern for both backtracks quadratically.
    if not (
        re.fullmatch(r"[A-Za-z0-9_.-]+", reference_id)
        and re.search(r"[A-Za-z]", reference_id)
    ):
        raise InvalidReferenceId(reference_id)
    parsed = parse_reference_id(reference_id)
    return reference_id if parsed["type"] == "ensembl" else parsed["id"]


def _parse_gff3(reference_id, reference_content, reference_source):
    try:
        model = parser.parse(reference_content, "gff3", reference_source)
    except GFF3ParseError as e:
        raise ReferenceParseError(f"{reference_id}: {e}") from e
    is_ensembl = parse_reference_id(reference_id)["type"] == "ensembl"
    if is_ensembl and not _retrieved_id(reference_id, model):
        # E.g., ENST00000390394, a V_gene_segment, which the parser does not keep.
        raise ReferenceParseError(f"{reference_id}: not among the features kept")
    return model


def _sequence_not_retrieved(reference_source, error):
    """The reference was found, but downloading its sequence failed."""
    return NoReferenceError({reference_source: {"errors": [error]}}, [reference_source])


def _retrieve_fasta(reference_id, reference_source, size_off, timeout):
    try:
        return retrieve_raw(
            reference_id, reference_source, "fasta", size_off, timeout=timeout
        )[0]
    except ConnectionError as e:
        raise _sequence_not_retrieved(reference_source, e) from e


def retrieve_model(
    reference_id,
    reference_source=None,
    reference_type=None,
    size_off=True,
    model_type="all",
    timeout=DEFAULT_TIMEOUT,
):
    """
    Obtain the model of the provided reference id.

    :arg str reference_id: The id of the reference to retrieve.
    :arg str reference_source: A dedicated retrieval source.
    :arg str reference_type: A dedicated retrieval type.
    :arg bool size_off: Download large files.
    :arg float timeout: Timeout.
    :returns: Reference model.
    :rtype: dict
    """
    reference_content, reference_type, reference_source = retrieve_raw(
        reference_id, reference_source, reference_type, size_off, timeout=timeout
    )

    if reference_type == "lrg":
        model = parser.parse(reference_content, reference_type, reference_source)
        if model_type == "all":
            return model
        if model_type == "sequence":
            return model["sequence"]
        if model_type == "annotations":
            return model["annotations"]
    elif reference_type == "gff3":
        if model_type == "all":
            annotations = _parse_gff3(reference_id, reference_content, reference_source)
            fasta = _retrieve_fasta(reference_id, reference_source, size_off, timeout)
            return {
                "annotations": annotations,
                "sequence": parser.parse(fasta, "fasta"),
            }
        if model_type == "sequence":
            fasta = _retrieve_fasta(reference_id, reference_source, size_off, timeout)
            return {"sequence": parser.parse(fasta, "fasta")}
        if model_type == "annotations":
            return _parse_gff3(reference_id, reference_content, reference_source)
    elif reference_type == "fasta":
        return {
            "sequence": parser.parse(reference_content, "fasta"),
        }

    elif reference_type == "json":
        if "ensembl" in reference_source:
            annotations = parser.parse(reference_content, "json")
            if model_type == "annotations":
                return annotations
            try:
                sequence = json_ensembl.sequence(reference_content, timeout=timeout)
            except ConnectionError as e:
                raise _sequence_not_retrieved(reference_source, e) from e
            if model_type == "sequence":
                return sequence["seq"]
            return {"annotations": annotations, "sequence": sequence}


def retrieve_model_from_file(paths=None, is_lrg=False):
    """

    :arg list paths: Path towards the gff3, fasta, or lrg files.
    :arg bool is_lrg: If there is only one file path of an lrg.
    :returns: Reference model.
    :rtype: dict
    """
    if paths is None:
        paths = []
    if is_lrg:
        with open(paths[0], encoding="utf-8") as f:
            content = f.read()
            model = parser.parse(content, "lrg")
            return model

    gff3 = paths[0]
    fasta = paths[1]

    model = {}
    with open(gff3, encoding="utf-8") as f:
        annotations = f.read()
        model["annotations"] = parser.parse(annotations, "gff3")

    with open(fasta, encoding="utf-8") as f:
        sequence = f.read()
        model["sequence"] = parser.parse(sequence, "fasta")

    return model


def _file_cache_path(r_id, extension):
    cache_path = cache_dir()
    if cache_path and (Path(cache_path) / (r_id + extension)).is_file():
        # The link target: a repointed link is read again, an alias shares its entry.
        return (Path(cache_path) / (r_id + extension)).resolve()


# Only reads are cached, not misses: get_reference_model can add the files later.
def get_annotations_from_file_cache(r_id):
    path = _file_cache_path(r_id, ".annotations")
    if path:
        return _read_annotations(path, _file_stamp(path))


def get_sequence_from_file_cache(r_id):
    path = _file_cache_path(r_id, ".sequence")
    if path:
        return _read_sequence(path, _file_stamp(path))


def _file_stamp(path):
    """Changes when the file is replaced (also by another process)."""
    stat = path.stat()
    return stat.st_ino, stat.st_mtime_ns


# `stamp` is not read: it is in the lru_cache key, so a replaced file is read again.
@lru_cache(maxsize=lru_cache_maxsize())
def _read_annotations(path, stamp):
    with open(path, encoding="utf-8") as json_file:
        return json.load(json_file)


@lru_cache(maxsize=lru_cache_maxsize())
def _read_sequence(path, stamp):
    with open(path, encoding="utf-8") as seq_file:
        return {"seq": seq_file.read()}


def get_from_api_cache(r_id, s_id, timeout=DEFAULT_TIMEOUT):
    api_url = cache_url()
    if api_url:
        url = api_url + "/reference/" + r_id
        try:
            response = requests.get(url, params={"selector_id": s_id}, timeout=timeout)
            response.raise_for_status()
            annotations = json.loads(response.text)
            # The version the API chose, not the one a local alias points to.
            sequence = get_sequence_from_file_cache(annotations.get("id", r_id))
        except Exception:
            return

        if annotations and sequence:
            return {"annotations": annotations, "sequence": sequence}


def get_from_file_cache(r_id):
    path = _file_cache_path(r_id, ".annotations")
    if not path:
        return
    annotations = _read_annotations(path, _file_stamp(path))
    # Follow the alias once: the sequence of the same version, also while repointed.
    sequence = get_sequence_from_file_cache(path.name.removesuffix(".annotations"))
    if annotations and sequence:
        return {"annotations": annotations, "sequence": sequence}


def get_overlap_models(r_id, l_min, l_max, timeout=DEFAULT_TIMEOUT):
    r_id = _checked_id(r_id)
    api_url = cache_url()
    if api_url:
        url = f"{api_url}/overlap/{r_id}"
        try:
            # print("- get overlap models from api cache")
            response = requests.get(
                url, params={"min": l_min, "max": l_max}, timeout=timeout
            )
            response.raise_for_status()
            annotations = json.loads(response.text)
        except Exception:
            return
        return annotations
    model = get_from_file_cache(r_id)
    if model:
        return model


def get_reference_model(r_id, s_id=None, timeout=DEFAULT_TIMEOUT):
    r_id = _checked_id(r_id)

    model = get_from_api_cache(r_id, s_id, timeout)
    if model:
        model["annotations"]["source"] = "api_cache"
        return model
    model = get_from_file_cache(r_id)
    if model:
        return model
    model = retrieve_model(r_id, timeout=timeout)

    cache_path = cache_dir()
    name = _retrieved_id(r_id, model.get("annotations") or {})
    if (
        cache_add()
        and cache_path
        and name
        and model.get("sequence")
        and model["sequence"].get("seq")
    ):
        # Only an unversioned id asked is an alias, of the version retrieved.
        unversioned = parse_reference_id(r_id)["version"] is None
        link = cache_link() and unversioned and name != r_id
        # Keep existing files, e.g., the annotations of an assembly build.
        kept = False
        for extension, content in (
            (".annotations", json.dumps(model["annotations"])),
            (".sequence", model["sequence"]["seq"]),
        ):
            path = Path(cache_path) / (name + extension)
            if path.is_file():
                kept = True
            else:
                _write_cache_file(path, content)
            if link:
                _link(Path(cache_path), name + extension, r_id + extension)
        if kept:
            # What the next requests will get.
            return get_from_file_cache(name)
    return model


def _retrieved_id(r_id, annotations):
    """
    The id of the reference retrieved for r_id, to cache it under: the record id (NCBI,
    LRG), or the gene/transcript id with its version (Ensembl, its record is a region).
    None if it is not the accession asked for.
    """
    accession = parse_reference_id(r_id)["accession"].upper()
    record_id = annotations.get("id", "")
    if parse_reference_id(record_id)["accession"].upper() == accession:
        return record_id
    for gene in annotations.get("features", []):
        for feature in [gene] + gene.get("features", []):
            version = feature.get("qualifiers", {}).get("version")
            if feature.get("id", "").upper() == accession and version:
                return f"{feature['id']}.{version}"


def _write_cache_file(path, content):
    """
    Write through a temporary file: no partial file is read, and an alias at the path is
    replaced, not the file it points to.
    """
    temporary = path.with_name(f"{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        with open(temporary, "w", encoding="utf-8") as f:
            f.write(content)
        os.replace(temporary, path)
    except OSError:
        temporary.unlink(missing_ok=True)
        raise


def _link(cache_path, target, name):
    """Point `name` to `target`, replacing an older link atomically."""
    temporary = cache_path / f"{name}.{uuid.uuid4().hex}.tmp"
    os.symlink(target, temporary)
    try:
        os.replace(temporary, cache_path / name)
    except OSError:
        temporary.unlink()
        raise


def get_reference_model_segmented(
    reference_id,
    feature_id=None,
    siblings=False,
    ancestors=True,
    descendants=True,
    timeout=DEFAULT_TIMEOUT,
):
    reference_id = _checked_id(reference_id)

    def _get_from_api_cache():
        api_url = cache_url()
        # Only with a feature: without one, the cache API returns no sequence.
        if api_url and feature_id:
            url = f"{api_url}/reference_model_segmented/{reference_id}"
            params = {
                "feature_id": feature_id,
                "siblings": siblings,
                "ancestors": ancestors,
                "descendants": descendants,
            }
            try:
                response = requests.get(url, params=params, timeout=timeout)
                response.raise_for_status()
                return json.loads(response.text)
            except Exception:
                return

    model = _get_from_api_cache()
    if model:
        return model
    model = get_from_file_cache(reference_id)
    if model is None:
        model = retrieve_model(reference_id, timeout=timeout)

    if feature_id is not None:
        return extract_feature_model(
            model["annotations"],
            feature_id,
            siblings,
            ancestors,
            descendants,
        )[0]
    return model


def get_chromosome_from_selector(assembly_id, selector_id, timeout=DEFAULT_TIMEOUT):
    api_url = cache_url()
    if api_url:
        url = f"{api_url}/chromosome_from_selector/{selector_id}"
        try:
            response = requests.get(
                url, params={"assembly_id": assembly_id}, timeout=timeout
            )
            response.raise_for_status()
            return json.loads(response.text)["id"]
        except Exception:
            return None
    references = (
        get_transcript_references_index().get(selector_id)
        or get_gene_references_index().get(selector_id)
    )
    if references and get_assembly_id(assembly_id):
        return get_reference_in_assembly(references, assembly_id)
    return None


def _get_references_from_api_cache(url, timeout):
    """A references list from the cache API, empty if it cannot be retrieved."""
    try:
        response = requests.get(url, timeout=timeout)
        response.raise_for_status()
        return json.loads(response.text)
    except Exception:
        return []


def get_transcript_references(transcript_id, timeout=DEFAULT_TIMEOUT):
    """
    The references a transcript is annotated on (see reference.get_transcript_references_index),
    from the cache API if set, else from the local index; empty if unknown.
    """
    api_url = cache_url()
    if api_url:
        return _get_references_from_api_cache(f"{api_url}/transcript_references/{transcript_id}", timeout)
    return get_transcript_references_index().get(transcript_id, [])


def get_gene_references(gene, timeout=DEFAULT_TIMEOUT):
    """
    The references a gene is annotated on (see reference.get_gene_references_index), from the
    cache API if set, else from the local index; empty if unknown.
    """
    api_url = cache_url()
    if api_url:
        return _get_references_from_api_cache(f"{api_url}/gene_references/{gene}", timeout)
    return get_gene_references_index().get(gene, [])


def get_transcript_versions(transcript_id, timeout=DEFAULT_TIMEOUT):
    """
    The versions of the accession of a transcript, oldest first, with their references (see
    reference.get_transcript_versions_from_index), from the cache API if set, else from the local index.
    """
    api_url = cache_url()
    if api_url:
        return _get_references_from_api_cache(f"{api_url}/transcript_versions/{transcript_id}", timeout)
    return get_transcript_versions_from_index(transcript_id)


def get_gene_suggestions(gene, timeout=DEFAULT_TIMEOUT):
    """The transcripts of a gene per reference, None if unknown (as used by Mutalyzer <= 3.1)."""
    suggestions = {}
    for reference in get_gene_references(gene, timeout):
        # Separate loci on one reference (e.g., CNTNAP3B on NC_000009.11): all their transcripts.
        suggestions.setdefault(reference["id"], []).extend(reference["transcripts"])
    return suggestions or None


def extract_feature_model(
    feature, feature_id, siblings=False, ancestors=True, descendants=True
):
    output_model = None
    just_found = False
    if feature.get("id") is not None and feature_id == feature["id"]:
        if not descendants:
            # Leave the children out before copying (a chromosome has many).
            output_model = {
                k: deepcopy(v) for k, v in feature.items() if k != "features" or not v
            }
            return output_model, True, True
        return deepcopy(feature), True, False
    if feature.get("features"):
        for f in feature["features"]:
            output_model, just_found, propagate = extract_feature_model(
                f, feature_id, siblings, ancestors, descendants
            )
            if output_model:
                break
        if output_model and just_found:
            if siblings:
                output_model = deepcopy(feature["features"])
            if not ancestors:
                return output_model, False, True
        elif propagate:
            return output_model, False, True
    if output_model is not None:
        if isinstance(output_model, dict):
            output_model = [output_model]
        return (
            {
                **{
                    k: deepcopy(feature[k])
                    for k in list(set(feature.keys()) - {"features"})
                },
                "features": output_model,
            },
            False,
            False,
        )
    return None, False, False
