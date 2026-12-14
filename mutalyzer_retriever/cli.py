"""
CLI entry point.
"""

import argparse
import json
import sys
from pathlib import Path

from . import description, info
from .configuration import DEFAULT_TIMEOUT, cache_url, settings
from .reference import (
    get_assemblies_overview,
    get_assembly_id,
    get_indexed_sequence,
    get_sequence_in_assembly,
)
from .related import get_cds_to_mrna, get_related
from .retriever import (
    get_chromosome_from_selector,
    get_gene_references,
    get_transcript_references,
    get_transcript_versions,
    retrieve_model,
    retrieve_model_from_file,
    retrieve_raw,
)
from .sources.ncbi_assemblies import (
    annotations_summary,
    load_metadata,
    retrieve_assemblies,
    write_references_indices,
    write_sequences_index,
)


def _args_parser():
    """
    Command line argument parser.
    """
    parser = argparse.ArgumentParser(
        description=description,
        epilog=info,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument("-v", action="version", version=info)

    parser.add_argument("--id", help="the reference id")

    parser.add_argument(
        "-s",
        "--source",
        help="retrieval source",
        choices=["ncbi", "ensembl", "ensembl_tark", "ensembl_rest", "lrg"],
    )

    parser.add_argument(
        "-t",
        "--type",
        help="reference type",
        choices=["gff3", "genbank", "json", "fasta"],
    )

    # One operation on the id at a time.
    operation = parser.add_mutually_exclusive_group()

    operation.add_argument(
        "-p", "--parse", help="parse reference content", action="store_true"
    )

    parser.add_argument(
        "-m",
        "--model_type",
        help="include the complete model or parts of it",
        choices=["all", "sequence", "annotations"],
        default="all",
    )

    operation.add_argument(
        "-r", "--related", help="retrieve related reference ids", action="store_true"
    )

    operation.add_argument(
        "--mrna_id", help="retrieve the mrna_id from the cds_id", action="store_true"
    )

    operation.add_argument(
        "--assembly_index",
        help="what the assembly index has for the id, or without an id an overview"
        " of the assemblies",
        action="store_true",
    )

    operation.add_argument(
        "--transcript_versions",
        help="the versions of the transcript accession in the assembly index",
        action="store_true",
    )

    operation.add_argument(
        "--assembly", help="the reference to use for the id in an assembly, e.g., GRCh38"
    )

    parser.add_argument(
        "--timeout", help="timeout", type=int, default=DEFAULT_TIMEOUT
    )

    parser.add_argument("--indent", help="indentation spaces", default=None, type=int)

    parser.add_argument(
        "--sizeoff", help="do not consider file size", action="store_true"
    )

    parser.add_argument("--output", help="directory output path")

    parser.add_argument("--split", action="store_true")

    parser.add_argument("--only_annotations", action="store_true")

    parser.add_argument(
        "-loc", "--locations",
        default="0",
        help=(
            "location ranges on reference assemblies (used when retrieving related). "
            "multiple ranges or points in the format of point;start_end (e.g. 1;100_200)."
        )
    )

    subparsers = parser.add_subparsers(dest="command")

    parser_from_file = subparsers.add_parser(
        "from_file", help="parse files to get the model"
    )

    parser_from_file.add_argument(
        "--paths",
        help="both gff3 and fasta paths or just an lrg",
        nargs="+",
    )
    parser_from_file.add_argument(
        "--is_lrg",
        help="there is one file which is lrg",
        action="store_true",
        default=False,
    )

    parser_ncbi_assemblies = subparsers.add_parser(
        "ncbi_assemblies", help="retrieve NCBI genomic annotations (including history)"
    )

    parser_ncbi_assemblies.add_argument(
        "--input", default="./ncbi_annotation_releases", help="input (downloaded) directory path"
    )
    parser_ncbi_assemblies.add_argument(
        "--output", default="./ncbi_annotation_models", help="output (models) directory path"
    )
    parser_ncbi_assemblies.add_argument(
        "--index_output", default="./ncbi_assembly_index", help="output (sequences index) directory path"
    )
    parser_ncbi_assemblies.add_argument(
        "--downloaded", help="already downloaded", action="store_true"
    )
    parser_ncbi_assemblies.add_argument(
        "--write_downloaded", help="write the downloaded files", action="store_true"
    )
    parser_ncbi_assemblies.add_argument(
        "--assembly_id_start", help="assembly id should start with"
    )
    parser_ncbi_assemblies.add_argument(
        "--ref_id_start", help="reference id should start with"
    )

    parser_ncbi_assemblies.add_argument(
        "--include_sequence", help="download also the sequence", action="store_true"
    )
    parser_ncbi_assemblies.add_argument(
        "--workers", type=int, default=1, help="number of processes building the models"
    )
    parser_ncbi_assemblies.add_argument(
        "--skip_existing",
        help="skip the references with a model (and sequence) already written",
        action="store_true",
    )
    parser_ncbi_assemblies.add_argument(
        "--update",
        help="bring the models already written in the output up to date with the releases",
        action="store_true",
    )
    parser_ncbi_assemblies.add_argument(
        "--update_ref_ids",
        nargs="+",
        help="with --add_releases, the references whose models (in the output) to update",
    )
    parser_ncbi_assemblies.add_argument(
        "--add_releases",
        nargs="+",
        help="only add these releases (e.g., GRCh38__20261107) to the --update_ref_ids models",
    )

    parser_ncbi_assemblies_index = subparsers.add_parser(
        "ncbi_assemblies_index",
        help="write the sequences index of the (downloaded) NCBI assembly releases",
    )
    parser_ncbi_assemblies_index.add_argument(
        "--input", default="./ncbi_annotation_releases", help="input (downloaded) directory path"
    )
    parser_ncbi_assemblies_index.add_argument(
        "--output", default="./ncbi_assembly_index", help="output (sequences index) directory path"
    )
    parser_ncbi_assemblies_index.add_argument(
        "--assembly_id_start", help="assembly id should start with"
    )

    parser_ncbi_references_index = subparsers.add_parser(
        "ncbi_references_index",
        help="write the transcript and gene references indices (transcript_references.json and"
        " gene_references.json) from the models",
    )
    parser_ncbi_references_index.add_argument(
        "--models", default="./ncbi_annotation_models", help="models directory path"
    )
    parser_ncbi_references_index.add_argument(
        "--output",
        default="./ncbi_assembly_index",
        help="output (sequences index) directory path, where the assemblies are taken from",
    )

    parser_assemblies_summary = subparsers.add_parser(
        "summary", help="gather references summary"
    )

    parser_assemblies_summary.add_argument("--directory", help="models directory path")
    parser_assemblies_summary.add_argument("--ref_id_start")

    return parser


# The operations on the id (see _args_parser).
OPERATIONS = (
    "parse",
    "related",
    "mrna_id",
    "assembly_index",
    "transcript_versions",
    "assembly",
)


def _parse_args(parser, args=None):
    parsed = parser.parse_args(args)
    # E.g., from an empty shell variable.
    if parsed.assembly == "":
        parser.error("--assembly needs an assembly, e.g., GRCh38")
    if parsed.command and any(getattr(parsed, o) for o in OPERATIONS):
        parser.error(f"{parsed.command} does not take an operation on the id")
    if (parsed.transcript_versions or parsed.assembly) and not parsed.id:
        parser.error("--transcript_versions and --assembly need --id")
    return parsed


def parse_args(args=None):
    return _parse_args(_args_parser(), args)


def _write_model(model, args):
    if args.split:
        if model.get("annotations"):
            with open(f"{args.output}/{args.id}.annotations", "w", encoding="utf-8") as f:
                f.write(json.dumps(model["annotations"], indent=args.indent))
        if model.get("sequence"):
            with open(f"{args.output}/{args.id}.sequence", "w", encoding="utf-8") as f:
                f.write(model["sequence"]["seq"])
    else:
        with open(f"{args.output}/{args.id}", "w", encoding="utf-8") as f:
            f.write(json.dumps(model, indent=args.indent))


def _output_model(model, args):
    if args.output:
        _write_model(model, args)
    else:
        print(json.dumps(model, indent=args.indent))


def _from_file(args):
    model = retrieve_model_from_file(paths=args.paths, is_lrg=args.is_lrg)
    _output_model(model, args)


def _retrieve_assemblies(args):
    retrieve_assemblies(
        directory_input=args.input,
        directory_output=args.output,
        directory_index=args.index_output,
        assembly_id_start=args.assembly_id_start,
        ref_id_start=args.ref_id_start,
        downloaded=args.downloaded,
        write_downloaded=args.write_downloaded,
        include_sequence=args.include_sequence,
        workers=args.workers,
        skip_existing=args.skip_existing,
        update=args.update,
        update_ref_ids=args.update_ref_ids,
        add_releases=[tuple(r.split("__")) for r in args.add_releases or []],
    )


def _retrieve_model(args):
    model = retrieve_model(
        reference_id=args.id,
        reference_source=args.source,
        reference_type=args.type,
        model_type=args.model_type,
        size_off=args.sizeoff,
        timeout=args.timeout,
    )
    _output_model(model, args)


def _related(args):
    output = get_related(
        accession=args.id,
        locations=args.locations if args.locations else None
    )
    print(json.dumps(output, indent=args.indent))


def _cds_to_mrna(args):
    output = get_cds_to_mrna(
        cds_id=args.id,
        timeout=args.timeout,
    )
    print(json.dumps(output, indent=args.indent))


REFERENCES = ("transcript_references.json", "gene_references.json")
INDEX_HELP = (
    "Write it with `mutalyzer_retriever ncbi_assemblies` (or `ncbi_assemblies_index` and"
    " `ncbi_references_index`) and add its directory to the configuration file; see"
    ' "Write and use the assembly indices" in the docs.'
)


def _local(*names):
    """The index files read locally: without the cache API, which reads them itself."""
    return [] if cache_url() else list(names)


def _note_missing_index(names):
    """
    To stderr, if the assembly index is not set or lacks one of the files `names` (when a
    lookup found nothing).
    """
    if not names:
        return
    directory = settings.get("MUTALYZER_ASSEMBLY_INDEX_DIR")
    if not directory:
        not_set = "MUTALYZER_ASSEMBLY_INDEX_DIR is not set, so the index is not used."
        print(f"{not_set} {INDEX_HELP}", file=sys.stderr)
        return
    missing = [name for name in names if not any(Path(directory).glob(name))]
    if missing:
        print(f"No {', '.join(missing)} in {directory}. " + INDEX_HELP, file=sys.stderr)


def _assembly_index(args):
    if args.id is None:
        output = get_assemblies_overview()
        needed = ["*.sequences.json"]
    else:
        # Every index that knows the id (e.g., a gene name that is also a transcript id).
        found = {
            "transcript_references": get_transcript_references(args.id, args.timeout),
            "gene_references": get_gene_references(args.id, args.timeout),
            "sequences": get_indexed_sequence(args.id),
        }
        output = {key: value for key, value in found.items() if value}
        needed = ["*.sequences.json", *_local(*REFERENCES)]
    if not output:
        _note_missing_index(needed)
    print(json.dumps(output, indent=args.indent))


def _transcript_versions(args):
    output = get_transcript_versions(args.id, args.timeout)
    if not output:
        _note_missing_index(_local("transcript_references.json"))
    print(json.dumps(output, indent=args.indent))


def _assembly(args):
    assembly_id = get_assembly_id(args.assembly)
    reference_id = None
    if assembly_id is None:
        print(f"Unknown assembly: {args.assembly}.", file=sys.stderr)
    else:
        # A sequence (accession or name), else a transcript or a gene.
        reference_id = get_sequence_in_assembly(assembly_id, args.id)
        if reference_id is None:
            reference_id = get_chromosome_from_selector(
                assembly_id, args.id, args.timeout
            )
        if reference_id is None:
            _note_missing_index(["*.sequences.json", *_local(*REFERENCES)])
    print(json.dumps({"id": reference_id}, indent=args.indent))


def _retrieve_raw(args):
    output = retrieve_raw(
        reference_id=args.id,
        reference_source=args.source,
        reference_type=args.type,
        size_off=args.sizeoff,
        timeout=args.timeout,
    )
    print(output[0])


def _assemblies_summary(args):
    annotations_summary(args.directory, args.ref_id_start)


def _ncbi_assemblies_index(args):
    write_sequences_index(load_metadata(args.input, args.assembly_id_start, gff3=False), args.output)


def _ncbi_references_index(args):
    write_references_indices(args.models, args.output)


def _endpoint(args):
    if args.command == "from_file":
        return _from_file
    if args.command == "ncbi_assemblies":
        return _retrieve_assemblies
    if args.command == "summary":
        return _assemblies_summary
    if args.command == "ncbi_assemblies_index":
        return _ncbi_assemblies_index
    if args.command == "ncbi_references_index":
        return _ncbi_references_index
    if args.parse:
        return _retrieve_model
    if args.related:
        return _related
    if args.mrna_id:
        return _cds_to_mrna
    if args.assembly_index:
        return _assembly_index
    if args.transcript_versions:
        return _transcript_versions
    if args.assembly:
        return _assembly
    return _retrieve_raw


def main():
    """
    Main entry point.
    """
    args_parser = _args_parser()

    if len(sys.argv) == 1:
        args_parser.print_help(sys.stderr)
        sys.exit(1)

    args = _parse_args(args_parser)
    _endpoint(args)(args)
