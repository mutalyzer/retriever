Usage
=====

This package provides a :doc:`command line interface <cli>`.

Configuration
-------------

If you plan to retrieve NCBI references, then create a configuration file where you
include the email address used to communicate with the NCBI:

.. code-block:: console

    $ echo EMAIL = your.email@address.com > config.txt

Optionally, include the NCBI API key:

.. code-block:: console

    $ echo NCBI_API_KEY = your_NCBI_key >> config.txt

Finally:

.. code-block:: console

    export MUTALYZER_SETTINGS="$(pwd)/config.txt"


Retrieve a reference
--------------------

To retrieve a reference mention its id with the ``--id`` option.

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1"
    ##sequence-region NG_012337.1 1 15948
    ...


Retrieve a reference model
--------------------------

To retrieve the reference model add ``--parse`` (``-p``). Optionally, choose the
preferred indentation with ``--indent``.

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1" -p --indent 2
    {
      "annotations": {
        "id": "NG_012337.1",
        "type": "record",
    ...


Output directory and split the model
------------------------------------

Specify an output directory with ``--output``.

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1" -p --indent 2 --output .
    $ less NG_012337.1
    {
      "annotations": {
        "id": "NG_012337.1",
        "type": "record",
    ...


Split the model between annotations and sequence with ``--split``.

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1" -p --indent 2 --output . --split
    $ less NG_012337.1.annotations
    {
      "id": "NG_012337.1",
      "type": "record",
    ...
    $ less NG_012337.1.sequence
    GGGCTTGGTTCTACCATATCTCTACTTTGTGTTTATGTTTGTGTATGCATGTACTCCAAAGTCTT
    ...


Choose the retrieval source
---------------------------

By default all the sources are accessed (in the following order: LRG, NCBI,
Esembl) and the reference is retrieved from the first one found. However,
a specific source can be specified with ``-source`` (``-s``).

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1" -s ncbi
    ...


Choose the retrieval file type
------------------------------

For NCBI and Ensembl the default retrieved reference is ``gff3``. However,
a ``fasta`` file can be also retrieved with ``--type`` (``-t``).

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1" -t fasta
    >NG_012337.1 Homo sapiens succinate dehydrogenase complex, ...
    GGGCTTGGTTCTACCATATCTCTACTTTGTGTTTATGTTTGTGTATGCATGTACTCCAA...
    ...

If ``--parse`` (``p``) is added to the previous command, the sequence model
is obtained (no annotations are included).

.. code-block:: console

    $ mutalyzer_retriever --id "NG_012337.1" -t fasta -p
    {"sequence": {"seq": "GGGCTTGGTTCTACCATATCTCTACTTT

For the moment, this is not the case when ``--parse`` (``p``) is used in
combination with ``-t gff3``.

Raw genbank files can be retrieved from NCBI with ``-t genbank``, but they
cannot be parsed to obtain a model.


Parse local files
-----------------

To obtain a model from local files (``gff3`` with ``fasta`` and ``lrg``) use
the ``from_file`` command.

.. code-block:: console

    $ mutalyzer_retriever from_file -h
    usage: mutalyzer_retriever from_file [-h]
                                         [--paths PATHS [PATHS ...]]
                                         [--is_lrg]

    optional arguments:
      -h, --help            show this help message and exit
      --paths PATHS [PATHS ...]
                            both gff3 and fasta paths or just an lrg
      --is_lrg              there is one file which is lrg

An example with ``gff3`` and ``fasta`` is as follows.

.. code-block:: console

    $ mutalyzer_retriever from_file --paths NG_012337.1.gff3 NG_012337.1.fasta
    {"annotations": {"id": "NG_012337.1", "type": "record", "location": ...
    ...

For an ``lrg`` file the ``--is_lrg`` flag needs to be added.

.. code-block:: console

    $ mutalyzer_retriever from_file --paths LRG_417 --is_lrg
    {"annotations": {"type": "record", "id": "LRG_417", "location": ...


Retrieve the NCBI reference models from FTP
-------------------------------------------

Starting from scratch, i.e., connect to the FTP location to retrieve the assembly
versions and to download the annotations files. Please note that the following
command will retrieve, besides the chromosomes (``NC_``), also the contigs
(``NT_``) and the scaffolds (``NW_``).

.. code-block:: console

    $ mutalyzer_retriever ncbi_assemblies
    Downloading assembly releases:
     - assembly: GRCh37
       - dir: ncbi_annotation_releases/GRCh37/20190906
       - dir: ncbi_annotation_releases/GRCh37/20220307
       - dir: ncbi_annotation_releases/GRCh37/20240902
     - assembly: GRCh38
       - dir: ncbi_annotation_releases/GRCh38/20180213
       ...
       - dir: ncbi_annotation_releases/GRCh38/20240823
     - assembly: T2T-CHM13v2
       - dir: ncbi_annotation_releases/T2T-CHM13v2/20230315
       - dir: ncbi_annotation_releases/T2T-CHM13v2/20231002
       - dir: ncbi_annotation_releases/T2T-CHM13v2/20240823
    Get annotation models:
    - get from: GRCh38, date: 20180213
      - NC_000001.11
      - NT_187361.1
      ...

To restrict only to specific reference ids and assuming that the input files are
already present in the ``./ncbi_annotation_releases`` (default) directory:

.. code-block:: console

    $ mutalyzer_retriever ncbi_assemblies --input ncbi_annotation_releases --ref_id_start NC_000023 --downloaded
    Using downloaded releases from:
     ./ncbi_annotation_releases
    Get annotation models:
    - get from: GRCh38, date: 20180213
      - NC_000023.11
    ...
    - get from: GRCh38, date: 20240823
      - NC_000023.11
    - get from: GRCh37, date: 20190906
      - NC_000023.10
    - get from: GRCh37, date: 20220307
      - NC_000023.10
    - get from: GRCh37, date: 20240902
      - NC_000023.10
    - get from: T2T-CHM13v2, date: 20230315
    - get from: T2T-CHM13v2, date: 20231002
    - get from: T2T-CHM13v2, date: 20240823
    - writing ./ncbi_annotation_models/NC_000023.11.annotations
    - writing ./ncbi_annotation_models/NC_000023.10.annotations


To restrict only to a specific reference id and an assembly id, with the input
files already present in the ``./ncbi_annotation_releases`` directory, and to
download also the sequences (``--include_sequence``) in the same directory:

.. code-block:: console

    $ mutalyzer_retriever ncbi_assemblies --ref_id_start NC_0 --assembly_id_start GRCh37 --downloaded --include_sequence
    Using downloaded releases from:
     ./ncbi_annotation_releases
    Get annotation models:
    - get from: GRCh37, date: 20190906
      - NC_000001.10
      ...
      - NC_000024.9
    - get from: GRCh37, date: 20220307
      - NC_000001.10
      ...
      - NC_000024.9
    - get from: GRCh37, date: 20240902
      - NC_000001.10
      ...
      - NC_000024.9
    - writing ./ncbi_annotation_models/NC_000001.10.annotations
      ...
    - writing ./ncbi_annotation_models/NC_000024.9.annotations
    Downloading the sequences:
    - get the sequence for NC_000001.10
    - writing ./ncbi_annotation_models/NC_000023.10.sequence
    ...
    - get the sequence for NC_000023.10
    - writing ./ncbi_annotation_models/NC_000023.10.sequence


Write and use the assembly indices
----------------------------------

Besides the models, ``ncbi_assemblies`` writes indices in the ``--index_output``
directory (``./ncbi_assembly_index`` by default):

- ``<assembly>.sequences.json``: the names of the sequences of each assembly (e.g.,
  ``chr17``), to resolve ids such as ``GRCh38(chr17)``, and the names of its annotation
  releases (e.g., ``RS_2026_11``) with their assembly patches (e.g., ``GRCh38.p14``);
- ``transcript_references.json``: for each transcript, the references it is annotated on;
- ``gene_references.json``: for each gene name, the references it is annotated on, with
  its transcripts there, to suggest transcripts for a gene name (e.g., ``SDHD:c.274G>T``)
  and to resolve ids such as ``GRCh38(SDHD)``.

The references indices include all the transcript versions, also those only in older
releases. For each reference they give its assemblies and, if so, that the transcript is
partial there, NCBI's note on its differences and its MANE tag (all its tags in the gene
references). E.g., ``NM_182705.3`` is partial on ``NC_000017.11`` and MANE Select on the
fix patch ``NW_017363817.1``.

The ``last_annotation_release`` of a transcript on a reference gives, per assembly, the
last release that annotates it there, as its freeze date:

- no key for the assembly: annotated in the newest release, or no history available;
- a date, e.g., ``"20250801"``: last annotated in that release;
- ``null``: never annotated in that assembly.

E.g., ``NM_000077.5`` on ``NC_000009.12`` has ``{"GRCh38": "20250801"}``, since it was
replaced by ``NM_000077.6``. The tag is only given if the transcript is still annotated
in the newest release of an assembly.

To use the indices, add their directory to the configuration file:

.. code-block:: console

    $ echo MUTALYZER_ASSEMBLY_INDEX_DIR = /path/to/ncbi_assembly_index >> config.txt

The files are read once, so restart the applications that use them after they change.
With ``MUTALYZER_API_URL`` set, the retriever requests the transcript and gene
references from the cache API, which reads ``transcript_references.json`` and
``gene_references.json`` itself. The ``*.sequences.json`` files are always read locally.

The indices can also be written without retrieving the models, e.g., after only some
models were updated. To write the ``*.sequences.json`` files from the downloaded
releases:

.. code-block:: console

    $ mutalyzer_retriever ncbi_assemblies_index --input ncbi_annotation_releases --output ncbi_assembly_index
    Loading annotation releases:
     - assembly: GRCh37
    ...
    Writing the sequences index:
     - writing: ncbi_assembly_index/GRCh37.sequences.json
     - writing: ncbi_assembly_index/GRCh38.sequences.json
     - writing: ncbi_assembly_index/T2T-CHM13v2.sequences.json

To write both references indices from all the models in ``--models``:

.. code-block:: console

    $ mutalyzer_retriever ncbi_references_index --models ncbi_annotation_models --output ncbi_assembly_index
    Writing the transcript and gene references indices:
     - writing: ncbi_assembly_index/transcript_references.json (433339 transcripts)
     - writing: ncbi_assembly_index/gene_references.json (49445 genes)

The assemblies are taken from the ``*.sequences.json`` files, which must already be in
``--output``.

The references indices take from the models if a transcript is partial, NCBI's note on
its differences and its history across the releases. Models written by version 0.7.4 or
earlier do not have these, and ``ncbi_references_index`` cannot add them: write the
models again with ``ncbi_assemblies``. Otherwise, e.g., ``NM_182705.3`` looks complete on
``NC_000017.11``, so ``--assembly GRCh38`` below gives the chromosome, not the patch.

To see what the indices have for an id, a transcript, a gene or a sequence, use
``--assembly_index``. Each index that knows the id gives its entries:

.. code-block:: console

    $ mutalyzer_retriever --id NM_182705.3 --assembly_index --indent 2
    {
      "transcript_references": [
        {
          "id": "NC_000017.11",
          "assemblies": [
            "GRCh38"
          ],
          "partial": true,
          "differences": "The RefSeq transcript aligns at 90% coverage compared to this genomic sequence"
        },
        ...
      ]
    }

Without ``--id``, ``--assembly_index`` gives an overview of the assemblies: their
sequences per role and, per release, NCBI's name of the annotation release and the
assembly patch:

.. code-block:: console

    $ mutalyzer_retriever --assembly_index --indent 2
    {
      "GRCh37": {
        "organism": "Homo sapiens (human)",
        "taxon": "9606",
        "sequences": {
          "assembled-molecule": 25,
          ...
        },
        "releases": {
          "20190906": {
            "annotation_release": "105.20190906",
            "assembly": "GRCh37.p13"
          },
          ...

The versions of a transcript, oldest first, with their references:

.. code-block:: console

    $ mutalyzer_retriever --id NM_003002.3 --transcript_versions
    [{"id": "NM_003002.3", "references": [{"id": "NC_000011.10", "assemblies": ["GRCh38"], ...

The reference to use for an id in an assembly: for a sequence its accession, given by its
accession or a name, and for a transcript or a gene the reference it is best annotated
on there (e.g., a patch, if the transcript is partial on the chromosome):

.. code-block:: console

    $ mutalyzer_retriever --id chr17_KV766196v1_fix --assembly GRCh38
    {"id": "NW_017363817.1"}
    $ mutalyzer_retriever --id NM_182705.3 --assembly GRCh38
    {"id": "NW_017363817.1"}
    $ mutalyzer_retriever --id NM_182705.3 --assembly GRCh37
    {"id": "NC_000017.10"}

With ``MUTALYZER_API_URL`` set, the transcript and gene parts come from the cache API.
The sequences and the overview are only read from the local ``*.sequences.json`` files,
so they are empty without them. Chromosome names (e.g., ``chr17``) are known also without
the indices.


Retrieve related reference ids
------------------------------

To obtain the related reference ids use the ``related`` flag.

.. code-block:: console

    $ mutalyzer_retriever --id LRG_303 --related --indent 2
    {
        "ncbi": [
            {
              "id": "NG_008376.4"
            },
            {
              "id": "AC254562.1"
            },
            {
              "id": "NM_000106.6"
            },
            {
              "id": "NR_034118.2"
            }
        ]
    }


