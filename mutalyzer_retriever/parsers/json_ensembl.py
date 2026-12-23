import requests

from ..configuration import DEFAULT_TIMEOUT
from ..util import f_e, make_location

# Transcript biotypes in Tark (human Ensembl releases 75-116) that Ensembl's GFF3 writes as
# mRNA (polymorphic_pseudogene: protein_coding_LoF since release 107).
MRNA_BIOTYPES = (
    "protein_coding",
    "nonsense_mediated_decay",
    "non_stop_decay",
    "protein_coding_LoF",
    "polymorphic_pseudogene",
)
# Those written as lnc_RNA, miRNA, snRNA, ... (ncRNA in parsers/gff3.py); the older ones
# (e.g., lincRNA, antisense, processed_transcript) were written as lnc_RNA.
NCRNA_BIOTYPES = (
    "lncRNA",
    "retained_intron",
    "processed_transcript",
    "miRNA",
    "snRNA",
    "snoRNA",
    "scaRNA",
    "sRNA",
    "rRNA",
    "Mt_rRNA",
    "Mt_tRNA",
    "ribozyme",
    "vault_RNA",
    # Became lncRNA in release 97 (known_ncrna miRNA, vaultRNA vault_RNA).
    "lincRNA",
    "antisense",
    "antisense_RNA",
    "sense_intronic",
    "sense_overlapping",
    "3prime_overlapping_ncRNA",
    "3prime_overlapping_ncrna",
    "bidirectional_promoter_lncRNA",
    "bidirectional_promoter_lncrna",
    "macro_lncRNA",
    "non_coding",
    "known_ncrna",
    "vaultRNA",
    "scRNA",
    "TEC",
)
# The type parsers/gff3.py gives the others (than mRNA) in the GFF3 route.
BIOTYPE_TYPES = {
    "protein_coding_CDS_not_defined": "mRNA",
    "misc_RNA": "transcript",
    "artifact": "transcript",
    **{biotype: "ncRNA" for biotype in NCRNA_BIOTYPES},
}


def _feature(raw_dict):
    """Convert a general tark sub-dictionary into our internal model.
       - only id and location info;
       - Tark locations are 1-based, our model is 0-based.
    """
    return {
        "id": raw_dict["stable_id"],
        "location": make_location(
            raw_dict["loc_start"] - 1, raw_dict["loc_end"], raw_dict.get("loc_strand")
        ),
    }


def _annotations(ref_id, location, features):
    return {
        "id": ref_id,
        "type": "record",
        "location": location,
        "features": features,
    }


def _exons(tark_exons):
    """Convert exons info from tark response list into internal exon list."""
    exons = []
    for tark_exon in tark_exons:
        exon = _feature(tark_exon)
        exon["type"] = "exon"
        exons.append(exon)
    return exons


def _translation(tark_translations, loc_region):
    """Convert translations per transcript from tark list into internal translation list.
       - null for non-coding RNA in input, return an empty list;
       - one value for coding RNA in input, return a list of one item;
       - rarely multiple values for coding RNA in input with different versions,
         return a list of multiple items.
       - tark does not expose a translation table, so use the vertebrate mitochondrial
         table for the MT region.
    """
    translations = []
    for tark_translation in tark_translations:
        translation = _feature(tark_translation)
        translation["type"] = "CDS"
        translation["qualifiers"] = {
            "version": str(tark_translation["stable_id_version"])
        }
        if loc_region == "MT":
            translation["qualifiers"]["translation_table"] = "2"
        translations.append(translation)
    return translations


def _transcript(tark_transcript, exon_features, translation_feature):
    """Convert transcript from tark list into internal transcript list.
       - Tark has the biotype (e.g., protein_coding, lincRNA), change it to the type and
         qualifiers of the GFF3 route (e.g., mRNA, ncRNA with the biotype).
    """
    transcript = {}
    transcript = _feature(tark_transcript)
    transcript["qualifiers"] = {
        "assembly_name": tark_transcript["assembly"],
        "version": str(tark_transcript["stable_id_version"]),
        "tag": ["basic"],
    }
    biotype = tark_transcript["biotype"]
    if biotype in MRNA_BIOTYPES:
        transcript["type"] = "mRNA"
    else:
        # Pseudogenes (but polymorphic_pseudogene, above) as ncRNA. Others (e.g., TR_V_gene)
        # as they are: the GFF3 route does not keep them.
        default_type = "ncRNA" if biotype.endswith("pseudogene") else biotype
        transcript["type"] = BIOTYPE_TYPES.get(biotype, default_type)
        transcript["qualifiers"]["biotype"] = biotype
    if tark_transcript.get("mane_transcript_type"):
        transcript["qualifiers"]["tag"].append(tark_transcript["mane_transcript_type"])
    transcript["features"] = exon_features + translation_feature
    return [transcript]


def _gene(tark_gene, gene_feature):
    """Convert gene info from tark list into internal gene list."""
    gene = {}
    gene = _feature(tark_gene)
    gene["type"] = "gene"
    gene["qualifiers"] = {
        "assembly_name": tark_gene["assembly"],
        "version": str(tark_gene["stable_id_version"]),
        "name": tark_gene["name"],
    }
    gene["features"] = gene_feature
    return [gene]


def _seq_from_rest(
    assembly, chr_idx, strand, loc_start, loc_end, timeout=DEFAULT_TIMEOUT
):
    """Retrieve sequence from ensembl Rest API."""
    if assembly == "GRCh38":
        server = "https://rest.ensembl.org"
    elif assembly == "GRCh37":
        server = "https://grch37.rest.ensembl.org"
    else:
        raise NameError("Unsupported assembly {assembly}")
    ext = f"/sequence/region/human/{chr_idx}:{loc_start}..{loc_end}:{strand}?"
    try:
        r = requests.get(
            server + ext, headers={"Content-Type": "text/plain"}, timeout=timeout
        )
        r.raise_for_status()
    except requests.exceptions.RequestException as e:
        raise ConnectionError(f_e("ensembl sequence", e)) from e
    return r.text


def _sequence(tark_result, timeout=DEFAULT_TIMEOUT):
    return {
        "seq": _seq_from_rest(
            tark_result["assembly"],
            tark_result["loc_region"],
            tark_result["loc_strand"],
            tark_result["loc_start"],
            tark_result["loc_end"],
            timeout,
        ),
        "description": " ".join(
            [
                f"{tark_result['stable_id']}.{str(tark_result['stable_id_version'])}",
                ":".join(
                    [
                        "chromosome",
                        tark_result["assembly"],
                        str(tark_result["loc_region"]),
                        str(tark_result["loc_start"]),
                        str(tark_result["loc_end"]),
                        str(tark_result["loc_strand"]),
                    ]
                ),
            ]
        ),
    }


def _latest_result(tark_results):
    """Take the latest version from a Tark response."""
    results = tark_results.get("results")
    if results:
        return results[-1]
    raise NameError(f_e("ensembl tark", e=None, extra="returns no results"))


def parse(tark_results):
    """Convert the Tark json response into the retriever annotations model.
       - for genes, take the latest version with "name" field in case of same stable ID
    """
    tark_result = _latest_result(tark_results)

    exon_features = _exons(tark_result["exons"])

    translation_features = _translation(
        tark_result["translations"], tark_result["loc_region"]
    )

    transcript_features = _transcript(tark_result, exon_features, translation_features)

    genes = sorted(
        tark_result["genes"],
        key=lambda g: (g["stable_id_version"], 0 if g["name"] is None else 1),
    )
    tark_gene = genes[-1]
    gene_feature = _gene(tark_gene, gene_feature=transcript_features)

    return _annotations(
        tark_result["loc_region"],
        make_location(tark_result["loc_start"] - 1, tark_result["loc_end"]),
        gene_feature,
    )


def sequence(tark_results, timeout=DEFAULT_TIMEOUT):
    """Fetch the sequence (via Ensembl's REST API) for a Tark response."""
    return _sequence(_latest_result(tark_results), timeout)
