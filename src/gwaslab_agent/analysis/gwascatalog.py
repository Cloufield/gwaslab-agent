"""Fetch curated GWAS Catalog trait associations as a GWASLab table."""

import pandas as pd

from gwaslab_agent.analysis.gwascatalog_effects import (
    EFFECT_FIELDS,
    parse_catalog_effects,
)
from gwaslab_agent.common.log import Log
from gwaslab_agent.qc.sort import sort_coordinate
from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient
from gwaslab_agent.schema.chromosomes import get_chr_to_number

_EFFECT_METADATA = ["CATALOG_EA", *[field for field in EFFECT_FIELDS if field not in ("BETA", "OR")]]
GWASCATALOG_COLUMNS = [
    "SNPID", "CHR", "POS", "REPORT_GENENAME", "CLOSEST_GENENAMES", "FUNCTION_CLASS",
    "OR", "BETA", "SE", "P", "TRAIT", "STUDY", "PUBMEDID", "AUTHOR", "MAPPED_GENES", *_EFFECT_METADATA,
]
GWASCATALOG_OTHER_COLUMNS = [
    "REPORT_GENENAME", "CLOSEST_GENENAMES", "FUNCTION_CLASS",
    "TRAIT", "STUDY", "PUBMEDID", "AUTHOR", "MAPPED_GENES", *_EFFECT_METADATA,
]


def gwascatalog_trait(
    efo: str,
    *,
    source: str = "NCBI",
    sig_level: float = 5e-8,
    show_child_traits: bool = True,
    use_cache: bool = True,
    cache_dir: str = "./",
    log: Log,
) -> pd.DataFrame:
    """Fetch significant GRCh38 associations for an EFO or MONDO trait via REST API v2."""
    client = GWASCatalogClient(log=log)
    known = client.get_known_variants_for_trait(
        efo, sig_level=sig_level, show_child_traits=show_child_traits,
        use_cache=use_cache, cache_dir=cache_dir,
    ).rename(columns={"REPORT_GENENAME": "MAPPED_GENES"})
    if not known.empty:
        log.write(f" -Showing Catalog mapped genes. Association records lack {source}-specific genomic contexts.")
        known["CHR"] = known["CHR"].astype("string").str.upper().map(get_chr_to_number()).astype("Int64")
        known["POS"] = known["POS"].astype("Int64")
        raw_fields = {
            "BETA": "beta", "OR_TEXT": "or_value", "OR_PER_COPY_NUM": "or_per_copy_num",
            "CI_LOWER": "ci_lower", "CI_UPPER": "ci_upper", "CI_TEXT": "range", "RAF_TEXT": "risk_frequency",
        }
        effects = parse_catalog_effects(known[list(raw_fields)].rename(columns=raw_fields))
        known = known.assign(**effects)
        for column in ("SE", "P"):
            known[column] = pd.to_numeric(known[column], errors="coerce")
        known = sort_coordinate(known, log=log)
    return known.reindex(columns=GWASCATALOG_COLUMNS)
