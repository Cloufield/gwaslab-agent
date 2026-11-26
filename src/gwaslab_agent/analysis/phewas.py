"""L3 analysis: GWAS Catalog associations for the variants of a sumstats table (PheWAS-style lookup), transformed to GCV2 columns with aligned effect directions.

REST API access: ``analysis/gwascatalog_api``.
"""

import pandas as pd
from pathlib import Path
from typing import Tuple, Optional, Any

from gwaslab_agent.common.log import Log
from gwaslab_agent.analysis.gwascatalog_api import _normalize_association_columns, get_associations_from_gwascatalog
from gwaslab_agent.analysis.gwascatalog_effects import (
    ALIGNED_FIELDS, EFFECT_FIELDS, align_catalog_effects, parse_catalog_effects, read_alignment_evidence,
    reported_effect_alleles,
)


# ============================================================================
# Constants
# ============================================================================

# Mapping from API v2 columns to GWASLab standard columns with _GCV2 suffix
# This maps API response fields to GWASLab reserved headers
API_TO_GWASLAB_MAPPING = {
    # Basic identifiers
    'variant_rsID': 'rsID_GCV2',
    'association_id': 'associationId_GCV2',
    'accession_id': 'accession_id_GCV2',
    
    # Genomic coordinates (will be extracted from locations)
    # 'CHR_GCV2': extracted from locations
    # 'POS_GCV2': extracted from locations
    
    # Alleles
    'snp_effect_allele': 'snp_effect_allele_GCV2',  # Keep original for reference
    'multi_snp_haplotype': 'multi_snp_haplotype_GCV2',
    'snp_interaction': 'snp_interaction_GCV2',
    
    'p_value': 'P_GCV2',
    'snp_allele': 'snp_allele_GCV2',

    # Traits and genes
    'efo_traits': 'efo_traits_GCV2',  # Will be processed
    'reported_trait': 'reported_trait_GCV2',
    'mapped_genes': 'GENENAME_GCV2',  # Will be joined
    'locations': 'locations_GCV2',  # Will be processed
    
    # Study information
    'pubmed_id': 'KNOWN_PUBMED_ID_GCV2',
    'first_author': 'KNOWN_AUTHOR_GCV2',
    'pvalue_description': 'pvalue_description_GCV2',
    'bg_efo_traits': 'bg_efo_traits_GCV2',
}

# Summary columns for final output (legacy)
SUMMARY_COLUMNS = [
    'GWASCATALOG_TRAIT', 'associationId', 'rsID', 'geneName',
    'RA', 'RAF', 'Beta', 'Unit', 'P-value', 'cohort',
    'initialSampleSize', 'publicationInfo.pubmedId',
    'functionalClass', 'gene.geneName',
    *[column for column in EFFECT_FIELDS if column not in ('BETA', 'BETA_UNIT')],
    *ALIGNED_FIELDS, 'GC_Beta_GL_RA',
]


def _extract_chr_pos_from_locations(locations: Any) -> Tuple[Optional[str], Optional[int]]:
    """Extract chromosome and position from locations field.
    
Parameters
----------
locations : Any
    Locations value (usually a list like ['12:111803962'])
Returns
-------
Tuple[Optional[str], Optional[int]]
    (chromosome, position) or (None, None) if extraction fails
"""
    if not isinstance(locations, list) or len(locations) == 0:
        return None, None
    
    location_str = locations[0]
    if not isinstance(location_str, str):
        return None, None
    
    # Format: "12:111803962" or "chr12:111803962"
    parts = location_str.replace('chr', '').split(':')
    if len(parts) == 2:
        try:
            chr_val = parts[0]
            pos_val = int(parts[1])
            return chr_val, pos_val
        except (ValueError, IndexError):
            pass
    
    return None, None


def _extract_trait_names(efo_traits: Any) -> str:
    """Extract trait names from efo_traits field.
    
Parameters
----------
efo_traits : Any
    efo_traits value (list of dicts)
Returns
-------
str
    Comma-separated trait names
"""
    if not isinstance(efo_traits, list):
        return ""
    
    trait_names = []
    for trait_info in efo_traits:
        if isinstance(trait_info, dict):
            trait_name = trait_info.get('efo_trait', trait_info.get('trait', ''))
            if trait_name:
                trait_names.append(trait_name)
    
    return ', '.join(trait_names) if trait_names else ""


def _transform_to_gcv2_format(df: pd.DataFrame, effects: pd.DataFrame) -> pd.DataFrame:
    """Transform API response to GWASLab format with _GCV2 suffix.
    
Parameters
----------
df : pd.DataFrame
    Association DataFrame from API.
effects : pd.DataFrame
    Parsed and original effect fields.
Returns
-------
pd.DataFrame
    Transformed DataFrame with _GCV2 columns
"""
    if len(df) == 0:
        return df
    
    result_df = pd.DataFrame()
    
    # Map basic columns
    for api_col, gwaslab_col in API_TO_GWASLAB_MAPPING.items():
        if api_col in df.columns:
            result_df[gwaslab_col] = df[api_col]
    
    # Extract CHR and POS from locations
    if 'locations' in df.columns:
        chr_pos = df['locations'].apply(_extract_chr_pos_from_locations)
        result_df['CHR_GCV2'] = chr_pos.apply(lambda x: x[0] if x[0] else None)
        result_df['POS_GCV2'] = chr_pos.apply(lambda x: x[1] if x[1] else None)
    
    # Extract trait names from efo_traits
    if 'efo_traits' in df.columns:
        result_df['efo_traits_GCV2'] = df['efo_traits'].apply(_extract_trait_names)
    
    # Extract reported traits (join list)
    if 'reported_trait' in df.columns:
        result_df['reported_trait_GCV2'] = df['reported_trait'].apply(
            lambda x: ', '.join(x) if isinstance(x, list) else str(x) if x else ""
        )
    
    # Extract and join mapped genes
    if 'mapped_genes' in df.columns:
        result_df['GENENAME_GCV2'] = df['mapped_genes'].apply(
            lambda x: ', '.join(x) if isinstance(x, list) else str(x) if x else ""
        )
    
    result_df["rsID_GCV2"] = df["rsID"]
    result_df["EA_GCV2"] = reported_effect_alleles(df)
    effects = effects.rename(columns={"RAF": "EAF", "CI_TEXT": "range"})
    return result_df.join(effects.add_suffix("_GCV2"))


def _gcv2_summary(sumstats, associations, transformed, effects, evidence, columns):
    first = transformed.drop_duplicates("rsID_GCV2", keep="first")
    identifiers = pd.Series(first.index, index=first["rsID_GCV2"])
    row_ids = sumstats["rsID"].map(identifiers)
    aligned = align_catalog_effects(sumstats, row_ids, associations, effects, evidence)

    keep = list(first) if columns is None else [column for column in columns if column in first]
    by_variant = first[keep].set_index(first["rsID_GCV2"])
    summary = sumstats.drop(columns=keep, errors="ignore").join(by_variant, on="rsID")
    if columns is not None:
        aligned = aligned[[column for column in aligned if column in columns]]
    return summary.assign(**{column: aligned[column].to_numpy() for column in aligned})


def _legacy_output(sumstats, associations, effects, metadata, evidence):
    traits, studies, variants = metadata
    legacy = _normalize_association_columns(associations)
    legacy["RA"] = reported_effect_alleles(associations)
    legacy = legacy.join(effects.rename(columns={"BETA": "Beta", "BETA_UNIT": "Unit"}))
    if not traits.empty:
        labels = traits.groupby("associationId")[["trait", "shortForm"]].agg(", ".join)
        legacy = legacy.join(labels, on="associationId")
    else:
        if "efo_traits" in associations:
            legacy["trait"] = associations["efo_traits"].map(_extract_trait_names)
        else:
            legacy["trait"] = ""
        legacy["shortForm"] = ""

    for extra in (studies, variants):
        if not extra.empty:
            fields = extra.columns.difference(legacy.columns)
            legacy = legacy.join(extra.set_index("associationId")[fields], on="associationId")

    legacy = legacy.rename(columns={"trait": "GWASCATALOG_TRAIT", "pvalue": "P-value"})
    input_columns = [column for column in ("rsID", "CHR", "POS", "EA", "NEA", "BETA") if column in sumstats]
    legacy = sumstats[input_columns].merge(legacy.assign(_catalog_row=legacy.index), on="rsID")
    aligned = align_catalog_effects(legacy, legacy.pop("_catalog_row"), associations, effects, evidence)
    legacy = legacy.join(aligned)
    if "BETA" in legacy:
        input_beta = pd.to_numeric(legacy["BETA"], errors="coerce")
        beta = legacy["GC_Beta_GL_EA"]
        legacy["GC_Beta_GL_RA"] = beta.where(input_beta.ge(0), -beta.where(input_beta.lt(0)))
    summary = legacy[[column for column in (*input_columns, *SUMMARY_COLUMNS) if column in legacy]]
    return legacy, summary.loc[:, ~summary.columns.duplicated()]


# ============================================================================
# Main Functions
# ============================================================================

def _extract_associations(
    sumstats: pd.DataFrame,
    *,
    log: Log,
    fetch_metadata: bool = False,
    fetch_traits: Optional[bool] = None,
    fetch_studies: Optional[bool] = None,
    fetch_variants: Optional[bool] = None,
    gcv2_columns: Optional[list] = None,
    use_gcv2_format: bool = True,
    alignment_evidence: Optional[Path] = None,
    build: str = "99",
) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
    """Extract and process GWAS Catalog associations for variants in sumstats.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with an rsID column. Limited to 100 unique variants.
    If more than 100 unique variants are provided, only the first 100 will be processed.
log : Log, optional
    Logging object
fetch_metadata : bool, optional
    If True, fetch additional metadata (traits, studies, variants).
    If False, only fetch associations (faster, fewer API calls). Default: False
fetch_traits : bool, optional
    If True, fetch traits. If False, skip traits.
    If None, uses fetch_metadata value. Default: None
fetch_studies : bool, optional
    If True, fetch studies. If False, skip studies.
    If None, uses fetch_metadata value. Default: None
fetch_variants : bool, optional
    If True, fetch variants. If False, skip variants.
    If None, uses fetch_metadata value. Default: None
Returns
-------
Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]
    (associations_full, associations_summary) or (None, None) if no associations
        
Note
----
The input is limited to 100 unique variants to prevent excessive API calls.
If more variants are provided, only the first 100 will be processed and a warning will be issued.
"""
    evidence = read_alignment_evidence(alignment_evidence, build)
    assoc, traits, studies, variants = get_associations_from_gwascatalog(
        sumstats, log=log, fetch_metadata=fetch_metadata, fetch_traits=fetch_traits,
        fetch_studies=fetch_studies, fetch_variants=fetch_variants, normalize_columns=False,
    )
    if assoc.empty:
        log.write("No associations found")
        return None, None

    effects = parse_catalog_effects(assoc)
    if not use_gcv2_format:
        return _legacy_output(sumstats, assoc, effects, (traits, studies, variants), evidence)

    assoc_gcv2 = _transform_to_gcv2_format(assoc, effects)
    join_key = assoc_gcv2.get("associationId_GCV2")
    if not studies.empty:
        metadata = studies.set_index("associationId")
        for column in ("initialSampleSize", "cohort"):
            assoc_gcv2[f"{column}_GCV2"] = join_key.map(metadata[column])
    if not variants.empty:
        assoc_gcv2["functionalClass_GCV2"] = join_key.map(variants.set_index("associationId")["functionalClass"])
    if not traits.empty:
        identifiers = traits.groupby("associationId")["shortForm"].agg(", ".join)
        assoc_gcv2["trait_ids_GCV2"] = join_key.map(identifiers)

    merged = _gcv2_summary(sumstats, assoc, assoc_gcv2, effects, evidence, gcv2_columns)
    if gcv2_columns is not None:
        assoc_gcv2 = assoc_gcv2[[column for column in gcv2_columns if column in assoc_gcv2]]
    log.write(f"Merged {len(merged)} input rows with their first GWAS Catalog association")
    return assoc_gcv2, merged
