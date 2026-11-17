"""L3 analysis: GWAS Catalog associations for the variants of a sumstats table (PheWAS-style lookup), transformed to GCV2 columns with aligned effect directions.

REST API access: ``analysis/gwascatalog_api``.
"""

import pandas as pd
import numpy as np
from typing import Tuple, Optional, Any

from gwaslab.common.log import Log
from gwaslab.analysis.gwascatalog_api import _extract_numeric_from_string, get_associations_from_gwascatalog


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
    'risk_allele_base': 'EA_GCV2',  # Effect allele from GWAS Catalog
    'snp_effect_allele': 'snp_effect_allele_GCV2',  # Keep original for reference
    
    # Statistics
    'beta': 'BETA_GCV2',  # Will be converted to numeric
    'p_value': 'P_GCV2',
    'risk_frequency': 'EAF_GCV2',  # Risk allele frequency
    'ci_lower': 'BETA_95L_GCV2',
    'ci_upper': 'BETA_95U_GCV2',
    'range': 'range_GCV2',
    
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

# Default columns to include (all available by default)
DEFAULT_GCV2_COLUMNS = [
    'rsID_GCV2', 'CHR_GCV2', 'POS_GCV2', 'EA_GCV2', 'BETA_GCV2', 'P_GCV2',
    'EAF_GCV2', 'BETA_95L_GCV2', 'BETA_95U_GCV2', 'associationId_GCV2',
    'efo_traits_GCV2', 'reported_trait_GCV2', 'GENENAME_GCV2',
    'KNOWN_PUBMED_ID_GCV2', 'KNOWN_AUTHOR_GCV2', 'accession_id_GCV2'
]

# Summary columns for final output (legacy)
SUMMARY_COLUMNS = [
    'GWASCATALOG_TRAIT', 'associationId', 'rsID', 'geneName',
    'RA', 'RAF', 'Beta', 'Unit', 'P-value', 'cohort',
    'initialSampleSize', 'publicationInfo.pubmedId',
    'functionalClass', 'gene.geneName'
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


def _transform_to_gcv2_format(df: pd.DataFrame, 
                             columns: Optional[list] = None) -> pd.DataFrame:
    """Transform API response to GWASLab format with _GCV2 suffix.
    
Parameters
----------
df : pd.DataFrame
    Association DataFrame from API
columns : list, optional
    List of _GCV2 columns to include. If None, includes all available.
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
    
    # Convert BETA_GCV2 to numeric (extract from string if needed)
    if 'BETA_GCV2' in result_df.columns:
        result_df['BETA_GCV2'] = result_df['BETA_GCV2'].apply(_extract_numeric_from_string)
        result_df['BETA_GCV2'] = pd.to_numeric(result_df['BETA_GCV2'], errors='coerce')
    
    # Convert EAF_GCV2 to numeric (handle 'NR' and other non-numeric values)
    if 'EAF_GCV2' in result_df.columns:
        result_df['EAF_GCV2'] = pd.to_numeric(result_df['EAF_GCV2'], errors='coerce')
    
    # Select columns if specified
    if columns is not None:
        available_cols = [col for col in columns if col in result_df.columns]
        if available_cols:
            result_df = result_df[available_cols]
        else:
            # If none of the requested columns exist, return empty with those columns
            result_df = pd.DataFrame(columns=columns)
    
    return result_df


# ============================================================================
# Main Functions
# ============================================================================

def _extract_associations(
    sumstats: pd.DataFrame,
    *,
                         log: Log, verbose: bool = True,
                         fetch_metadata: bool = False,
                         fetch_traits: Optional[bool] = None,
                         fetch_studies: Optional[bool] = None,
                         fetch_variants: Optional[bool] = None,
                         gcv2_columns: Optional[list] = None,
                         use_gcv2_format: bool = True) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
    """Extract and process GWAS Catalog associations for variants in sumstats.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with an rsID column. Limited to 100 unique variants.
    If more than 100 unique variants are provided, only the first 100 will be processed.
log : Log, optional
    Logging object
verbose : bool, optional
    Whether to print log messages
fetch_metadata : bool, optional
    If True, fetch additional metadata (traits, studies, variants).
    If False, only fetch associations (faster, fewer API calls).
Default : True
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
    rsid = "rsID"
    # Set individual flags based on fetch_metadata if not explicitly set
    if fetch_traits is None:
        fetch_traits = fetch_metadata
    if fetch_studies is None:
        fetch_studies = fetch_metadata
    if fetch_variants is None:
        fetch_variants = fetch_metadata
    
    assoc, traits, studies, variants = get_associations_from_gwascatalog(
        sumstats, log=log, verbose=verbose,
        fetch_traits=fetch_traits, fetch_studies=fetch_studies, fetch_variants=fetch_variants
    )
    
    if len(assoc) == 0:
        log.write("No associations!", verbose=verbose)
        return None, None
    
    # Transform to GCV2 format if requested
    if use_gcv2_format:
        log.write("Transforming associations to GWASLab GCV2 format...", verbose=verbose)
        
        # Get raw associations (before normalization) for proper GCV2 transformation
        # Fetch raw associations without normalization
        assoc_raw, _, _, _ = get_associations_from_gwascatalog(
            sumstats, log=log, verbose=verbose,
            fetch_traits=False, fetch_studies=False, fetch_variants=False,
            normalize_columns=False  # Skip normalization to get raw API format
        )
        
        if len(assoc_raw) > 0:
            assoc_gcv2 = _transform_to_gcv2_format(assoc_raw, columns=gcv2_columns)
            log.write(f"Transformed {len(assoc_gcv2)} associations to GCV2 format", verbose=verbose)
            
            # Merge with sumstats on rsID for summary (one row per variant)
            if rsid in sumstats.columns and 'rsID_GCV2' in assoc_gcv2.columns:
                # Group by rsID to handle multiple associations per variant (take first) for merged summary
                assoc_grouped = assoc_gcv2.groupby('rsID_GCV2').first().reset_index()
                
                # Merge GCV2 columns with sumstats
                merged = pd.merge(
                    sumstats,
                    assoc_grouped,
                    left_on=rsid,
                    right_on='rsID_GCV2',
                    how='left',
                    suffixes=('', '_dup')
                )
                # Remove duplicate columns if any
                merged = merged.loc[:, ~merged.columns.str.endswith('_dup')]
                log.write(f"Merged {len(merged)} variants with GWAS Catalog associations (summary: first per variant)", verbose=verbose)
                # Return ALL associations as full, merged as summary
                return assoc_gcv2, merged
            else:
                log.warning("Cannot merge: rsID column mismatch", verbose=verbose)
                return assoc_gcv2, assoc_gcv2
        else:
            log.write("No associations to transform", verbose=verbose)
            return None, None
    
    # Legacy format processing
    # Fix beta values (convert OR to beta if needed)
    assoc = _fix_beta(assoc)

    # Aggregate traits by associationId (if fetched)
    if len(traits) > 0:
        traits_agg = traits.groupby("associationId")[["trait", "shortForm"]].agg(
            lambda x: ",".join(x)
        ).reset_index()
        assoc = pd.merge(assoc, traits_agg, on="associationId", how="left")
    else:
        # Add empty columns if traits were not fetched
        if "trait" not in assoc.columns:
            assoc["trait"] = ""
        if "shortForm" not in assoc.columns:
            assoc["shortForm"] = ""
    
    # Merge with studies (if fetched)
    if len(studies) > 0:
        assoc = pd.merge(assoc, studies, on="associationId", how="left")
    
    # Merge with variants (if fetched)
    if len(variants) > 0:
        assoc = pd.merge(assoc, variants, on="associationId", how="left")
    
    # Rename columns for consistency
    # Only rename betaNum to Beta (not betaUnit, which contains strings)
    rename_dict = {}
    if "trait" in assoc.columns:
        rename_dict["trait"] = "GWASCATALOG_TRAIT"
    if "riskFrequency" in assoc.columns:
        rename_dict["riskFrequency"] = "RAF"
    # Only rename betaNum if it exists (don't use betaUnit which has strings)
    if "betaNum" in assoc.columns:
        rename_dict["betaNum"] = "Beta"
    elif "beta" in assoc.columns:
        rename_dict["beta"] = "Beta"
    if "pvalue" in assoc.columns:
        rename_dict["pvalue"] = "P-value"
    if "betaUnit" in assoc.columns:
        rename_dict["betaUnit"] = "Unit"
    
    if rename_dict:
        assoc = assoc.rename(columns=rename_dict)
    
    # Ensure Beta column exists and is numeric (handle cases where it might be a string with units)
    if "Beta" not in assoc.columns:
        # Try to find numeric beta column (not betaUnit which is a string)
        beta_cols = [col for col in assoc.columns 
                    if 'beta' in col.lower() and 'unit' not in col.lower() and 'direction' not in col.lower()]
        if beta_cols:
            assoc["Beta"] = assoc[beta_cols[0]]
        else:
            # Create empty Beta column if not found
            assoc["Beta"] = np.nan
    
    # Ensure Beta column is numeric (extract numbers from strings if needed)
    assoc = _ensure_numeric_beta(assoc, beta_col="Beta")
    
    # Create summary DataFrame
    available_cols = [col for col in SUMMARY_COLUMNS if col in assoc.columns]
    assoc_summary = assoc[available_cols].copy()
    
    # Align beta values with sumstats
    assoc_summary = _align_beta(sumstats, assoc_summary, log, verbose)
    assoc = _align_beta(sumstats, assoc, log, verbose)
    
    return assoc, assoc_summary


# ============================================================================
# Beta Processing Functions
# ============================================================================

def _fix_beta(association: pd.DataFrame) -> pd.DataFrame:
    """Fix beta values by converting OR to beta or using range if beta is missing.
    
Parameters
----------
association : pd.DataFrame
    Association DataFrame
Returns
-------
pd.DataFrame
    Association DataFrame with fixed beta values
"""
    association = association.copy()
    
    # Initialize missing columns
    for col in ["betaNum", "orPerCopyNum", "range"]:
        if col not in association.columns:
            association[col] = pd.NA
    
    # Convert OR to beta where beta is missing
    is_or_available = association["betaNum"].isna() & association["orPerCopyNum"].notna()
    association.loc[is_or_available, "betaNum"] = np.log(association.loc[is_or_available, "orPerCopyNum"])
    
    # Use range midpoint where both beta and OR are missing
    is_range_available = (
        association["betaNum"].isna() & 
        association["orPerCopyNum"].isna() & 
        association["range"].notna()
    )
    association.loc[is_range_available, "betaNum"] = association.loc[is_range_available, "range"].apply(_parse_range)
    
    return association


def _parse_range(x: str) -> float:
    """Parse range string and return midpoint of log-transformed values.
    
Parameters
----------
x : str
    Range string like "[0.5-2.0]"
Returns
-------
float
    Midpoint of log-transformed range
"""
    try:
        range_list = x.strip("[|]").split("-")
        if len(range_list) != 2:
            return np.nan
        
        high = np.log(float(range_list[1]))
        low = np.log(float(range_list[0]))
        return (high + low) / 2
    except (ValueError, IndexError, AttributeError):
        return np.nan


def _ensure_numeric_beta(df: pd.DataFrame, beta_col: str = "Beta") -> pd.DataFrame:
    """Ensure Beta column is numeric, extracting numbers from strings if needed.
    
    Handles strings like "0.5526137 unit increase" or "0.5526137 unit decrease"
    by extracting the numeric value and applying the appropriate sign.
    
Parameters
----------
df : pd.DataFrame
    DataFrame with Beta column
beta_col : str, optional
    Name of the beta column (default: "Beta")
Returns
-------
pd.DataFrame
    DataFrame with numeric Beta column
"""
    if beta_col not in df.columns:
        return df
    
    df = df.copy()
    
    # Check if column contains strings
    if df[beta_col].dtype == 'object':
        # Apply _extract_numeric_from_string FIRST to handle strings like "0.5 unit increase/decrease"
        # This must be done before pd.to_numeric to preserve the original string content
        df[beta_col] = df[beta_col].apply(_extract_numeric_from_string)
        # Convert to numeric
        df[beta_col] = pd.to_numeric(df[beta_col], errors='coerce')
    
    return df


def _align_beta(sumstats: pd.DataFrame, assoc_df: pd.DataFrame, 
               log: Log, verbose: bool) -> pd.DataFrame:
    """Align beta values between GWAS Catalog and sumstats.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame
assoc_df : pd.DataFrame
    Association DataFrame from GWAS Catalog
log : Log
    Logging object
verbose : bool
    Whether to print log messages
Returns
-------
pd.DataFrame
    Association DataFrame with aligned beta values
"""
    # Merge with sumstats
    log.write("Merging GWAS Catalog associations with Sumstats...", verbose=verbose)
    
    merge_cols = ["rsID", "CHR", "POS", "EA", "NEA", "BETA"]
    available_cols = [col for col in merge_cols if col in sumstats.columns]
    
    if "rsID" not in available_cols:
        log.warning("rsID column not found in sumstats, cannot merge", verbose=verbose)
        return assoc_df
    
    assoc_df = pd.merge(
        sumstats[available_cols], 
        assoc_df, 
        on="rsID", 
        how="inner"
    )
    
    # Ensure Beta column is numeric before calculations
    assoc_df = _ensure_numeric_beta(assoc_df, beta_col="Beta")
    
    # Initialize aligned beta columns (ensure they're float type)
    assoc_df["GC_Beta_GL_RA"] = np.nan
    assoc_df["GC_Beta_GL_EA"] = np.nan
    assoc_df["GC_Beta_GL_RA"] = assoc_df["GC_Beta_GL_RA"].astype(float)
    assoc_df["GC_Beta_GL_EA"] = assoc_df["GC_Beta_GL_EA"].astype(float)
    
    # Determine risk allele from sumstats (allele with positive beta)
    assoc_df["_GL_RA_BETA"] = assoc_df["BETA"].abs()
    assoc_df["_GL_RA"] = assoc_df["EA"]
    assoc_df["_GL_NRA"] = assoc_df["NEA"]
    
    # Flip if beta is negative
    is_flipped = assoc_df["BETA"] < 0
    assoc_df.loc[is_flipped, "_GL_RA"] = assoc_df.loc[is_flipped, "NEA"]
    assoc_df.loc[is_flipped, "_GL_NRA"] = assoc_df.loc[is_flipped, "EA"]
    
    # Align with risk allele (RA)
    is_matched = assoc_df["_GL_RA"] == assoc_df["RA"]
    log.write(f" -GL_RA matched RA for {sum(is_matched)} variants", verbose=verbose)
    # Ensure we're assigning numeric values
    beta_values = pd.to_numeric(assoc_df.loc[is_matched, "Beta"], errors='coerce')
    assoc_df.loc[is_matched, "GC_Beta_GL_RA"] = beta_values.values
    
    is_flipped_ra = assoc_df["_GL_NRA"] == assoc_df["RA"]
    log.write(f" -GL_NRA matched RA for {sum(is_flipped_ra)} variants. Aligning...", verbose=verbose)
    # Negate numeric values
    beta_values_flipped = pd.to_numeric(assoc_df.loc[is_flipped_ra, "Beta"], errors='coerce')
    assoc_df.loc[is_flipped_ra, "GC_Beta_GL_RA"] = -beta_values_flipped.values
    
    # Align with effect allele (EA)
    is_matched_ea = assoc_df["EA"] == assoc_df["RA"]
    log.write(f" -EA matched RA for {sum(is_matched_ea)} variants", verbose=verbose)
    beta_values_ea = pd.to_numeric(assoc_df.loc[is_matched_ea, "Beta"], errors='coerce')
    assoc_df.loc[is_matched_ea, "GC_Beta_GL_EA"] = beta_values_ea.values
    
    is_flipped_ea = assoc_df["NEA"] == assoc_df["RA"]
    log.write(f" -NEA matched RA for {sum(is_flipped_ea)} variants. Aligning...", verbose=verbose)
    beta_values_ea_flipped = pd.to_numeric(assoc_df.loc[is_flipped_ea, "Beta"], errors='coerce')
    assoc_df.loc[is_flipped_ea, "GC_Beta_GL_EA"] = -beta_values_ea_flipped.values
    
    # Report unmatched
    not_matched = (assoc_df["_GL_RA"] != assoc_df["RA"]) & (assoc_df["_GL_NRA"] != assoc_df["RA"])
    log.write(f" -NEA and EA not matching RA for {sum(not_matched)} variants", verbose=verbose)
    
    return assoc_df
