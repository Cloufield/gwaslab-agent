"""L3 analysis: fetch GWAS Catalog associations and their study/trait/variant metadata from the REST API."""

import pandas as pd
import numpy as np
from typing import Tuple, Optional, Any

from gwaslab.common.log import Log


# Legacy column mappings (for backward compatibility)
COLUMN_MAPPING = {
    'association_id': 'associationId',
    'p_value': 'pvalue',
    'beta': 'betaNum',
    'or_per_copy_num': 'orPerCopyNum',
    'risk_frequency': 'riskFrequency',
    'standard_error': 'standardError',
    'functional_class': 'functionalClass',
    'accession_id': 'accession_id',
}


# ============================================================================
# Helper Functions
# ============================================================================

def _extract_scalar_value(value: Any) -> Optional[Any]:
    """Extract scalar value from pandas Series, list, or array.
    
Parameters
----------
value : Any
    Value that might be a Series, list, array, or scalar
Returns
-------
Optional[Any]
    Scalar value or None if extraction fails
"""
    if value is None:
        return None
    
    try:
        # Handle pandas Series
        if hasattr(value, 'iloc'):
            return value.iloc[0] if len(value) > 0 else None
        # Handle lists/tuples
        elif isinstance(value, (list, tuple)):
            return value[0] if len(value) > 0 else None
        # Handle numpy arrays
        elif hasattr(value, 'item'):
            return value.item()
        # Already a scalar
        else:
            return value
    except (TypeError, ValueError, AttributeError, IndexError):
        return None


def _is_valid_value(value: Any) -> bool:
    """Check if a value is valid (not None, not NaN, not empty string).
    
Parameters
----------
value : Any
    Value to check
Returns
-------
bool
    True if value is valid, False otherwise
"""
    if value is None:
        return False
    
    # Check for pandas NA
    try:
        if pd.isna(value):
            return False
    except (TypeError, ValueError):
        pass
    
    # Check for string 'nan'
    if isinstance(value, str) and value.lower() == 'nan':
        return False
    
    # Check for empty string
    if isinstance(value, str) and not value.strip():
        return False
    
    return True


def _extract_risk_allele(snp_effect_allele: Any) -> Optional[str]:
    """Extract risk allele base from snp_effect_allele field.
    
Parameters
----------
snp_effect_allele : Any
    snp_effect_allele value (usually a list like ['rs123-A'])
Returns
-------
Optional[str]
    Risk allele base (e.g., 'A') or None
"""
    if not isinstance(snp_effect_allele, list) or len(snp_effect_allele) == 0:
        return None
    
    risk_allele_str = snp_effect_allele[0]
    if not isinstance(risk_allele_str, str):
        return None
    
    # Split on '-' and get the last part (allele base)
    parts = risk_allele_str.split('-')
    return parts[-1] if len(parts) > 1 else None


def _extract_genes(mapped_genes: Any) -> Optional[str]:
    """Extract and join gene names from mapped_genes field.
    
Parameters
----------
mapped_genes : Any
    mapped_genes value (list of strings, some may be comma-separated)
Returns
-------
Optional[str]
    Comma-separated gene names or None
"""
    if not isinstance(mapped_genes, list):
        return None
    
    all_genes = []
    for gene_str in mapped_genes:
        if isinstance(gene_str, str):
            genes = [g.strip() for g in gene_str.split(',') if g.strip()]
            all_genes.extend(genes)
    
    return ','.join(all_genes) if all_genes else None


def _normalize_association_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Normalize column names in association DataFrame.
    
Parameters
----------
df : pd.DataFrame
    Association DataFrame with API v2 column names
Returns
-------
pd.DataFrame
    DataFrame with normalized column names
"""
    df = df.copy()
    
    # Apply column mapping
    for old_col, new_col in COLUMN_MAPPING.items():
        if old_col in df.columns:
            df = df.rename(columns={old_col: new_col})
    
    # Ensure associationId column exists
    if 'associationId' not in df.columns:
        if 'association_id' in df.columns:
            df['associationId'] = df['association_id']
        else:
            # Try to find any column with 'association' in the name
            assoc_cols = [col for col in df.columns if 'association' in col.lower()]
            if assoc_cols:
                df['associationId'] = df[assoc_cols[0]]
    
    # Ensure betaNum is numeric (handle cases where API returns strings)
    # Check if betaNum exists, if not, try 'beta' field
    beta_col = None
    if 'betaNum' in df.columns:
        beta_col = 'betaNum'
    elif 'beta' in df.columns:
        beta_col = 'beta'
    
    if beta_col:
        # First check if values are strings that need parsing (e.g., "0.5526137 unit increase")
        # Apply _extract_numeric_from_string BEFORE pd.to_numeric to handle direction keywords
        if df[beta_col].dtype == 'object':
            df[beta_col] = df[beta_col].apply(_extract_numeric_from_string)
        
        # Convert to numeric
        df[beta_col] = pd.to_numeric(df[beta_col], errors='coerce')
        
        # Ensure we have betaNum column (rename if needed)
        if beta_col != 'betaNum':
            df['betaNum'] = df[beta_col]
    
    return df


def get_associations_from_gwascatalog(sumstats: pd.DataFrame, 
                                     log: Optional[Log] = None, verbose: bool = True,
                                     fetch_metadata: bool = True,
                                     fetch_traits: Optional[bool] = None,
                                     fetch_studies: Optional[bool] = None,
                                     fetch_variants: Optional[bool] = None,
                                     normalize_columns: bool = True) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Get associations from GWAS Catalog API v2 for variants in sumstats.
    
    This function retrieves associations from the GWAS Catalog API v2 for each unique
    variant in the sumstats DataFrame. Optionally, it can also fetch additional metadata
    (traits, studies, variants) for each association.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame with rsID column. Limited to 100 unique variants.
    If more than 100 unique variants are provided, only the first 100 will be processed.
log : Log, optional
    Logging object
verbose : bool, optional
    Whether to print log messages
fetch_metadata : bool, optional
    If True, fetch additional metadata (traits, studies, variants) for each association.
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
Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]
    (associations, traits, studies, variants) DataFrames.
    If metadata fetching is disabled, corresponding DataFrames will be empty.
        
Note
----
The input is limited to 100 unique variants to prevent excessive API calls.
If more variants are provided, only the first 100 will be processed and a warning will be issued.
        
Examples
--------
    >>> # Fetch only associations (fastest)
    >>> assoc, traits, studies, variants = get_associations_from_gwascatalog(
    ...     sumstats, fetch_metadata=False
    ... )
    >>> 
    >>> # Fetch associations and traits only
    >>> assoc, traits, studies, variants = get_associations_from_gwascatalog(
    ...     sumstats, fetch_traits=True, fetch_studies=False, fetch_variants=False
    ... )
"""
    rsid = "rsID"
    log = Log() if log is None else log
    from gwaslab.extension.gwascatalog.gwascatalog import GWASCatalogClient
    
    # Set individual flags based on fetch_metadata if not explicitly set
    if fetch_traits is None:
        fetch_traits = fetch_metadata
    if fetch_studies is None:
        fetch_studies = fetch_metadata
    if fetch_variants is None:
        fetch_variants = fetch_metadata
    
    client = GWASCatalogClient(verbose=verbose, log=log)
    
    # Get unique variants
    unique_sumstats = sumstats.dropna(subset=[rsid]).drop_duplicates(subset=[rsid])
    
    if len(unique_sumstats) == 0:
        log.write("No valid rsIDs found in sumstats", verbose=verbose)
        return (pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame())
    
    # Limit to 100 variants
    MAX_VARIANTS = 100
    if len(unique_sumstats) > MAX_VARIANTS:
        log.warning(f"Input contains {len(unique_sumstats)} unique variants. Limiting to first {MAX_VARIANTS} variants for API query.", verbose=verbose)
        unique_sumstats = unique_sumstats.head(MAX_VARIANTS)
    
    # Step 1: Get associations for each variant
    association = _fetch_associations(client, unique_sumstats, rsid, log, verbose, normalize_columns=normalize_columns)
    
    if len(association) == 0:
        log.write("No associations found", verbose=verbose)
        return (pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame())
    
    # Step 2: Get traits, studies, and variants for each unique association (if requested)
    if fetch_traits or fetch_studies or fetch_variants:
        traits, studies, variants = _fetch_metadata(
            client, association, rsid, log, verbose,
            fetch_traits=fetch_traits, fetch_studies=fetch_studies, fetch_variants=fetch_variants
        )
    else:
        log.write("Skipping metadata fetch (traits, studies, variants) as requested", verbose=verbose)
        traits = pd.DataFrame()
        studies = pd.DataFrame()
        variants = pd.DataFrame()
    
    return association, traits, studies, variants


def _fetch_associations(
    client: Any, 
    unique_sumstats: pd.DataFrame, 
    rsid: str,
    log: Log, 
    verbose: bool, 
    normalize_columns: bool = True
) -> pd.DataFrame:
    """Fetch associations from GWAS Catalog API for each variant.
    
Parameters
----------
client : GWASCatalogClient
    GWAS Catalog API client
unique_sumstats : pd.DataFrame
    DataFrame with unique variants
rsid : str
    Name of the rsID column
log : Log
    Logging object
verbose : bool
    Whether to print log messages
Returns
-------
pd.DataFrame
    DataFrame with all associations
"""
    association = pd.DataFrame()
    empty_variants = []
    
    for index, row in unique_sumstats.iterrows():
        rs_id = row[rsid]
        log.write(f"Getting associations from GWAS Catalog for {rs_id}...", verbose=verbose)
        
        try:
            associations_df = client.get_associations(rs_id=rs_id, get_all=True)
            
            if not isinstance(associations_df, pd.DataFrame) or len(associations_df) == 0:
                empty_variants.append(rs_id)
                continue
            
            # Add rsID column
            associations_df[rsid] = rs_id
            
            # Extract risk allele
            if 'snp_effect_allele' in associations_df.columns:
                associations_df['RA'] = associations_df['snp_effect_allele'].apply(_extract_risk_allele)
            
            # Normalize column names (skip if normalize_columns=False for GCV2 format)
            if normalize_columns:
                associations_df = _normalize_association_columns(associations_df)
            
            # Extract gene names (only if normalizing)
            if normalize_columns and 'mapped_genes' in associations_df.columns:
                associations_df['geneName'] = associations_df['mapped_genes'].apply(_extract_genes)
            
            association = pd.concat([association, associations_df], ignore_index=True)
            log.write("", show_time=False, verbose=verbose)
            
        except Exception as e:  # noqa: BLE001 — network query per variant: failure is logged and the variant skipped
            log.warning(f"Error fetching associations for {rs_id}: {str(e)}", verbose=verbose)
            empty_variants.append(rs_id)
    
    if empty_variants:
        log.write(f"No associations found for {len(empty_variants)} variants: {empty_variants[:10]}...", verbose=verbose)
    
    log.write(f"Retrieved {len(association)} associations from GWAS Catalog", verbose=verbose)
    return association


def _fetch_metadata(
    client: Any, 
    association: pd.DataFrame, 
    rsid: str,
    log: Log, 
    verbose: bool,
    fetch_traits: bool = True,
    fetch_studies: bool = True,
    fetch_variants: bool = True
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Fetch traits, studies, and variants metadata for each unique association.
    
Parameters
----------
client : GWASCatalogClient
    GWAS Catalog API client
association : pd.DataFrame
    DataFrame with associations
rsid : str
    Name of the rsID column
log : Log
    Logging object
verbose : bool
    Whether to print log messages
fetch_traits : bool, optional
    If True, fetch traits. Default: True
fetch_studies : bool, optional
    If True, fetch studies. Default: True
fetch_variants : bool, optional
    If True, fetch variants. Default: True
Returns
-------
Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]
    (traits, studies, variants) DataFrames
"""
    traits = pd.DataFrame()
    studies = pd.DataFrame()
    variants = pd.DataFrame()

    if len(association) == 0:
        return traits, studies, variants
    
    unique_associations = association.drop_duplicates(subset=["associationId"])
    
    # Build list of what to fetch for logging
    fetch_list = []
    if fetch_traits:
        fetch_list.append("traits")
    if fetch_studies:
        fetch_list.append("studies")
    if fetch_variants:
        fetch_list.append("variants")
    
    if fetch_list:
        log.write(f'Fetching metadata: {", ".join(fetch_list)}', verbose=verbose)
    
    for index, row in unique_associations.iterrows():
        association_id = row["associationId"]
        
        if fetch_traits or fetch_studies or fetch_variants:
            log.write(f'Getting metadata for associationId: {association_id}...', verbose=verbose)
        
        # Extract traits (if requested)
        if fetch_traits:
            trait_rows = _extract_traits(row, association_id)
            if trait_rows:
                traits = pd.concat([traits, pd.DataFrame(trait_rows)], ignore_index=True)
        
        # Extract study information (if requested)
        if fetch_studies:
            study_row = _extract_study(client, row, association_id, log, verbose)
            if study_row:
                studies = pd.concat([studies, pd.DataFrame([study_row])], ignore_index=True)
        
        # Extract variant information (if requested)
        if fetch_variants:
            variant_row = _extract_variant(client, row, association_id, rsid, log, verbose)
            if variant_row:
                variants = pd.concat([variants, pd.DataFrame([variant_row])], ignore_index=True)
    
    return traits, studies, variants


def _extract_traits(row: pd.Series, association_id: str) -> list:
    """Extract trait information from association row.
    
Parameters
----------
row : pd.Series
    Association row
association_id : str
    Association ID
Returns
-------
list
    List of trait dictionaries
"""
    efo_traits = _extract_scalar_value(row.get('efo_traits'))
    
    if not isinstance(efo_traits, list):
        return []
    
    trait_rows = []
    for trait_info in efo_traits:
        if isinstance(trait_info, dict):
            trait_row = {
                'associationId': association_id,
                'trait': trait_info.get('trait', trait_info.get('efo_trait', '')),
                'shortForm': trait_info.get('shortForm', trait_info.get('short_form', '')),
            }
            trait_rows.append(trait_row)
    
    return trait_rows


def _extract_study(client, row: pd.Series, association_id: str,
                   log: Log, verbose: bool) -> Optional[dict]:
    """Extract study information for an association.
    
Parameters
----------
client : GWASCatalogClient
    GWAS Catalog API client
row : pd.Series
    Association row
association_id : str
    Association ID
log : Log
    Logging object
verbose : bool
    Whether to print log messages
Returns
-------
Optional[dict]
    Study row dictionary or None
"""
    study_id = _extract_scalar_value(row.get('study_id') or row.get('accession_id'))
    
    if not _is_valid_value(study_id):
        return None
    
    try:
        study_data = client.get_studies(accession_id=str(study_id))
        
        if not isinstance(study_data, dict) or not study_data:
            return None
        
        # Handle cohort as list
        cohort = study_data.get('cohort', '')
        if isinstance(cohort, list):
            cohort = ', '.join(cohort) if cohort else ''
        
        return {
            'associationId': association_id,
            'accession_id': study_data.get('accession_id', study_id),
            'pubmed_id': study_data.get('pubmed_id', ''),
            'initialSampleSize': study_data.get('initial_sample_size', ''),
            'cohort': cohort,
        }
    except Exception as e:  # noqa: BLE001 — network query: failure is logged and None returned
        log.warning(f"Error fetching study for {study_id}: {str(e)}", verbose=verbose)
        return None


def _extract_variant(client, row: pd.Series, association_id: str, rsid: str,
                    log: Log, verbose: bool) -> Optional[dict]:
    """Extract variant information for an association.
    
Parameters
----------
client : GWASCatalogClient
    GWAS Catalog API client
row : pd.Series
    Association row
association_id : str
    Association ID
rsid : str
    Name of the rsID column
log : Log
    Logging object
verbose : bool
    Whether to print log messages
Returns
-------
Optional[dict]
    Variant row dictionary or None
"""
    rs_id_for_variant = _extract_scalar_value(row.get('variant_rsID') or row.get(rsid))
    
    if not _is_valid_value(rs_id_for_variant):
        return None
    
    try:
        variant_data = client.get_variants(rs_id=str(rs_id_for_variant))
        
        if not isinstance(variant_data, dict) or not variant_data:
            return None
        
        return {
            'associationId': association_id,
            'functionalClass': variant_data.get('functional_class', ''),
            'gene.geneName': row.get('geneName', ''),
        }
    except Exception as e:  # noqa: BLE001 — network query: failure is logged and None returned
        log.warning(f"Error fetching variant for {rs_id_for_variant}: {str(e)}", verbose=verbose)
        return None


def _extract_numeric_from_string(value: Any) -> Optional[float]:
    """Extract numeric value from string that may contain units and direction.
    
Parameters
----------
value : Any
    Value that might be a string like "0.0441029 unit increase" or
    "0.5526137 unit decrease" or a number
Returns
-------
Optional[float]
    Numeric value or None if extraction fails.
    For strings containing "decrease", the value is negated.
"""
    if pd.isna(value) or value is None:
        return None
    
    # If already numeric, return as is
    if isinstance(value, (int, float, np.number)):
        return float(value)
    
    # If string, try to extract number and direction
    if isinstance(value, str):
        import re
        # Match pattern: optional sign, digits, optional decimal point, digits
        match = re.search(r'([+-]?\d+\.?\d*)', value)
        if match:
            try:
                numeric_value = float(match.group(1))
                # Check for "decrease" keyword (case insensitive) to determine sign
                if 'decrease' in value.lower():
                    numeric_value = -abs(numeric_value)
                elif 'increase' in value.lower():
                    numeric_value = abs(numeric_value)
                return numeric_value
            except (ValueError, AttributeError):
                pass
    
    return None
