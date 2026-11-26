"""L3 analysis: fetch GWAS Catalog associations and their study/trait/variant metadata from the REST API."""

import pandas as pd
from typing import Tuple, Optional, Any

from gwaslab_agent.analysis.gwascatalog_effects import parse_catalog_effects
from gwaslab_agent.common.log import Log


# Legacy column mappings (for backward compatibility)
COLUMN_MAPPING = {
    'association_id': 'associationId',
    'p_value': 'pvalue',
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
    
    if "mapped_genes" in df:
        df["geneName"] = df["mapped_genes"].map(_extract_genes)
    return df


def get_associations_from_gwascatalog(sumstats: pd.DataFrame, 
                                     log: Optional[Log] = None, fetch_metadata: bool = True,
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
    from gwaslab_agent.reference.gwascatalog.client import GWASCatalogClient
    
    # Set individual flags based on fetch_metadata if not explicitly set
    if fetch_traits is None:
        fetch_traits = fetch_metadata
    if fetch_studies is None:
        fetch_studies = fetch_metadata
    if fetch_variants is None:
        fetch_variants = fetch_metadata
    
    client = GWASCatalogClient(log=log)
    
    # Get unique variants
    unique_sumstats = sumstats.dropna(subset=[rsid]).drop_duplicates(subset=[rsid])
    
    if len(unique_sumstats) == 0:
        log.write("No valid rsIDs found in sumstats")
        return (pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame())
    
    # Limit to 100 variants
    MAX_VARIANTS = 100
    if len(unique_sumstats) > MAX_VARIANTS:
        log.warning(f"Input contains {len(unique_sumstats)} unique variants. Limiting to first {MAX_VARIANTS} variants for API query.")
        unique_sumstats = unique_sumstats.head(MAX_VARIANTS)
    
    # Step 1: Get associations for each variant
    association = _fetch_associations(client, unique_sumstats, rsid, log, normalize_columns=normalize_columns)
    
    if len(association) == 0:
        log.write("No associations found")
        return (pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame())
    
    # Step 2: Get traits, studies, and variants for each unique association (if requested)
    if fetch_traits or fetch_studies or fetch_variants:
        metadata_input = association if normalize_columns else _normalize_association_columns(association)
        traits, studies, variants = _fetch_metadata(
            client, metadata_input, rsid, log,
            fetch_traits=fetch_traits, fetch_studies=fetch_studies, fetch_variants=fetch_variants,
        )
    else:
        log.write("Skipping metadata fetch (traits, studies, variants) as requested")
        traits = pd.DataFrame()
        studies = pd.DataFrame()
        variants = pd.DataFrame()
    
    return association, traits, studies, variants


def _fetch_associations(
    client: Any, 
    unique_sumstats: pd.DataFrame, 
    rsid: str,
    log: Log, 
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
Returns
-------
pd.DataFrame
    DataFrame with all associations
"""
    records = []
    empty_variants = []
    for rs_id in unique_sumstats[rsid]:
        log.write(f"Getting associations from GWAS Catalog for {rs_id}...")
        associations = client.get_associations(rs_id=rs_id, get_all=True)
        if associations.empty:
            empty_variants.append(rs_id)
            continue

        associations = associations.assign(**{rsid: rs_id})
        if "snp_effect_allele" in associations:
            associations["RA"] = associations["snp_effect_allele"].apply(_extract_risk_allele)
        if normalize_columns:
            associations = _normalize_association_columns(associations)
            if "beta" in associations:
                associations["betaNum"] = parse_catalog_effects(associations)["BETA"]
        records.append(associations)

    if empty_variants:
        log.write(f"No associations found for {len(empty_variants)} variants: {empty_variants[:10]}")
    association = pd.concat(records, ignore_index=True) if records else pd.DataFrame()
    log.write(f"Retrieved {len(association)} associations from GWAS Catalog")
    return association


def _fetch_metadata(
    client: Any, 
    association: pd.DataFrame, 
    rsid: str,
    log: Log, 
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
        log.write(f'Fetching metadata: {", ".join(fetch_list)}')
    
    for index, row in unique_associations.iterrows():
        association_id = row["associationId"]
        
        if fetch_traits or fetch_studies or fetch_variants:
            log.write(f'Getting metadata for associationId: {association_id}...')
        
        # Extract traits (if requested)
        if fetch_traits:
            trait_rows = _extract_traits(row, association_id)
            if trait_rows:
                traits = pd.concat([traits, pd.DataFrame(trait_rows)], ignore_index=True)
        
        # Extract study information (if requested)
        if fetch_studies:
            study_row = _extract_study(client, row, association_id, log)
            if study_row:
                studies = pd.concat([studies, pd.DataFrame([study_row])], ignore_index=True)
        
        # Extract variant information (if requested)
        if fetch_variants:
            variant_row = _extract_variant(client, row, association_id, rsid, log)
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
    efo_traits = row.get('efo_traits')
    
    if not isinstance(efo_traits, list):
        return []
    
    trait_rows = []
    for trait_info in efo_traits:
        if isinstance(trait_info, dict):
            trait_row = {
                'associationId': association_id,
                'trait': trait_info.get('trait', trait_info.get('efo_trait', '')),
                'shortForm': trait_info.get('efo_id', trait_info.get('shortForm', trait_info.get('short_form', ''))),
            }
            trait_rows.append(trait_row)
    
    return trait_rows


def _extract_study(client, row: pd.Series, association_id: str,
                   log: Log) -> Optional[dict]:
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
        log.warning(f"Error fetching study for {study_id}: {str(e)}")
        return None


def _extract_variant(client, row: pd.Series, association_id: str, rsid: str,
                    log: Log) -> Optional[dict]:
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
        log.warning(f"Error fetching variant for {rs_id_for_variant}: {str(e)}")
        return None
