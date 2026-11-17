"""L2 qc: flip statistics (BETA, Z, OR, EAF, ...) of variants whose alleles were swapped or complemented."""

from typing import List, Optional
import pandas as pd

from gwaslab.schema.status import vchange_status, status_match
from gwaslab.common.log import Log
from gwaslab.common.version import _get_version
from gwaslab.common.decorators import with_logging


from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.qc.fix_helpers import _has_columns


###############################################################################################################
# 20220426
def get_reverse_complementary_allele(a: str) -> str:
    from gwaslab.algorithm.allele.complement import reverse_complement
    return reverse_complement(a)

def flip_direction(series: pd.Series) -> pd.Series:
    """Flip direction string by swapping '+' and '-' characters (vectorized).
    
    Converts '+' to '-' and '-' to '+', while preserving '?' and other characters.
    This is used to flip the direction of effect when alleles are swapped.
    
Parameters
----------
series : pd.Series
    Series of direction strings to flip (e.g., "++-?", "+-+", etc.)
Returns
-------
pd.Series
    Series with flipped direction strings (e.g., "--+?", "-+-", etc.)
"""
    # Use vectorized string operations with translate for maximum performance
    # Create translation table once and apply to all values
    translation_table = str.maketrans("+-", "-+")
    return categorical_safe_str(series).apply(lambda x: x.translate(translation_table) if pd.notna(x) else x)

def flip_by_swap(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool) -> pd.DataFrame:
    """Swap NEA and EA columns for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    if ("NEA" in sumstats.columns) and ("EA" in sumstats.columns):
        log.write(" -Swapping column: NEA <=> EA...", verbose=verbose) 
        # Efficient swap using values to avoid index alignment issues
        sumstats.loc[matched_index, ['NEA', 'EA']] = sumstats.loc[matched_index, ['EA', 'NEA']].values
    return sumstats

def flip_by_inverse(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool, cols: Optional[List[str]] = None, factor: float = 1) -> pd.DataFrame:
    """Flip ratio statistics (OR, HR) by taking inverse (1/x) for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    # Cache column checks
    has_or = "OR" in sumstats.columns
    has_or_95l = "OR_95L" in sumstats.columns
    has_or_95u = "OR_95U" in sumstats.columns
    has_hr = "HR" in sumstats.columns
    has_hr_95l = "HR_95L" in sumstats.columns
    has_hr_95u = "HR_95U" in sumstats.columns
    
    if has_or:
        log.write(" -Flipping column: OR = 1 / OR...", verbose=verbose) 
        sumstats.loc[matched_index, "OR"] = factor / sumstats.loc[matched_index, "OR"].values
    
    if has_or_95l and has_or_95u:
        log.write(" -Flipping column: OR_95U = 1 / OR_95L...", verbose=verbose)
        log.write(" -Flipping column: OR_95L = 1 / OR_95U...", verbose=verbose)
        original_or_95l = sumstats.loc[matched_index, "OR_95L"].values
        original_or_95u = sumstats.loc[matched_index, "OR_95U"].values
        sumstats.loc[matched_index, "OR_95U"] = factor / original_or_95l
        sumstats.loc[matched_index, "OR_95L"] = factor / original_or_95u
    elif has_or_95l:
        log.write(" -Flipping column: OR_95U = 1 / OR_95L...", verbose=verbose)
        sumstats.loc[matched_index, "OR_95U"] = factor / sumstats.loc[matched_index, "OR_95L"].values
    elif has_or_95u:
        log.write(" -Flipping column: OR_95L = 1 / OR_95U...", verbose=verbose)
        sumstats.loc[matched_index, "OR_95L"] = factor / sumstats.loc[matched_index, "OR_95U"].values
    
    if has_hr:
        log.write(" -Flipping column: HR = 1 / HR...", verbose=verbose) 
        sumstats.loc[matched_index, "HR"] = factor / sumstats.loc[matched_index, "HR"].values
    
    if has_hr_95l and has_hr_95u:
        log.write(" -Flipping column: HR_95U = 1 / HR_95L...", verbose=verbose)
        log.write(" -Flipping column: HR_95L = 1 / HR_95U...", verbose=verbose)
        original_hr_95l = sumstats.loc[matched_index, "HR_95L"].values
        original_hr_95u = sumstats.loc[matched_index, "HR_95U"].values
        sumstats.loc[matched_index, "HR_95U"] = factor / original_hr_95l
        sumstats.loc[matched_index, "HR_95L"] = factor / original_hr_95u
    elif has_hr_95l:
        log.write(" -Flipping column: HR_95U = 1 / HR_95L...", verbose=verbose)
        sumstats.loc[matched_index, "HR_95U"] = factor / sumstats.loc[matched_index, "HR_95L"].values
    elif has_hr_95u:
        log.write(" -Flipping column: HR_95L = 1 / HR_95U...", verbose=verbose)
        sumstats.loc[matched_index, "HR_95L"] = factor / sumstats.loc[matched_index, "HR_95U"].values
    
    return sumstats

def flip_by_subtract(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool, cols: Optional[List[str]] = None, factor: float = 1) -> pd.DataFrame:
    """Flip frequency statistics (EAF) by subtracting from factor (1 - EAF) for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    if "EAF" in sumstats.columns:
        log.write(" -Flipping column: EAF = 1 - EAF...", verbose=verbose) 
        sumstats.loc[matched_index, "EAF"] = factor - sumstats.loc[matched_index, "EAF"].values
    return sumstats

def flip_by_sign(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, verbose: bool, cols: Optional[List[str]] = None) -> pd.DataFrame:
    """Flip sign of effect size statistics (BETA, Z, T) and swap confidence intervals for matched variants.
"""
    # Early exit if no matches
    if not matched_index.any():
        return sumstats
    
    # Cache column checks
    has_beta = "BETA" in sumstats.columns
    has_beta_95l = "BETA_95L" in sumstats.columns
    has_beta_95u = "BETA_95U" in sumstats.columns
    has_z = "Z" in sumstats.columns
    has_t = "T" in sumstats.columns
    has_direction = "DIRECTION" in sumstats.columns
    
    if has_beta:
        log.write(" -Flipping column: BETA = - BETA...", verbose=verbose) 
        sumstats.loc[matched_index, "BETA"] = -sumstats.loc[matched_index, "BETA"].values
    
    if has_beta_95l:
        log.write(" -Flipping column: BETA_95U = - BETA_95L...", verbose=verbose) 
        sumstats.loc[matched_index, "BETA_95U"] = -sumstats.loc[matched_index, "BETA_95L"].values
    
    if has_beta_95u:
        log.write(" -Flipping column: BETA_95L = - BETA_95U...", verbose=verbose) 
        sumstats.loc[matched_index, "BETA_95L"] = -sumstats.loc[matched_index, "BETA_95U"].values
    
    if has_z:
        log.write(" -Flipping column: Z = - Z...", verbose=verbose) 
        sumstats.loc[matched_index, "Z"] = -sumstats.loc[matched_index, "Z"].values
    
    if has_t:
        log.write(" -Flipping column: T = - T...", verbose=verbose) 
        # Bug fix: was assigning to "Z" instead of "T"
        sumstats.loc[matched_index, "T"] = -sumstats.loc[matched_index, "T"].values
    
    if has_direction:
        log.write(" -Flipping column: DIRECTION +-?0 <=> -+?0 ...", verbose=verbose) 
        # Use vectorized flip_direction function
        sumstats.loc[matched_index, "DIRECTION"] = flip_direction(sumstats.loc[matched_index, "DIRECTION"])
    
    return sumstats

@with_logging(
    start_to_msg="adjust statistics based on STATUS code",
    finished_msg="adjusting statistics based on STATUS code",
)
def flip_allele_stats(sumstats: pd.DataFrame, *, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Flip alleles and allele-specific statistics as recorded in STATUS.

    Run after checking alleles against a reference. Handles reverse complements of SNPs,
    swapped REF/ALT, standardized indels and palindromic SNPs on the reverse strand: EA/NEA
    are swapped and BETA, Z, T, DIRECTION, EAF, OR and HR (with confidence intervals) are
    adjusted, then STATUS records the flip.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with a STATUS column.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with flipped alleles and statistics.
"""
    if not _has_columns(sumstats, ["STATUS"], function=".flip_allele_stats()", log=log, verbose=verbose):
        return sumstats
    sumstats = sumstats.copy(deep=False)  # alleles, statistics and STATUS are written in place below
    status = "STATUS"

    # Cache column checks for performance
    has_nea_ea = ("NEA" in sumstats.columns) and ("EA" in sumstats.columns)
    
    if_stats_flipped = False
    
    ###################get reverse complementary####################
    # Use status_match for integer status codes (digit 6, values 4 or 5)
    matched_index = status_match(sumstats[status], 6, [4, 5])
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.log_operation_start("convert alleles to reverse complement for SNPs with status xxxxx[45]x", version=_get_version(), verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 
        if has_nea_ea:
            log.log_operation("Converting to reverse complement: EA and NEA", verbose=verbose) 
            # Vectorized reverse complement conversion
            matched_subset = sumstats.loc[matched_index, ['NEA', 'EA']]
            reverse_complement_nea = matched_subset['NEA'].apply(get_reverse_complementary_allele)
            reverse_complement_ea = matched_subset['EA'].apply(get_reverse_complementary_allele)
            
            # Convert to strings once to avoid categorical dtype conflicts when assigning
            reverse_complement_nea = categorical_safe_str(reverse_complement_nea)
            reverse_complement_ea = categorical_safe_str(reverse_complement_ea)

            # Extend categories from index metadata (avoid full-column string materialization)
            if isinstance(sumstats['EA'].dtype, pd.CategoricalDtype):
                existing_cats = set(sumstats['EA'].cat.categories) | set(sumstats['NEA'].cat.categories)
            else:
                existing_cats = set(sumstats['EA'].dropna().unique()) | set(sumstats['NEA'].dropna().unique())

            categories = (
                existing_cats
                | set(reverse_complement_nea.unique())
                | set(reverse_complement_ea.unique())
            )
            categories = {c for c in categories if pd.notna(c) and c not in ('nan', '<NA>', 'None')}

            for col in ('EA', 'NEA'):
                if isinstance(sumstats[col].dtype, pd.CategoricalDtype):
                    new_cats = [c for c in categories if c not in sumstats[col].cat.categories]
                    if new_cats:
                        sumstats[col] = sumstats[col].cat.add_categories(new_cats)
                else:
                    sumstats[col] = pd.Categorical(sumstats[col], categories=sorted(categories))

            sumstats.loc[matched_index, 'NEA'] = reverse_complement_nea
            sumstats.loc[matched_index, 'EA'] = reverse_complement_ea
            sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 6, "4", "2")
            log.write(" -Changed the status for flipped variants : xxxxx4x -> xxxxx2x", verbose=verbose)
        if_stats_flipped = True
    
    ###################flip ref####################
    # digit 6 in [3,5]
    matched_index = status_match(sumstats[status], 6, [3, 5])
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f"Start to flip allele-specific stats for SNPs with status xxxxx[35]x: ALT->EA , REF->NEA ...{_get_version()}", verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 
        
        flip_by_swap(sumstats, matched_index, log, verbose)
        flip_by_sign(sumstats, matched_index, log, verbose, cols=None)
        flip_by_subtract(sumstats, matched_index, log, verbose, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, verbose, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants : xxxxx[35]x -> xxxxx[12]x", verbose=verbose) 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 6, "35", "12")
        if_stats_flipped = True
        
    ###################flip ref for undistingushable indels####################
    # Pattern: xxxx[123][67]6 means digit 5 in [1,2,3] AND digit 6 in [6,7] AND digit 7 = 6
    # Use status_match to ensure all conditions are met (more reliable than regex pattern)
    digit_5_match = status_match(sumstats[status], 5, [1, 2, 3])
    digit_6_match = status_match(sumstats[status], 6, [6, 7])
    digit_7_match = status_match(sumstats[status], 7, [6])
    matched_index = digit_5_match & digit_6_match & digit_7_match
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f"Start to flip allele-specific stats for standardized indels with status xxxx[123][67][6]: ALT->EA , REF->NEA...{_get_version()}", verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 
        
        flip_by_swap(sumstats, matched_index, log, verbose)
        flip_by_sign(sumstats, matched_index, log, verbose, cols=None)
        flip_by_subtract(sumstats, matched_index, log, verbose, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, verbose, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants xxxx[123][67]6 -> xxxx[123][67]4", verbose=verbose) 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "6", "4")
        if_stats_flipped = True
    
    ###################flip statistics for reverse strand panlindromic variants####################
    # Pattern: xxxxx[012]5 means digit 6 in [0,1,2] AND digit 7 = 5
    # Use status_match to ensure both conditions are met (more reliable than regex pattern with literal digits)
    digit_6_match = status_match(sumstats[status], 6, [0, 1, 2])
    digit_7_match = status_match(sumstats[status], 7, [5])
    matched_index = digit_6_match & digit_7_match
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f"Start to flip allele-specific stats for palindromic SNPs with status xxxxx[12]5: (-)strand <=> (+)strand...{_get_version()}", verbose=verbose) 
        log.write(f" -Flipping {matched_count:,} variants...", verbose=verbose) 

        flip_by_sign(sumstats, matched_index, log, verbose, cols=None)
        flip_by_subtract(sumstats, matched_index, log, verbose, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, verbose, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants:  xxxxx[012]5: ->  xxxxx[012]2", verbose=verbose) 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "5", "2")
        if_stats_flipped = True

    if not if_stats_flipped:
        log.write(" -No statistics have been changed.", verbose=verbose)
    
    return sumstats
