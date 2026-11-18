"""L2 qc: flip statistics (BETA, Z, OR, EAF, ...) of variants whose alleles were swapped or complemented."""

from typing import List, Optional
import pandas as pd

from gwaslab.schema.status import vchange_status, status_match
from gwaslab.common.log import Log


from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.algorithm.allele.complement import reverse_complement


###############################################################################################################
# 20220426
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

#: Allele-dependent columns and how a swap of EA and NEA changes them. Until the
#: ``schema/headers`` registry derives these from kinds (ARCHITECTURE.md §8 step 19),
#: every allele-dependent reserved column must be listed here.
NEGATE_COLUMNS = ("BETA", "Z", "T", "BETA_RANDOM", "Z_RANDOM")
COMPLEMENT_COLUMNS = ("EAF", "EAF_CASE", "EAF_CONTROL", "NEAF", "NEAF_CASE", "NEAF_CONTROL")
INVERT_COLUMNS = ("OR", "HR")
#: (lower, upper) bounds that follow an estimate: under negate or invert they swap.
NEGATE_BOUNDS = (("BETA_95L", "BETA_95U"),)
INVERT_BOUNDS = (("OR_95L", "OR_95U"), ("HR_95L", "HR_95U"))
#: Allele counts exchanged as a whole wherever frequencies are complemented.
COUNT_PAIRS = (("NEAC", "EAC"),)


def _flip_bounds(sumstats: pd.DataFrame, matched_index: pd.Series, lower: str, upper: str, op, symbol: str, log: Log) -> None:
    """New lower = op(old upper), new upper = op(old lower); both read before either is written."""
    has_lower, has_upper = lower in sumstats.columns, upper in sumstats.columns
    old_lower = sumstats.loc[matched_index, lower].to_numpy(copy=True) if has_lower else None
    old_upper = sumstats.loc[matched_index, upper].to_numpy(copy=True) if has_upper else None
    if has_lower:
        log.write(f" -Flipping column: {upper} = {symbol}{lower}...")
        sumstats.loc[matched_index, upper] = op(old_lower)
    if has_upper:
        log.write(f" -Flipping column: {lower} = {symbol}{upper}...")
        sumstats.loc[matched_index, lower] = op(old_upper)


def _swap_pair(sumstats: pd.DataFrame, matched_index: pd.Series, a: str, b: str, log: Log) -> None:
    if a in sumstats.columns and b in sumstats.columns:
        log.write(f" -Swapping column: {a} <=> {b}...")
        # values avoid index alignment
        sumstats.loc[matched_index, [a, b]] = sumstats.loc[matched_index, [b, a]].values


def flip_by_swap(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log) -> pd.DataFrame:
    """Swap NEA and EA columns for matched variants.
"""
    if not matched_index.any():
        return sumstats
    _swap_pair(sumstats, matched_index, "NEA", "EA", log)
    return sumstats

def flip_by_inverse(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, cols: Optional[List[str]] = None, factor: float = 1) -> pd.DataFrame:
    """Flip ratio statistics (OR, HR) by taking inverse (1/x), and swap their bounds, for matched variants.
"""
    if not matched_index.any():
        return sumstats
    for col in INVERT_COLUMNS:
        if col in sumstats.columns:
            log.write(f" -Flipping column: {col} = 1 / {col}...")
            sumstats.loc[matched_index, col] = factor / sumstats.loc[matched_index, col].values
    for lower, upper in INVERT_BOUNDS:
        _flip_bounds(sumstats, matched_index, lower, upper, lambda v: factor / v, "1 / ", log)
    return sumstats

def flip_by_subtract(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, cols: Optional[List[str]] = None, factor: float = 1) -> pd.DataFrame:
    """Flip allele frequencies (EAF, EAF_CASE, NEAF, ...) by subtracting from factor (1 - x), and swap EAC <=> NEAC, for matched variants.
"""
    if not matched_index.any():
        return sumstats
    for col in COMPLEMENT_COLUMNS:
        if col in sumstats.columns:
            log.write(f" -Flipping column: {col} = 1 - {col}...")
            sumstats.loc[matched_index, col] = factor - sumstats.loc[matched_index, col].values
    for a, b in COUNT_PAIRS:
        _swap_pair(sumstats, matched_index, a, b, log)
    return sumstats

def flip_by_sign(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, cols: Optional[List[str]] = None) -> pd.DataFrame:
    """Flip sign of effect size statistics (BETA, Z, T, random effects), swap their bounds and flip DIRECTION, for matched variants.
"""
    if not matched_index.any():
        return sumstats
    for col in NEGATE_COLUMNS:
        if col in sumstats.columns:
            log.write(f" -Flipping column: {col} = - {col}...")
            sumstats.loc[matched_index, col] = -sumstats.loc[matched_index, col].values
    for lower, upper in NEGATE_BOUNDS:
        _flip_bounds(sumstats, matched_index, lower, upper, lambda v: -v, "- ", log)
    if "DIRECTION" in sumstats.columns:
        log.write(" -Flipping column: DIRECTION +-?0 <=> -+?0 ...")
        sumstats.loc[matched_index, "DIRECTION"] = flip_direction(sumstats.loc[matched_index, "DIRECTION"])
    return sumstats

def flip_allele_stats(sumstats: pd.DataFrame, *, log: Log) -> pd.DataFrame:
    """Flip alleles and allele-specific statistics as recorded in STATUS.

    Run after checking alleles against a reference. Handles reverse complements of SNPs,
    swapped REF/ALT, standardized indels and palindromic SNPs on the reverse strand: EA/NEA
    are swapped and the allele-dependent statistics in this module's column tables are
    adjusted (frequencies, counts, effects and their bounds), then STATUS records the flip.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with a STATUS column.
log : Log
    Logger.

Returns
-------
pd.DataFrame
    A new table with flipped alleles and statistics.
"""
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
        log.write(" -Converting alleles to reverse complement for SNPs with status xxxxx[45]x")
        log.write(f" -Flipping {matched_count:,} variants...") 
        if has_nea_ea:
            log.write(" -Converting to reverse complement: EA and NEA") 
            # Vectorized reverse complement conversion
            matched_subset = sumstats.loc[matched_index, ['NEA', 'EA']]
            reverse_complement_nea = matched_subset['NEA'].apply(reverse_complement)
            reverse_complement_ea = matched_subset['EA'].apply(reverse_complement)
            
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
            log.write(" -Changed the status for flipped variants : xxxxx4x -> xxxxx2x")
        if_stats_flipped = True
    
    ###################flip ref####################
    # digit 6 in [3,5]
    matched_index = status_match(sumstats[status], 6, [3, 5])
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f" -Flipping allele-specific stats for SNPs with status xxxxx[35]x: ALT->EA , REF->NEA ...") 
        log.write(f" -Flipping {matched_count:,} variants...") 
        
        flip_by_swap(sumstats, matched_index, log)
        flip_by_sign(sumstats, matched_index, log, cols=None)
        flip_by_subtract(sumstats, matched_index, log, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants : xxxxx[35]x -> xxxxx[12]x") 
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
        log.write(f" -Flipping allele-specific stats for standardized indels with status xxxx[123][67][6]: ALT->EA , REF->NEA...") 
        log.write(f" -Flipping {matched_count:,} variants...") 
        
        flip_by_swap(sumstats, matched_index, log)
        flip_by_sign(sumstats, matched_index, log, cols=None)
        flip_by_subtract(sumstats, matched_index, log, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants xxxx[123][67]6 -> xxxx[123][67]4") 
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
        log.write(f" -Flipping allele-specific stats for palindromic SNPs with status xxxxx[12]5: (-)strand <=> (+)strand...") 
        log.write(f" -Flipping {matched_count:,} variants...") 

        flip_by_sign(sumstats, matched_index, log, cols=None)
        flip_by_subtract(sumstats, matched_index, log, cols=None, factor=1)
        flip_by_inverse(sumstats, matched_index, log, cols=None, factor=1)
        
        #change status    
        log.write(" -Changed the status for flipped variants:  xxxxx[012]5: ->  xxxxx[012]2") 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "5", "2")
        if_stats_flipped = True

    if not if_stats_flipped:
        log.write(" -No statistics have been changed.")
    
    return sumstats
