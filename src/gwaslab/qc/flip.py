"""L2 qc: flip statistics (BETA, Z, OR, EAF, ...) of variants whose alleles were swapped or complemented."""

import numpy as np
import pandas as pd

from gwaslab.schema.status import shadow_set, status_match, vchange_status
from gwaslab.common.log import Log
from gwaslab.schema.headers import flip_plan, get as get_header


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

#: Ops of ``schema/headers.flip_plan`` and how each turns the old value into the new one.
FLIP_OPS = {
    "negate": (lambda v: -v, "- {src}"),
    "invert": (lambda v: 1 / v, "1 / {src}"),
    "complement": (lambda v: 1 - v, "1 - {src}"),
    "reverse": (lambda v: flip_direction(pd.Series(v)).to_numpy(), "{src} with +/- exchanged"),
    "unknown": (lambda v: np.nan, "NA (the opposite bound is absent)"),
}


def flip_stats(sumstats: pd.DataFrame, matched_index: pd.Series, log: Log, *, swap_alleles: bool = True) -> pd.DataFrame:
    """Apply the allele flip of ``schema/headers.flip_plan`` to the matched variants, in place.

    Every source value is read before any column is written, so bounds swap correctly.
    ``swap_alleles=False`` keeps EA and NEA (palindromic SNPs on the reverse strand: the
    statistics flip, the allele labels stay).
    """
    if not matched_index.any():
        return sumstats
    plan = [p for p in flip_plan(sumstats.columns)
            if swap_alleles or get_header(p[0]).group != "allele"]
    old = {src or col: sumstats.loc[matched_index, src or col].to_numpy(copy=True)
           for col, op, src in plan if op not in ("swap", "unknown")}
    for col, op, src in plan:
        if op == "swap":
            if col < src:  # each pair once, both columns together (categoricals keep their categories)
                log.write(f" -Swapping column: {col} <=> {src}...")
                sumstats.loc[matched_index, [col, src]] = sumstats.loc[matched_index, [src, col]].values
            continue
        func, text = FLIP_OPS[op]
        log.write(f" -Flipping column: {col} = {text.format(src=src or col)}...")
        sumstats.loc[matched_index, col] = func(old.get(src or col))
    return sumstats

def flip_allele_stats(sumstats: pd.DataFrame, *, log: Log) -> pd.DataFrame:
    """Flip alleles and allele-specific statistics as recorded in STATUS.

    Run after checking alleles against a reference. Handles reverse complements of SNPs,
    swapped REF/ALT, standardized indels and palindromic SNPs on the reverse strand: EA/NEA
    are swapped and every allele-dependent column is flipped as ``schema/headers.flip_plan``
    says (frequencies, counts, effects and their bounds), then STATUS records the flip.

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
            shadow_set(sumstats, matched_index, resets=False, align="match", fixed="rc")
            log.write(" -Changed the status for flipped variants : xxxxx4x -> xxxxx2x")
        if_stats_flipped = True
    
    ###################flip ref####################
    # digit 6 in [3,5]
    matched_index = status_match(sumstats[status], 6, [3, 5])
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f" -Flipping allele-specific stats for SNPs with status xxxxx[35]x: ALT->EA , REF->NEA ...") 
        log.write(f" -Flipping {matched_count:,} variants...") 
        
        flip_stats(sumstats, matched_index, log)
        
        #change status    
        log.write(" -Changed the status for flipped variants : xxxxx[35]x -> xxxxx[12]x") 
        rc_flip = status_match(sumstats[status], 6, [5]) & matched_index
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 6, "35", "12")
        shadow_set(sumstats, matched_index, resets=False, align="match", fixed="swapped")
        shadow_set(sumstats, rc_flip, fixed="rc")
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
        
        flip_stats(sumstats, matched_index, log)
        
        #change status    
        log.write(" -Changed the status for flipped variants xxxx[123][67]6 -> xxxx[123][67]4") 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "6", "4")
        shadow_set(sumstats, matched_index, resets=False, align="match", fixed="swapped")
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

        flip_stats(sumstats, matched_index, log, swap_alleles=False)
        
        #change status    
        log.write(" -Changed the status for flipped variants:  xxxxx[012]5: ->  xxxxx[012]2") 
        sumstats.loc[matched_index, status] = vchange_status(sumstats.loc[matched_index, status], 7, "5", "2")
        shadow_set(sumstats, matched_index, fixed="strand_flipped")
        if_stats_flipped = True

    if not if_stats_flipped:
        log.write(" -No statistics have been changed.")
    
    return sumstats
