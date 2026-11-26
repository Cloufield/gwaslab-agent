"""L2 qc: flip statistics (BETA, Z, OR, EAF, ...) of variants whose alleles were swapped or complemented."""

import numpy as np
import pandas as pd

from gwaslab_agent.schema.status import is_status, write_status
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.headers import flip_plan, get as get_header, study_suffix


from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.algorithm.allele.complement import reverse_complement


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
            if col < src:  # Read both columns before changing either one.
                log.write(f" -Swapping column: {col} <=> {src}...")
                swapped = (
                    (col, sumstats.loc[matched_index, src].to_numpy(copy=True)),
                    (src, sumstats.loc[matched_index, col].to_numpy(copy=True)),
                )
                for target, values in swapped:
                    column = sumstats[target]
                    if isinstance(column.dtype, pd.CategoricalDtype):
                        # A GSF round-trip can restore EA and NEA with different categories.
                        incoming = pd.Index(pd.unique(values)).dropna()
                        missing = incoming.difference(column.cat.categories, sort=False)
                        if len(missing):
                            sumstats[target] = column.cat.add_categories(missing)
                    sumstats.loc[matched_index, target] = values
            continue
        if not swap_alleles and get_header(col).name == "DAF":
            # The reference frequency is tied to the unchanged allele label.
            old_eaf = old.get("EAF" + study_suffix(col), np.nan)
            sumstats.loc[matched_index, col] = old[col] + ((1 - old_eaf) - old_eaf)
            log.write(f" -Updating {col} for the change in EAF...")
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
    
    def _is(**conditions):
        return is_status(sumstats[status], **conditions)

    not_by_af = ~_is(source="panel_af")
    ###################get reverse complementary####################
    # NEA matches REF after reverse complement (align rc or rc_flip)
    matched_index = _is(align=["rc", "rc_flip"])
    rc_only = _is(align="rc")
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(" -Converting alleles to reverse complement for variants with align rc or rc_flip")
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
            write_status(sumstats, rc_only, resets=False, align="match", fixed="rc")
            log.write(" -Changed the status for flipped variants: align rc -> match (fixed rc)")
        if_stats_flipped = True
    
    ###################flip ref####################
    # EA matches REF (align flip, by the reference genome), or after reverse complement (rc_flip)
    matched_index = (_is(align="flip") & not_by_af) | _is(align="rc_flip")
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f" -Flipping allele-specific stats for variants with align flip or rc_flip: ALT->EA , REF->NEA ...") 
        log.write(f" -Flipping {matched_count:,} variants...") 
        
        flip_stats(sumstats, matched_index, log)
        
        #change status    
        log.write(" -Changed the status for flipped variants: align flip/rc_flip -> match (fixed swapped)") 
        rc_flip = _is(align="rc_flip")
        write_status(sumstats, matched_index, resets=False, align="match", fixed="swapped")
        write_status(sumstats, rc_flip, fixed="rc")
        if_stats_flipped = True
        
    ###################flip ref for undistingushable indels####################
    # indels whose orientation the panel allele frequency says is flipped
    matched_index = (_is(source="panel_af", align="flip")
                     & (_is(allele=["insertion", "deletion", "indel"]) | _is(allele="snp", fixed="normalized")))
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f" -Flipping allele-specific stats for indels flipped by panel allele frequency: ALT->EA , REF->NEA...") 
        log.write(f" -Flipping {matched_count:,} variants...") 
        
        flip_stats(sumstats, matched_index, log)
        
        #change status    
        log.write(" -Changed the status for flipped variants: align flip -> match (fixed swapped)") 
        write_status(sumstats, matched_index, resets=False, align="match", fixed="swapped")
        if_stats_flipped = True
    
    ###################flip statistics for reverse strand panlindromic variants####################
    # palindromic SNPs on the reverse strand, not flipped yet
    matched_index = (_is(align="match") & ~_is(source="panel_af") & _is(strand=["reverse", "assumed_reverse"])
                     & ~_is(fixed="strand_flipped"))
    matched_count = matched_index.sum()
    if matched_count > 0:
        log.write(f" -Flipping allele-specific stats for palindromic SNPs on the reverse strand: (-)strand <=> (+)strand...") 
        log.write(f" -Flipping {matched_count:,} variants...") 

        flip_stats(sumstats, matched_index, log, swap_alleles=False)
        
        #change status    
        log.write(" -Changed the status for flipped variants: fixed strand_flipped") 
        write_status(sumstats, matched_index, fixed="strand_flipped")
        if_stats_flipped = True

    if not if_stats_flipped:
        log.write(" -No statistics have been changed.")
    
    return sumstats
