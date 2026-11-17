"""L2 harmonize: shared helpers: STATUS digit extraction, indel AF-swap digit, rsID overwrite rules, allele complements.

rsID -> CHR:POS: ``harmonize/rsid_to_chrpos``; reference-sequence check: ``harmonize/check_ref``.
"""

from typing import TYPE_CHECKING
import pandas as pd
import numpy as np
from gwaslab.common.log import Log

if TYPE_CHECKING:
    pass
from gwaslab.schema.dtypes import categorical_safe_str


### CONSTANTS AND MAPPINGS ###
# Epsilon for floating point precision in frequency comparisons
# Used to handle floating point precision issues when comparing MAF values at threshold
FREQ_COMPARISON_EPSILON = 1e-6

# Temporary column: ALT AF of the allele-swapped VCF record (REF=EA, ALT=NEA).
# Filled only during infer_strand when both records exist; dropped before return.
INDEL_SWAPPED_AF_COL = "_INDEL_SWAPPED_AF"


def _indel_digit7_from_two_records_vec(
    af_direct: np.ndarray,
    af_swapped: np.ndarray,
    eaf: np.ndarray,
    daf_tolerance: float,
    ref_maf_threshold: float,
) -> np.ndarray:
    """STATUS digit 7 when both a direct and a swapped-allele VCF record exist.

    Independent DAFs (not 1-AF of the other record). Tie keeps alleles (3).
    Returns 3 (direct), 6 (rewrite to swapped record), 7 (DAF too large), or 8 (both fail MAF).
    """
    af_direct = np.asarray(af_direct, dtype=float)
    af_swapped = np.asarray(af_swapped, dtype=float)
    eaf = np.asarray(eaf, dtype=float)
    ok_direct = np.minimum(af_direct, 1.0 - af_direct) <= ref_maf_threshold + FREQ_COMPARISON_EPSILON
    ok_swapped = np.minimum(af_swapped, 1.0 - af_swapped) <= ref_maf_threshold + FREQ_COMPARISON_EPSILON
    daf_direct = np.where(ok_direct, np.abs(af_direct - eaf), np.inf)
    daf_swapped = np.where(ok_swapped, np.abs(af_swapped - (1.0 - eaf)), np.inf)
    both_fail_maf = ~ok_direct & ~ok_swapped
    direct_wins_or_tie = daf_direct <= daf_swapped
    best = np.where(direct_wins_or_tie, daf_direct, daf_swapped)
    digit = np.where(
        both_fail_maf,
        8,
        np.where(
            best >= daf_tolerance,
            7,
            np.where(direct_wins_or_tie, 3, 6),
        ),
    )
    return digit.astype(np.int64)


### HELPER FUNCTIONS FOR STATUS OPTIMIZATION ###
def _extract_status_digit(status_series: pd.Series, digit: int) -> pd.Series:
    """Extract a specific digit from status codes (optimized version).

Parameters
----------
status_series : pd.Series
    Series of status codes (7-digit integers)
digit : int
    Digit position (1-indexed from left: 1=leftmost, 7=rightmost)
Returns
-------
pd.Series
    Series of extracted digits (0-9)
"""
    status_int = status_series.astype('int64')
    # For 7-digit number: digit 7 (rightmost) = status_int % 10
    #                    digit 6 = (status_int // 10) % 10
    #                    digit 5 = (status_int // 100) % 10
    #                    digit 4 = (status_int // 1000) % 10
    power = 10 ** (7 - digit)
    return (status_int // power) % 10


def _rsid_assignment_eligible(status_series: pd.Series) -> pd.Series:
    """STATUS rows eligible for rsID assignment: digit 4 = 0, digit 5 in 0–4."""
    digit_4 = _extract_status_digit(status_series, 4)
    digit_5 = _extract_status_digit(status_series, 5)
    return (digit_4 == 0) & (digit_5.isin([0, 1, 2, 3, 4]))


def _rsid_invalid_mask(rsid_series: pd.Series) -> pd.Series:
    """True where rsID is missing or not ``rs[0-9]+`` (NA counts as invalid)."""
    return ~rsid_series.astype("string").str.match(r"^rs[0-9]+$", na=False)


def _prepare_rsid_overwrite(
    sumstats: pd.DataFrame,
    *,
    overwrite: str = "empty",
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Apply overwrite once to existing rsIDs before TSV/VCF fill-empty cascade.

    Eligible rows use STATUS digit 4 = 0 and digit 5 in 0–4. ``overwrite``
    decides which of those existing rsIDs may be replaced:

    - ``"empty"``: leave existing values; later steps fill NA only
    - ``"invalid"``: clear non-``rs[0-9]+`` values (including NA) on eligible rows
    - ``"all"``: clear all eligible rsIDs
    """
    rsid, status = "rsID", "STATUS"
    sumstats = sumstats.copy(deep=False)  # rsID is written below
    if rsid not in sumstats.columns:
        sumstats[rsid] = pd.Series(pd.NA, index=sumstats.index, dtype="string")
    else:
        sumstats[rsid] = sumstats[rsid].astype("string")

    if status not in sumstats.columns:
        log.write(" -STATUS column not found; skip rsID overwrite preparation...", verbose=verbose)
        return sumstats

    eligible = _rsid_assignment_eligible(sumstats[status])
    if overwrite == "empty":
        log.write(" -rsID overwrite mode: empty (fill missing eligible rsIDs only)...", verbose=verbose)
    elif overwrite == "invalid":
        clear_mask = eligible & _rsid_invalid_mask(sumstats[rsid])
        n_clear = int(clear_mask.sum())
        sumstats.loc[clear_mask, rsid] = pd.NA
        log.write(
            " -rsID overwrite mode: invalid (cleared {} eligible non-rsID values)...".format(n_clear),
            verbose=verbose,
        )
    elif overwrite == "all":
        n_clear = int(eligible.sum())
        sumstats.loc[eligible, rsid] = pd.NA
        log.write(
            " -rsID overwrite mode: all (cleared {} eligible rsIDs)...".format(n_clear),
            verbose=verbose,
        )
    else:
        raise ValueError("overwrite must be 'all', 'invalid', or 'empty'")
    return sumstats


#######################################################################################################################################

#20220721
def get_reverse_complementary_allele(a: str) -> str:
    from gwaslab.algorithm.allele.complement import reverse_complement
    return reverse_complement(a)

def is_palindromic(sumstats: pd.DataFrame) -> pd.Series:
    a1, a2 = "EA", "NEA"
    from gwaslab.algorithm.allele.palindrome import is_palindromic_alleles
    return pd.Series(
        is_palindromic_alleles(
            categorical_safe_str(sumstats[a1]).to_numpy(),
            categorical_safe_str(sumstats[a2]).to_numpy(),
        ),
        index=sumstats.index,
    )
