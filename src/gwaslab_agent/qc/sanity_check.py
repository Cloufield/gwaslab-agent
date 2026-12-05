"""L2 qc: range checks for statistics columns and consistency checks between them."""
from typing import Dict, List, Optional, Tuple
import pandas as pd
import numpy as np

from gwaslab_agent.common.log import Log
from gwaslab_agent.common.input_type import _get_id_column
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.schema.headers import canonical_dtype, sanity_range
from gwaslab_agent.schema.status import write_status

from gwaslab_agent.qc.fill import _convert_betase_to_mlog10p


def check_na_columns(sumstats: pd.DataFrame, *, coltocheck: Optional[List[str]] = None, log: Log) -> pd.DataFrame:
    """Check for columns with all NA values and drop them.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame.
log : Log object
    Logging object for output messages.
Returns
-------
pd.DataFrame
    Modified DataFrame with all-NA columns removed.
"""
    if coltocheck is None:
        coltocheck = []
    if sumstats.empty:  # every column of an empty table is "all NA": nothing tells which are empty
        log.write(" -No variants left; skipping the check for empty columns")
        return sumstats
    log.write(f" -Checking if any columns are empty...")
    for col in coltocheck:
        if col in sumstats.columns and col != "STATUS":  # STATUS is a schema column, never dropped
            if sumstats[col].isna().all():
                log.write(f" -Dropping column '{col}' as all values are NA.")
                sumstats = sumstats.drop(columns=[col])
    return sumstats

def add_tolerence(stats: Tuple[float, float], float_tolerance: float, mode: str) -> Tuple[float, float]:
    if "l" in mode:
        stats = (stats[0] - float_tolerance if stats[0] != float("Inf") else float("Inf"), stats[1])
    if "r" in mode:
        # Bug fix: Check stats[1] for right side, not stats[0]
        stats = (stats[0], stats[1] + float_tolerance if stats[1] != float("Inf") else float("Inf"))
    return stats

def check_range(sumstats: pd.DataFrame, var_range: Optional[Tuple[Optional[float], Optional[float]]], header: str, coltocheck: List[str], cols_to_check: List[str], log: Log, dtype: str = "Int64", remove: bool = True) -> pd.DataFrame:
    """Convert ``header`` to ``dtype`` and remove its out-of-range rows; with ``remove=False``
    keep them and set the STATUS ``stats`` bit of the column (``_STATS_BIT``)."""
    pre_number=len(sumstats)
    # Performance optimization: Cache column existence check
    has_header = header in sumstats.columns
    if header in coltocheck and has_header:
        cols_to_check.append(header)
        if header=="STATUS":  # its dtype is a schema invariant (§5.4), not a range
            return sumstats
        
        # Skip range checking if var_range is None or contains None values
        if var_range is None or var_range[0] is None or var_range[1] is None:
            return sumstats
        
        if dtype in ["Int64","Int32","int","int32","in64"]:
            # Remove commas for string representations of numbers before conversion
            if sumstats[header].dtype == 'object':
                sumstats[header] = categorical_safe_str(sumstats[header]).str.replace(',', '')
            sumstats[header] = np.floor(pd.to_numeric(sumstats[header], errors='coerce')).astype(dtype)
            is_valid = (sumstats[header]>=var_range[0]) & (sumstats[header]<=var_range[1])
            range_str = "{} <= {} <= {}".format(var_range[0], header, var_range[1])
        elif dtype in ["Float64","Float32","float","float64","float32"]:
            sumstats[header] = pd.to_numeric(sumstats[header], errors='coerce').astype(dtype)
            is_valid = (sumstats[header]>var_range[0]) & (sumstats[header]<var_range[1])
            range_str = "{} < {} < {}".format(var_range[0], header, var_range[1])
        else:
            # Fallback for unexpected dtype
            range_str = "{} < {} < {}".format(var_range[0], header, var_range[1])
            sumstats[header] = pd.to_numeric(sumstats[header], errors='coerce')
            is_valid = (sumstats[header]>var_range[0]) & (sumstats[header]<var_range[1])
        is_valid = is_valid.fillna(False)

        if header=="P":
            is_low_p = sumstats["P"] == 0 
            # Performance optimization: Use .any() instead of sum() > 0
            if is_low_p.any():
                low_p_num = is_low_p.sum()
                log.warning("Extremely low P detected (P=0 or P < minimum positive value of float64) : {}".format(low_p_num))
                log.warning("Please consider using MLOG10P instead.")
            
            # Check for bounded P values (many identical minimum values)
            non_na_p = sumstats["P"].dropna()
            if len(non_na_p) > 0:
                min_p = non_na_p.min()
                is_min_p = (sumstats["P"] == min_p) & sumstats["P"].notna()
                if is_min_p.any():
                    min_p_count = is_min_p.sum()
                    min_p_proportion = min_p_count / len(non_na_p)
                    # Warn if more than 1% of values are at the minimum (excluding the P=0 case already handled above)
                    if min_p_proportion > 0.01 and min_p_count >= _BOUNDED_MIN_COUNT and min_p > 0:
                        log.warning("Bounded P values detected: {} ({:.2%}) variants have P = {} (minimum value)".format(
                            min_p_count, min_p_proportion, min_p))
                        log.warning("This suggests P values may be truncated/capped at a lower limit.")
        
        if header=="MLOG10P":
            # Check for bounded MLOG10P values (many identical maximum values)
            non_na_mlog10p = sumstats["MLOG10P"].dropna()
            if len(non_na_mlog10p) > 0:
                max_mlog10p = non_na_mlog10p.max()
                is_max_mlog10p = (sumstats["MLOG10P"] == max_mlog10p) & sumstats["MLOG10P"].notna()
                if is_max_mlog10p.any():
                    max_mlog10p_count = is_max_mlog10p.sum()
                    max_mlog10p_proportion = max_mlog10p_count / len(non_na_mlog10p)
                    # Warn if more than 1% of values are at the maximum
                    if max_mlog10p_proportion > 0.01 and max_mlog10p_count >= _BOUNDED_MIN_COUNT:
                        log.warning("Bounded MLOG10P values detected: {} ({:.2%}) variants have MLOG10P = {} (maximum value)".format(
                            max_mlog10p_count, max_mlog10p_proportion, max_mlog10p))
                        log.warning("This suggests MLOG10P values may be truncated/capped at an upper limit.")
        
        if header=="INFO":
            is_high_info = sumstats["INFO"] > 1 
            # Performance optimization: Use .any() instead of sum() > 0
            if is_high_info.any():
                high_info_num = is_high_info.sum()
                log.warning("High INFO detected (INFO>1) : {}".format(high_info_num))
                log.warning("max(INFO): {}".format(sumstats["INFO"].max()))
                log.warning("Please check if this is as expected.")

        # Performance optimization: Use .any() instead of sum() > 0 for boolean check
        invalid = ~is_valid
        if invalid.any():
            try:
                id_to_use = _get_id_column(sumstats)
                # Performance optimization: Reuse invalid mask instead of recomputing
                invalid_ids = sumstats.loc[invalid, id_to_use].head().astype("string")
                invalid_values = sumstats.loc[invalid, header].head().astype("string").fillna("NA")
                log.write("  -Examples of invalid variants({}): {} ...".format(id_to_use, ",".join(invalid_ids.to_list()) )) 
                log.write("  -Examples of invalid values ({}): {} ...".format(header, ",".join(invalid_values.to_list()) )) 
            except (KeyError, TypeError, ValueError):
                pass
        
        # If all values are invalid, drop the column instead of filtering rows
        if len(is_valid) and not is_valid.any():  # an empty table has no invalid values
            sumstats = sumstats.drop(columns=[header])
            log.write(" -Dropped column {} as all values are invalid.".format(header))
        elif not remove:
            write_status(sumstats, invalid, stats=_STATS_BIT[header])
            log.write(" -Checking if {} : flagged {} variants (kept).".format(range_str, int(invalid.sum())))
        else:
            sumstats = sumstats.loc[is_valid,:]
            after_number=len(sumstats)
            removed_count = pre_number - after_number
            log.log_variants_removed(removed_count, reason=f"with {header} outside the range",
                                     message=" -Checking if {} : removed {} variants.".format(range_str, removed_count))
    return sumstats

#: Variants that must share the minimum P (maximum MLOG10P), besides more than 1%, for the
#: "bounded values" warning; a small table has a few such variants by chance.
_BOUNDED_MIN_COUNT = 10

#: STATUS ``stats`` bit of each checked column (docs/StatusCode.md).
_STATS_BIT: Dict[str, str] = {
    **dict.fromkeys(("P", "MLOG10P"), "p_range"),
    **dict.fromkeys(("Z", "T", "F", "CHISQ", "BETA", "SE", "OR", "OR_95L", "OR_95U", "HR", "HR_95L",
                     "HR_95U"), "effect_range"),
    **dict.fromkeys(("EAF", "MAF"), "eaf_range"),
    **dict.fromkeys(("N", "N_CASE", "N_CONTROL", "INFO"), "n_range"),
}

#: Statistics columns checked by default, with the dtype they are converted to: the
#: canonical dtype from the reserved-header table.
_SANITY_COLUMNS: Dict[str, str] = {
    col: canonical_dtype(col)
    for col in ("N", "N_CASE", "N_CONTROL", "EAF", "MAF", "INFO", "CHISQ", "Z", "T", "F", "P",
                "MLOG10P", "BETA", "SE", "OR", "OR_95L", "OR_95U", "HR", "HR_95L", "HR_95U")
}


def check_sanity(
    sumstats: pd.DataFrame,
    *,
    cols: Optional[List[str]] = None,
    ranges: Optional[Dict[str, List[float]]] = None,
    float_tolerance: float = 1e-7,
    remove: bool = True,
    log: Log,
) -> pd.DataFrame:
    """Check whether numerical summary statistics fall within valid ranges.

    Columns that are entirely NA are dropped. Each checked column is converted to its
    canonical dtype and variants outside its range are removed, or with ``remove=False`` kept
    and flagged in STATUS ``stats`` (a column whose values are all out of range is dropped
    instead). STATUS is converted to Int64. Columns not present are ignored; requested columns
    without a range check (e.g. HWE_P) are listed in the log and not checked. More than 1% (and
    at least 10) variants sharing the minimum P or maximum MLOG10P give a "bounded values"
    warning.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
cols : list of str, optional
    Columns to check; by default P, MLOG10P, INFO, Z, BETA, SE, EAF, CHISQ, F, N, N_CASE,
    N_CONTROL, OR, OR_95L, OR_95U, HR, HR_95L, HR_95U and STATUS.
ranges : dict of str to list of float, optional
    Valid range per column as ``[low, high]``, e.g. ``{"P": [1e-300, 1]}``; overrides the
    defaults from the reserved-header table for those columns. A range of another length
    raises ``UsageError``.
float_tolerance : float
    Tolerance added to both ends of the ranges of floating-point columns.
remove : bool
    Remove out-of-range variants; ``False`` keeps them and sets the STATUS ``stats`` bit of
    the column (``p_range``, ``effect_range``, ``eaf_range``, ``n_range``).
log : Log
    Logger.

Returns
-------
pd.DataFrame
    A new table without out-of-range variants (``remove=False``: all variants, flagged).
"""
    ranges = {k.upper(): tuple(v) for k, v in (ranges or {}).items()}
    for name, bounds in ranges.items():
        if len(bounds) != 2:
            from gwaslab_agent.common.errors import UsageError

            raise UsageError(f"check_sanity: range for {name} must be [low, high], got {list(bounds)}")
    log.write(" -Comparison tolerance for floats: {}".format(float_tolerance))

    def _range(header: str) -> Tuple[float, float]:
        bounds = ranges.get(header) or sanity_range(header)
        if canonical_dtype(header) == "Int64" or header == "T":  # integers: inclusive bounds, no tolerance
            return bounds
        return add_tolerence(bounds, float_tolerance, "lr")

    coltocheck = cols
    if coltocheck is None:
        coltocheck = ["P","MLOG10P","INFO","Z","BETA","SE","EAF","CHISQ","F","N","N_CASE","N_CONTROL","OR","OR_95L","OR_95U","HR","HR_95L","HR_95U","STATUS"]

    sumstats = sumstats.copy(deep=False)  # columns are converted in place below
    cols_to_check=[]
    original_number=len(sumstats)
    sumstats = check_na_columns(sumstats, coltocheck=coltocheck, log=log)
    unchecked = sorted({c for c in [*coltocheck, *ranges] if c not in _SANITY_COLUMNS and c != "STATUS"})
    if unchecked:
        log.write(" -Not checked (no range check defined for these columns): {}".format(unchecked))

    for header, dtype in _SANITY_COLUMNS.items():
        sumstats = check_range(sumstats, var_range=_range(header), header=header, coltocheck=coltocheck, cols_to_check=cols_to_check, log=log, dtype=dtype, remove=remove)
    sumstats = check_range(sumstats, var_range=None, header="STATUS", coltocheck=coltocheck, cols_to_check=cols_to_check, log=log, dtype="Int64")

    after_number=len(sumstats)
    removed_count = original_number - after_number
    if removed_count == 0:
        log.write(" -No variants were removed with bad statistics in total.")
    else:
        log.write(" -Removed "+str(removed_count)+" variants with bad statistics in total.") 
    
    return sumstats

### check consistency #############################################################################################################################################

def check_data_consistency(
    sumstats: pd.DataFrame,
    *,
    rtol: float = 1e-3,
    atol: float = 1e-3,
    equal_nan: bool = True,
    log: Log,
) -> None:
    """Check consistency between related statistics and log the differences.

    Compares MLOG10P and P with values derived from BETA/SE, P with MLOG10P, and N with
    N_CASE + N_CONTROL. A pair with one missing value is not counted as inconsistent.
    Minor inconsistencies are usually due to rounding. The table is not changed.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics; a variant is named in the log by its SNPID, else its rsID, else CHR:POS,
    else its row label.
rtol : float
    Relative tolerance. P pairs are compared on the -log10 scale: a pair passes when the fold
    change is at most 1 + rtol or the -log10 values differ by at most rtol of the larger one.
atol : float
    Absolute tolerance for MLOG10P pairs (on the -log10 scale). Not used for P pairs, where it
    would accept any two P values below it.
equal_nan : bool
    Treat a pair of NaN values as consistent (MLOG10P pairs).
log : Log
    Logger.
"""
    log.write(" -Tolerance: {} (Relative) and {} (Absolute)".format(rtol, atol))
    cols = set(sumstats.columns)
    checked = False
    if {"BETA", "SE", "MLOG10P"} <= cols:
        log.write(" -Checking if BETA/SE-derived-MLOG10P is consistent with MLOG10P...")
        derived = pd.Series(np.asarray(_convert_betase_to_mlog10p(sumstats["BETA"], sumstats["SE"]), dtype="float64"),
                            index=sumstats.index)
        observed = pd.Series(sumstats["MLOG10P"].to_numpy(dtype="float64", na_value=np.nan), index=sumstats.index)
        one_na = derived.isna() ^ observed.isna()
        inconsistent = ~np.isclose(derived, observed, rtol=rtol, atol=atol, equal_nan=equal_nan) & ~one_na
        _log_inconsistent(sumstats, inconsistent, (derived - observed), "difference", log)
        checked = True
    if {"BETA", "SE", "P"} <= cols:
        log.write(" -Checking if BETA/SE-derived-P is consistent with P...")
        _check_p_pair(sumstats, _convert_betase_to_mlog10p(sumstats["BETA"], sumstats["SE"]), rtol=rtol, log=log)
        checked = True
    if {"MLOG10P", "P"} <= cols:
        log.write(" -Checking if MLOG10P-derived-P is consistent with P...")
        _check_p_pair(sumstats, sumstats["MLOG10P"], rtol=rtol, log=log)
        checked = True
    if {"N", "N_CASE", "N_CONTROL"} <= cols:
        log.write(" -Checking if N is consistent with N_CASE + N_CONTROL ...")
        n = pd.Series(sumstats["N"].to_numpy(dtype="float64", na_value=np.nan), index=sumstats.index)
        expected = pd.Series((sumstats["N_CASE"] + sumstats["N_CONTROL"]).to_numpy(dtype="float64", na_value=np.nan),
                             index=sumstats.index)
        inconsistent = (n != expected) & n.notna() & expected.notna()
        _log_inconsistent(sumstats, inconsistent, (n - expected).abs(), "difference", log, rounding=False)
        checked = True

    if checked:
        log.write("  -Note: Minor differences are typically due to rounding.")
        log.write("   -If the max difference is greater than expected, please check your original sumstats.")
    else:
        log.write(" -No availalbe columns for data consistency checking...Skipping...")


_ROUNDING_REL = 0.05  # differences within 5 % on the -log10(P) scale are reported as likely rounding


def _check_p_pair(sumstats: pd.DataFrame, derived_mlog10p, *, rtol: float, log: Log) -> None:
    """Compare P with a P derived as -log10 values (from BETA/SE or MLOG10P), on the -log10 scale.

    A pair passes when the fold change is at most 1 + ``rtol`` or the -log10 values differ by at
    most ``rtol`` relative to the larger one. No absolute tolerance is used: it would accept any
    two P values below it (every significant variant). Comparing -log10 values keeps P below the
    float64 range (P = 0 in the file with a finite derived value) and very small P comparable.
    """
    observed, derived, valid, delta, fold, rel, inconsistent = _p_pair(sumstats, derived_mlog10p, rtol=rtol)
    if (inconsistent & valid).any() or not inconsistent.any():
        bad = inconsistent & valid
        _log_inconsistent(sumstats, bad, fold, "fold change", log, rounding=False)
        if bad.any():
            rounding = bad & ((rel <= _ROUNDING_REL) | (fold <= 1.0 + _ROUNDING_REL))
            worst = int(np.argmax(np.where(bad, delta, -np.inf)))
            log.write("   -P {} in the table vs {} derived (-log10: {:.4g} vs {:.4g})".format(
                _format_p(observed[worst]), _format_p(derived[worst]), observed[worst], derived[worst]))
            log.write("   -Within {:.0%} on the -log10(P) scale or {:.2f}x (likely rounding): {}; larger: {}".format(
                _ROUNDING_REL, 1.0 + _ROUNDING_REL, int(rounding.sum()), int(bad.sum() - rounding.sum())))
    else:  # only pairs with P <= 0 differ
        _log_inconsistent(sumstats, inconsistent, np.abs(derived - observed), "difference", log)


def _p_pair(sumstats: pd.DataFrame, derived_mlog10p, *, rtol: float):
    """Arrays for comparing P with a derived -log10 P: observed and derived -log10 P, the
    comparable pairs, the -log10 difference, the fold change, the relative difference and the
    inconsistent pairs (a pair with one missing value is not counted; P <= 0 is)."""
    p = sumstats["P"].to_numpy(dtype="float64", na_value=np.nan)
    derived = np.asarray(pd.Series(derived_mlog10p).to_numpy(dtype="float64", na_value=np.nan), dtype="float64")
    one_na = np.isnan(p) | np.isnan(derived)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        observed = -np.log10(p)
        valid = ~one_na & (p > 0) & np.isfinite(derived)
        delta = np.where(valid, np.abs(derived - observed), np.nan)
        fold = np.power(10.0, delta)
        rel = delta / np.maximum(np.maximum(derived, observed), np.finfo("float64").tiny)
    close = valid & ((fold <= 1.0 + rtol) | (rel <= rtol))
    return observed, derived, valid, delta, fold, rel, ~close & ~one_na


def count_p_betase_inconsistent(sumstats: pd.DataFrame, *, rtol: float = 1e-3) -> Tuple[int, int]:
    """Count variants whose P differs from the P derived from BETA/SE.

    Uses the comparison of ``check_data_consistency`` (on the -log10 scale, relative tolerance
    ``rtol``) without logging.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with P, BETA and SE.
    rtol : float
        Relative tolerance, as in ``check_data_consistency``.

    Returns
    -------
    tuple of int
        Variants with both values present, and those among them that are inconsistent;
        ``(0, 0)`` when a column is missing.
    """
    if not {"BETA", "SE", "P"} <= set(sumstats.columns):
        return 0, 0
    _, derived, _, _, _, _, inconsistent = _p_pair(
        sumstats, _convert_betase_to_mlog10p(sumstats["BETA"], sumstats["SE"]), rtol=rtol)
    p = sumstats["P"].to_numpy(dtype="float64", na_value=np.nan)
    compared = ~(np.isnan(p) | np.isnan(derived))
    return int(compared.sum()), int(inconsistent.sum())


def _format_p(mlog10p: float) -> str:
    """P from -log10 P; as 10^-x when it is below the float64 range (would print as 0)."""
    p = 10.0 ** -mlog10p
    return "{:.3g}".format(p) if p > 0 else "10^-{:.4g}".format(mlog10p)


def _variant_name(sumstats: pd.DataFrame, i: int) -> Tuple[str, object]:
    """(label, value) naming row ``i``: its SNPID, else its rsID, else CHR:POS, else the row label."""
    for col in ("SNPID", "rsID"):
        if col in sumstats.columns and pd.notna(sumstats[col].iloc[i]):
            return col, sumstats[col].iloc[i]
    if {"CHR", "POS"} <= set(sumstats.columns) and pd.notna(sumstats["CHR"].iloc[i]) and pd.notna(sumstats["POS"].iloc[i]):
        return "CHR:POS", "{}:{}".format(sumstats["CHR"].iloc[i], sumstats["POS"].iloc[i])
    return "(row label)", sumstats.index[i]


def _log_inconsistent(sumstats: pd.DataFrame, inconsistent, diff, what: str, log: Log,
                      rounding: bool = True) -> None:
    """Log the number of inconsistent variants and the one with the largest ``diff``."""
    inconsistent = np.asarray(inconsistent, dtype=bool)
    if not inconsistent.any():
        log.write("  -Variants with inconsistent values were not detected.")
        return
    values = np.where(inconsistent, np.asarray(diff, dtype="float64"), -np.inf)
    worst = int(np.argmax(values))
    label, name = _variant_name(sumstats, worst)
    log.write("  -Potentially inconsistent{}: {} variant(s)".format(
        " (likely due to rounding)" if rounding else "", int(inconsistent.sum())))
    shown = "{:.3g}x".format(values[worst]) if what == "fold change" else values[worst]
    log.write("  -Variant {} with max {}: {} with {}".format(label, what, name, shown))
