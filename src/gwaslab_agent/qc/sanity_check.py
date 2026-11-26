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
from gwaslab_agent.qc.fill import _convert_betase_to_p
from gwaslab_agent.qc.fill import _convert_mlog10p_to_p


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
    log.write(f" -Checking if any columns are empty...")
    for col in coltocheck:
        if col in sumstats.columns:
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
        if not is_valid.any():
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
    Summary statistics; variants are named by SNPID or rsID in the log, by row label without either.
rtol : float
    Relative tolerance; for P values, the accepted fold change is 1 + rtol.
atol : float
    Absolute tolerance.
equal_nan : bool
    Treat a pair of NaN values as consistent.
log : Log
    Logger.
"""
    log.write(" -Tolerance: {} (Relative) and {} (Absolute)".format(rtol, atol))
    id_col = next((c for c in ("SNPID", "rsID") if c in sumstats.columns), None)
    cols = set(sumstats.columns)
    checked = False
    if {"BETA", "SE", "MLOG10P"} <= cols:
        log.write(" -Checking if BETA/SE-derived-MLOG10P is consistent with MLOG10P...")
        derived = pd.Series(np.asarray(_convert_betase_to_mlog10p(sumstats["BETA"], sumstats["SE"]), dtype="float64"),
                            index=sumstats.index)
        observed = pd.Series(sumstats["MLOG10P"].to_numpy(dtype="float64", na_value=np.nan), index=sumstats.index)
        one_na = derived.isna() ^ observed.isna()
        inconsistent = ~np.isclose(derived, observed, rtol=rtol, atol=atol, equal_nan=equal_nan) & ~one_na
        _log_inconsistent(sumstats, inconsistent, (derived - observed), id_col, "difference", log)
        checked = True
    if {"BETA", "SE", "P"} <= cols:
        log.write(" -Checking if BETA/SE-derived-P is consistent with P...")
        _check_p_pair(sumstats, _convert_betase_to_p(sumstats["BETA"], sumstats["SE"]), id_col,
                      rtol=rtol, atol=atol, equal_nan=equal_nan, log=log)
        checked = True
    if {"MLOG10P", "P"} <= cols:
        log.write(" -Checking if MLOG10P-derived-P is consistent with P...")
        _check_p_pair(sumstats, _convert_mlog10p_to_p(sumstats["MLOG10P"]), id_col,
                      rtol=rtol, atol=atol, equal_nan=equal_nan, log=log)
        checked = True
    if {"N", "N_CASE", "N_CONTROL"} <= cols:
        log.write(" -Checking if N is consistent with N_CASE + N_CONTROL ...")
        n = pd.Series(sumstats["N"].to_numpy(dtype="float64", na_value=np.nan), index=sumstats.index)
        expected = pd.Series((sumstats["N_CASE"] + sumstats["N_CONTROL"]).to_numpy(dtype="float64", na_value=np.nan),
                             index=sumstats.index)
        inconsistent = (n != expected) & n.notna() & expected.notna()
        _log_inconsistent(sumstats, inconsistent, (n - expected).abs(), id_col, "difference", log, rounding=False)
        checked = True

    if checked:
        log.write("  -Note: Minor differences are typically due to rounding.")
        log.write("   -If the max difference is greater than expected, please check your original sumstats.")
    else:
        log.write(" -No availalbe columns for data consistency checking...Skipping...")


def _check_p_pair(sumstats: pd.DataFrame, derived, id_col: Optional[str], *, rtol: float, atol: float,
                  equal_nan: bool, log: Log) -> None:
    """Compare P with a derived P by fold change (<= 1 + rtol), then by ``np.isclose``."""
    p = pd.Series(sumstats["P"].to_numpy(dtype="float64", na_value=np.nan), index=sumstats.index)
    derived = pd.Series(np.asarray(derived, dtype="float64"), index=sumstats.index)
    one_na = p.isna() | derived.isna()
    valid = ~one_na & (p > 0) & (derived > 0)
    fold = pd.Series(np.nan, index=sumstats.index)
    fold[valid] = np.maximum(derived[valid] / p[valid], p[valid] / derived[valid])
    close = valid & ((fold <= 1.0 + rtol) | np.isclose(derived, p, rtol=rtol, atol=atol, equal_nan=equal_nan))
    inconsistent = ~close & ~one_na  # a pair with one missing value is not counted; P <= 0 is
    if (inconsistent & valid).any() or not inconsistent.any():
        _log_inconsistent(sumstats, inconsistent & valid, fold, id_col, "fold change", log)
    else:  # only pairs with P <= 0 differ
        _log_inconsistent(sumstats, inconsistent, (derived - p).abs(), id_col, "difference", log)


def _log_inconsistent(sumstats: pd.DataFrame, inconsistent: pd.Series, diff: pd.Series, id_col: Optional[str],
                      what: str, log: Log, rounding: bool = True) -> None:
    """Log the number of inconsistent variants and the one with the largest ``diff``."""
    inconsistent = np.asarray(inconsistent, dtype=bool)
    if not inconsistent.any():
        log.write("  -Variants with inconsistent values were not detected.")
        return
    values = np.where(inconsistent, np.asarray(diff, dtype="float64"), -np.inf)
    worst = int(np.argmax(values))
    name = sumstats[id_col].iloc[worst] if id_col else sumstats.index[worst]
    log.write("  -Potentially inconsistent{}: {} variant(s)".format(
        " (likely due to rounding)" if rounding else "", int(inconsistent.sum())))
    shown = "{:.2f}x".format(values[worst]) if what == "fold change" else values[worst]
    log.write("  -Variant {} with max {}: {} with {}".format(id_col or "(row label)", what, name, shown))
