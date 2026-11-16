"""L2 qc: range checks for statistics columns and consistency checks between them."""
from typing import Dict, List, Optional, Tuple
import pandas as pd
import numpy as np

from gwaslab.common.log import Log
from gwaslab.common.decorators import with_logging
from gwaslab.common.input_type import _get_id_column
from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.reserved_headers import get_default_sanity_ranges

from gwaslab.qc.fill import _convert_betase_to_mlog10p
from gwaslab.qc.fill import _convert_betase_to_p
from gwaslab.qc.fill import _convert_mlog10p_to_p


def check_na_columns(sumstats: pd.DataFrame, *, coltocheck: Optional[List[str]] = None, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Check for columns with all NA values and drop them.
    
Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame.
log : Log object
    Logging object for output messages.
verbose : bool
    If True, write detailed messages.
Returns
-------
pd.DataFrame
    Modified DataFrame with all-NA columns removed.
"""
    if coltocheck is None:
        coltocheck = []
    log.write(f" -Checking if any columns are empty...", verbose=verbose)
    for col in coltocheck:
        if col in sumstats.columns:
            if sumstats[col].isna().all():
                log.write(f" -Dropping column '{col}' as all values are NA.", verbose=verbose)
                sumstats = sumstats.drop(columns=[col])
    return sumstats

def add_tolerence(stats: Tuple[float, float], float_tolerance: float, mode: str) -> Tuple[float, float]:
    if "l" in mode:
        stats = (stats[0] - float_tolerance if stats[0] != float("Inf") else float("Inf"), stats[1])
    if "r" in mode:
        # Bug fix: Check stats[1] for right side, not stats[0]
        stats = (stats[0], stats[1] + float_tolerance if stats[1] != float("Inf") else float("Inf"))
    return stats

def check_range(sumstats: pd.DataFrame, var_range: Optional[Tuple[Optional[float], Optional[float]]], header: str, coltocheck: List[str], cols_to_check: List[str], log: Log, verbose: bool, dtype: str = "Int64") -> pd.DataFrame:
    pre_number=len(sumstats)
    # Performance optimization: Cache column existence check
    has_header = header in sumstats.columns
    if header in coltocheck and has_header:
        cols_to_check.append(header)
        if header=="STATUS": 
            log.write(" -Checking STATUS and converting STATUS to Int64....", verbose=verbose) 
            # Convert STATUS to integer (remove Categorical if present)
            if sumstats[header].dtype.name == 'category':
                sumstats[header] = categorical_safe_str(sumstats[header]).astype('Int64')
            elif sumstats[header].dtype not in ['int64', 'Int64', 'int32', 'Int32']:
                sumstats[header] = sumstats[header].astype(int)
            sumstats[header] = sumstats[header].astype('Int64')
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
                    if min_p_proportion > 0.01 and min_p > 0:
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
                    if max_mlog10p_proportion > 0.01:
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
                log.write("  -Examples of invalid variants({}): {} ...".format(id_to_use, ",".join(invalid_ids.to_list()) ), verbose=verbose) 
                log.write("  -Examples of invalid values ({}): {} ...".format(header, ",".join(invalid_values.to_list()) ), verbose=verbose) 
            except (KeyError, TypeError, ValueError):
                pass
        
        # If all values are invalid, drop the column instead of filtering rows
        if not is_valid.any():
            sumstats = sumstats.drop(columns=[header])
            log.write(" -Dropped column {} as all values are invalid.".format(header), verbose=verbose)
        else:
            sumstats = sumstats.loc[is_valid,:]
            after_number=len(sumstats)
            removed_count = pre_number - after_number
            log.write(" -Checking if {} : removed {} variants.".format(range_str, removed_count), verbose=verbose) 
    return sumstats

#: Statistics columns checked by default, with the dtype they are converted to.
_SANITY_COLUMNS: Dict[str, str] = {
    "N": "Int64", "N_CASE": "Int64", "N_CONTROL": "Int64",
    "EAF": "float32", "MAF": "float32", "INFO": "float32",
    "CHISQ": "float64", "Z": "float64", "T": "float64", "F": "float64", "P": "float64",
    "MLOG10P": "float64", "BETA": "float64", "SE": "float64",
    "OR": "float64", "OR_95L": "float64", "OR_95U": "float64",
    "HR": "float64", "HR_95L": "float64", "HR_95U": "float64",
}
#: Ranges used when the reserved-header table gives none.
_FALLBACK_RANGES: Dict[str, Tuple[float, float]] = {
    "N": (0, 2**31-1), "N_CASE": (0, 2**31-1), "N_CONTROL": (0, 2**31-1), "MAC": (0, 2**31-1),
    "EAF": (0, 1), "MAF": (0, 0.5), "INFO": (0, 2), "CHISQ": (0, float("Inf")),
    "Z": (-9999, 9999), "T": (-99999, 99999), "F": (0, float("Inf")), "P": (0, 1),
    "MLOG10P": (0, 99999), "BETA": (-100, 100), "SE": (0, float("Inf")),
    "OR": (0, 100), "OR_95L": (0, float("Inf")), "OR_95U": (0, float("Inf")),
    "HR": (0, 100), "HR_95L": (0, float("Inf")), "HR_95U": (0, float("Inf")),
}
#: Integer columns use inclusive bounds and get no float tolerance.
_NO_TOLERANCE = frozenset({"N", "N_CASE", "N_CONTROL", "MAC"})


@with_logging(start_to_msg="perform sanity check for statistics", finished_msg="sanity check for statistics")
def check_sanity(
    sumstats: pd.DataFrame,
    *,
    cols: Optional[List[str]] = None,
    ranges: Optional[Dict[str, List[float]]] = None,
    float_tolerance: float = 1e-7,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Check whether numerical summary statistics fall within valid ranges.

    Columns that are entirely NA are dropped. Each checked column is converted to its
    canonical dtype and variants outside its range are removed (a column whose values are
    all out of range is dropped instead). STATUS is converted to Int64. Columns not present
    are ignored.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
cols : list of str, optional
    Columns to check; by default P, MLOG10P, INFO, Z, BETA, SE, EAF, CHISQ, F, N, N_CASE,
    N_CONTROL, OR, OR_95L, OR_95U, HR, HR_95L, HR_95U and STATUS.
ranges : dict of str to list of float, optional
    Valid range per column as ``[low, high]``, e.g. ``{"P": [1e-300, 1]}``; overrides the
    defaults from the reserved-header table for those columns.
float_tolerance : float
    Tolerance added to both ends of the ranges of floating-point columns.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table without out-of-range variants.
"""
    default_ranges = get_default_sanity_ranges()
    ranges = {k.upper(): tuple(v) for k, v in (ranges or {}).items()}
    for name, bounds in ranges.items():
        if len(bounds) != 2:
            raise ValueError(f"check_sanity: range for {name} must be [low, high], got {list(bounds)}")
    log.write(" -Comparison tolerance for floats: {}".format(float_tolerance), verbose=verbose)

    def _range(header: str) -> Tuple[float, float]:
        bounds = ranges.get(header) or default_ranges.get(header) or _FALLBACK_RANGES[header]
        if header in _NO_TOLERANCE or header in ("T",):
            return bounds
        return add_tolerence(bounds, float_tolerance, "lr")

    coltocheck = cols
    if coltocheck is None:
        coltocheck = ["P","MLOG10P","INFO","Z","BETA","SE","EAF","CHISQ","F","N","N_CASE","N_CONTROL","OR","OR_95L","OR_95U","HR","HR_95L","HR_95U","STATUS"]

    sumstats = sumstats.copy(deep=False)  # columns are converted in place below
    cols_to_check=[]
    original_number=len(sumstats)
    sumstats = check_na_columns(sumstats, coltocheck=coltocheck, log=log, verbose=verbose)

    for header, dtype in _SANITY_COLUMNS.items():
        sumstats = check_range(sumstats, var_range=_range(header), header=header, coltocheck=coltocheck, cols_to_check=cols_to_check, log=log, verbose=verbose, dtype=dtype)
    sumstats = check_range(sumstats, var_range=None, header="STATUS", coltocheck=coltocheck, cols_to_check=cols_to_check, log=log, verbose=verbose, dtype="Int64")

    after_number=len(sumstats)
    removed_count = original_number - after_number
    if removed_count == 0:
        log.write(" -No variants were removed with bad statistics in total.",verbose=verbose)
    else:
        log.write(" -Removed "+str(removed_count)+" variants with bad statistics in total.",verbose=verbose) 
    
    return sumstats

### check consistency #############################################################################################################################################

@with_logging(
    start_to_msg="check data consistency across columns",
    finished_msg="checking data consistency across columns",
)
def check_data_consistency(
    sumstats: pd.DataFrame,
    *,
    rtol: float = 1e-3,
    atol: float = 1e-3,
    equal_nan: bool = True,
    log: Log,
    verbose: bool = True,
) -> None:
    """Check consistency between related statistics and log the differences.

    Compares MLOG10P and P with values derived from BETA/SE, P with MLOG10P, and N with
    N_CASE + N_CONTROL. Minor inconsistencies are usually due to rounding. The table is not
    changed.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with SNPID or rsID.
rtol : float
    Relative tolerance; for P values, the accepted fold change is 1 + rtol.
atol : float
    Absolute tolerance.
equal_nan : bool
    Treat a pair of NaN values as consistent.
log : Log
    Logger.
verbose : bool
    Write progress to the log.
"""
    log.write(" -Tolerance: {} (Relative) and {} (Absolute)".format(rtol, atol),verbose=verbose)
    check_status = 0
    
    try:
        id_to_use = _get_id_column(sumstats)
    except (KeyError, AttributeError):
        log.write(" -SNPID/rsID not available...SKipping",verbose=verbose)
        return None
    
    # Performance optimization: Cache column existence checks
    has_beta = "BETA" in sumstats.columns
    has_se = "SE" in sumstats.columns
    has_mlog10p = "MLOG10P" in sumstats.columns
    has_p = "P" in sumstats.columns
    has_n = "N" in sumstats.columns
    has_n_case = "N_CASE" in sumstats.columns
    has_n_control = "N_CONTROL" in sumstats.columns
    
    if has_beta and has_se:
        if has_mlog10p:
            log.write(" -Checking if BETA/SE-derived-MLOG10P is consistent with MLOG10P...",verbose=verbose)
            betase_derived_mlog10p =  _convert_betase_to_mlog10p(sumstats["BETA"], sumstats["SE"])
            is_close = np.isclose(betase_derived_mlog10p, sumstats["MLOG10P"], rtol=rtol, atol=atol, equal_nan=equal_nan)
            # Performance optimization: Use .any() instead of sum() > 0 for boolean check
            inconsistent = ~is_close
            if inconsistent.any():
                inconsistent_num = inconsistent.sum()
                diff = betase_derived_mlog10p - sumstats["MLOG10P"]
                log.write("  -Potentially inconsistent (likely due to rounding): {} variant(s)".format(inconsistent_num),verbose=verbose)
                log.write("  -Variant {} with max difference: {} with {}".format(id_to_use, sumstats.loc[diff.idxmax(),id_to_use], diff.max()),verbose=verbose)
            else:
                log.write("  -Variants with inconsistent values were not detected." ,verbose=verbose)
            check_status=1
        
        if has_p:
            log.write(" -Checking if BETA/SE-derived-P is consistent with P...",verbose=verbose)
            betase_derived_p =  _convert_betase_to_p(sumstats["BETA"], sumstats["SE"])

            # For P-values, use fold change as the primary consistency metric
            # since P-values span many orders of magnitude (e.g., 1e-300 to 1)
            p_values = sumstats["P"].copy()
            # Ensure derived_p_values is a pandas Series with same index
            if isinstance(betase_derived_p, pd.Series):
                derived_p_values = betase_derived_p.copy()
            else:
                derived_p_values = pd.Series(betase_derived_p, index=sumstats.index)
            
            # Handle NaN values - treat as consistent if both are NaN
            both_na = p_values.isna() & derived_p_values.isna()
            one_na = p_values.isna() | derived_p_values.isna()
            valid_mask = ~one_na & (p_values > 0) & (derived_p_values > 0)
            
            # Initialize consistency check with explicit bool dtype for pandas compatibility.
            is_close = pd.Series(both_na, index=sumstats.index, dtype=bool)
            
            # Initialize fold_change Series for all indices
            fold_change = pd.Series(index=sumstats.index, dtype=float)
            
            if valid_mask.any():
                # Calculate fold change: max(derived_p/p, p/derived_p) for symmetric measure
                # 1.0 = identical, >1.0 = different
                valid_p = p_values[valid_mask]
                valid_derived_p = derived_p_values[valid_mask]
                fold_change[valid_mask] = np.maximum(valid_derived_p / valid_p, valid_p / valid_derived_p)
                
                # Convert rtol to fold change threshold (e.g., rtol=0.001 → 1.001x acceptable)
                fold_threshold = 1.0 + rtol
                
                # Check consistency based on fold change and assign plain numpy bools
                # to avoid future pandas dtype-assignment warnings.
                close_mask = fold_change.loc[valid_mask].le(fold_threshold).to_numpy(dtype=bool)
                is_close.loc[valid_mask] = close_mask
                
                # For variants where fold change check fails, also verify with np.isclose
                # as a secondary check (handles edge cases with very small values)
                fold_inconsistent = valid_mask & ~is_close
                if fold_inconsistent.any():
                    np_close_secondary = np.isclose(
                        derived_p_values[fold_inconsistent], 
                        p_values[fold_inconsistent], 
                        rtol=rtol, 
                        atol=atol, 
                        equal_nan=equal_nan
                    )
                    is_close.loc[fold_inconsistent] = np.asarray(np_close_secondary, dtype=bool)
            
            inconsistent = ~is_close & ~one_na  # Exclude single NaN cases from inconsistent count
            if inconsistent.any():
                inconsistent_num = inconsistent.sum()
                # Calculate fold change for reporting (only for valid pairs)
                inconsistent_valid = inconsistent & valid_mask
                if inconsistent_valid.any():
                    inconsistent_fold_change = fold_change[inconsistent_valid]
                    max_fold_idx = inconsistent_fold_change.idxmax()
                    max_fold_change = inconsistent_fold_change.max()
                    log.write("  -Potentially inconsistent (likely due to rounding): {} variant(s)".format(inconsistent_num),verbose=verbose)
                    log.write("  -Variant {} with max fold change: {} with {:.2f}x".format(id_to_use, sumstats.loc[max_fold_idx,id_to_use], max_fold_change),verbose=verbose)
                else:
                    # Fallback: report absolute difference for edge cases
                    diff = (derived_p_values - p_values).abs()
                    max_diff_idx = diff[inconsistent].idxmax()
                    max_diff = diff[inconsistent].max()
                    log.write("  -Potentially inconsistent (likely due to rounding): {} variant(s)".format(inconsistent_num),verbose=verbose)
                    log.write("  -Variant {} with max difference: {} with {}".format(id_to_use, sumstats.loc[max_diff_idx,id_to_use], max_diff),verbose=verbose)
            else:
                log.write("  -Variants with inconsistent values were not detected." ,verbose=verbose)
            check_status=1
    
    if has_mlog10p and has_p:
        log.write(" -Checking if MLOG10P-derived-P is consistent with P...",verbose=verbose)
        mlog10p_derived_p = _convert_mlog10p_to_p(sumstats["MLOG10P"])
        
        # For P-values, use fold change as the primary consistency metric
        # since P-values span many orders of magnitude (e.g., 1e-300 to 1)
        p_values = sumstats["P"].copy()
        # Ensure derived_p_values is a pandas Series with same index
        if isinstance(mlog10p_derived_p, pd.Series):
            derived_p_values = mlog10p_derived_p.copy()
        else:
            derived_p_values = pd.Series(mlog10p_derived_p, index=sumstats.index)
        
        # Handle NaN values - treat as consistent if both are NaN
        both_na = p_values.isna() & derived_p_values.isna()
        one_na = p_values.isna() | derived_p_values.isna()
        valid_mask = ~one_na & (p_values > 0) & (derived_p_values > 0)
        
        # Initialize consistency check with explicit bool dtype for pandas compatibility.
        is_close = pd.Series(both_na, index=sumstats.index, dtype=bool)
        
        # Initialize fold_change Series for all indices
        fold_change = pd.Series(index=sumstats.index, dtype=float)
        
        if valid_mask.any():
            # Calculate fold change: max(derived_p/p, p/derived_p) for symmetric measure
            # 1.0 = identical, >1.0 = different
            valid_p = p_values[valid_mask]
            valid_derived_p = derived_p_values[valid_mask]
            fold_change[valid_mask] = np.maximum(valid_derived_p / valid_p, valid_p / valid_derived_p)
            
            # Convert rtol to fold change threshold (e.g., rtol=0.001 → 1.001x acceptable)
            fold_threshold = 1.0 + rtol
            
            # Check consistency based on fold change and assign plain numpy bools
            # to avoid future pandas dtype-assignment warnings.
            close_mask = fold_change.loc[valid_mask].le(fold_threshold).to_numpy(dtype=bool)
            is_close.loc[valid_mask] = close_mask
            
            # For variants where fold change check fails, also verify with np.isclose
            # as a secondary check (handles edge cases with very small values)
            fold_inconsistent = valid_mask & ~is_close
            if fold_inconsistent.any():
                np_close_secondary = np.isclose(
                    derived_p_values[fold_inconsistent], 
                    p_values[fold_inconsistent], 
                    rtol=rtol, 
                    atol=atol, 
                    equal_nan=equal_nan
                )
                is_close.loc[fold_inconsistent] = np.asarray(np_close_secondary, dtype=bool)
        
        inconsistent = ~is_close & ~one_na  # Exclude single NaN cases from inconsistent count
        if inconsistent.any():
            inconsistent_num = inconsistent.sum()
            # Calculate fold change for reporting (only for valid pairs)
            inconsistent_valid = inconsistent & valid_mask
            if inconsistent_valid.any():
                inconsistent_fold_change = fold_change[inconsistent_valid]
                max_fold_idx = inconsistent_fold_change.idxmax()
                max_fold_change = inconsistent_fold_change.max()
                log.write("  -Potentially inconsistent (likely due to rounding): {} variant(s)".format(inconsistent_num),verbose=verbose)
                log.write("  -Variant {} with max fold change: {} with {:.2f}x".format(id_to_use, sumstats.loc[max_fold_idx,id_to_use], max_fold_change),verbose=verbose)
            else:
                # Fallback: report absolute difference for edge cases
                diff = (derived_p_values - p_values).abs()
                max_diff_idx = diff[inconsistent].idxmax()
                max_diff = diff[inconsistent].max()
                log.write("  -Potentially inconsistent (likely due to rounding): {} variant(s)".format(inconsistent_num),verbose=verbose)
                log.write("  -Variant {} with max difference: {} with {}".format(id_to_use, sumstats.loc[max_diff_idx,id_to_use], max_diff),verbose=verbose)
        else:
            log.write("  -Variants with inconsistent values were not detected." ,verbose=verbose)
        check_status=1

    if has_n and has_n_control and has_n_case:
        log.write(" -Checking if N is consistent with N_CASE + N_CONTROL ...", verbose=verbose) 
        n_expected = sumstats["N_CASE"] + sumstats["N_CONTROL"]
        is_close = sumstats["N"] == n_expected
        # Performance optimization: Use .any() instead of sum() > 0, and only compute diff when needed
        inconsistent = ~is_close
        if inconsistent.any():
            inconsistent_num = inconsistent.sum()
            # Performance optimization: Only compute diff when inconsistencies are found
            diff = abs(sumstats["N"] - n_expected)
            log.write("  -Potentially inconsistent: {} variant(s)".format(inconsistent_num),verbose=verbose)
            log.write("  -Variant {} with max difference: {} with {}".format(id_to_use, sumstats.loc[diff.idxmax(),id_to_use], diff.max()),verbose=verbose)
        else:
            log.write("  -Variants with inconsistent values were not detected." ,verbose=verbose)
        check_status=1
        
    if check_status==1:
        log.write("  -Note: Minor differences are typically due to rounding.",verbose=verbose)
        log.write("   -If the max difference is greater than expected, please check your original sumstats.",verbose=verbose)
    else:
        log.write(" -No availalbe columns for data consistency checking...Skipping...",verbose=verbose)
