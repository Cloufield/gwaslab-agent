from typing import Optional, List, Any, Dict
import gc
import pandas as pd
import numpy as np
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.headers import REGISTRY

# v4-shaped view for this parked copy; the live code reads schema/headers directly.
dtype_dict = {name: [h.dtype] for name, h in REGISTRY.headers.items()}


def categorical_safe_str(series: pd.Series) -> pd.Series:
    """Convert a pandas Series to StringDtype (project default for string conversion).

    Prefer this over ``Series.astype(str)`` on any sumstats column, especially categorical
    EA/NEA/REF/ALT where ``astype(str)`` can OOM (#222: ``n_rows * max_category_length``).

    ``astype("string")`` materializes per-row strings without padding every row to
    ``max_category_length``. Use before ``.str`` ops, concatenation, or numpy string conversion.

    Passing data through ``Sumstats()`` can normalize category index dtype and mask #222
    in minimal repros; validate fixes with raw categorical EA/NEA.
    """
    return series.astype("string")


def _allele_series(series: pd.Series | pd.Categorical) -> pd.Series:
    if isinstance(series, pd.Categorical):
        return pd.Series(series)
    return series


def categorical_str_len(series: pd.Series | pd.Categorical) -> pd.Series:
    """Per-row string lengths without materializing ``n_rows × max_category_length``.

    On categorical columns, lengths are computed from ``cat.categories`` and mapped via
    codes. On other dtypes, falls back to ``categorical_safe_str`` + ``.str.len()``.
    """
    series = _allele_series(series)
    if isinstance(series.dtype, pd.CategoricalDtype):
        cat_lens = series.cat.categories.astype("string").str.len()
        return pd.Series(cat_lens.to_numpy()[series.cat.codes], index=series.index)
    return categorical_safe_str(series).str.len()


def categorical_str_upper(series: pd.Series | pd.Categorical) -> pd.Series:
    """Uppercase strings via category rename when possible.

    When mixed-case labels collapse to the same uppercase string (e.g. ``'a'`` and
    ``'A'``), categories are merged and row codes remapped instead of using
    ``rename_categories``, which requires unique labels.
    """
    series = _allele_series(series)
    if isinstance(series.dtype, pd.CategoricalDtype):
        cats = series.cat.categories.astype("string")
        upper_cats = cats.str.upper()
        upper_unique = pd.unique(upper_cats)
        upper_to_code = {str(u): i for i, u in enumerate(upper_unique)}
        cat_code_map = np.array([upper_to_code[str(u)] for u in upper_cats], dtype=np.int64)

        codes = series.cat.codes
        new_codes = np.full(len(codes), -1, dtype=codes.dtype)
        valid = codes >= 0
        new_codes[valid] = cat_code_map[codes[valid]]
        return pd.Series(
            pd.Categorical.from_codes(new_codes, categories=upper_unique),
            index=series.index,
        )
    return categorical_safe_str(series).str.upper()


def categorical_str_contains(series: pd.Series | pd.Categorical, pat: str, **kwargs: Any) -> pd.Series:
    """Regex/string contains mapped from category index when possible."""
    series = _allele_series(series)
    if isinstance(series.dtype, pd.CategoricalDtype):
        hits_arr = series.cat.categories.astype("string").str.contains(pat, **kwargs).to_numpy()
        codes = series.cat.codes
        valid = codes >= 0
        na_flag = kwargs.get("na", np.nan)
        if na_flag is True or na_flag is False:
            out = np.empty(len(codes), dtype=bool)
            out[valid] = hits_arr[codes[valid]]
            if (~valid).any():
                out[~valid] = na_flag
            return pd.Series(out, index=series.index)
        out = np.empty(len(codes), dtype=object)
        out[valid] = hits_arr[codes[valid]]
        if (~valid).any():
            out[~valid] = pd.NA
        return pd.Series(out, index=series.index)
    return categorical_safe_str(series).str.contains(pat, **kwargs)


def dtype_names(dtype: Any) -> tuple:
    """Names a dtype matches in ``ValidDtypes``.

    ``str(dtype)`` for every dtype; pandas string dtypes also match their storage-qualified
    name, so ``"string"`` accepts both storages and ``"string[pyarrow]"`` only Arrow-backed
    strings (the canonical SNPID/rsID dtype, ARCHITECTURE.md §7.1).
    """
    if isinstance(dtype, pd.StringDtype):
        return (str(dtype), "string[{}]".format(dtype.storage))
    return (str(dtype),)


def is_valid_dtype(header: str, dtype: Any) -> bool:
    """Whether ``dtype`` is listed in the ``ValidDtypes`` of reserved column ``header``."""
    valid = dtype_dict.get(header, [])
    return any(name in valid for name in dtype_names(dtype))


def _get_preferred_dtype(header: str) -> Optional[str]:
    """Get the preferred dtype for a column.
    
Parameters
----------
header : str
    Column name.
Returns
-------
str
    Preferred dtype string.
"""
    if header in dtype_dict:
        return dtype_dict[header][0]
    return None

def check_datatype(sumstats: pd.DataFrame, verbose: bool = True, log: Log = Log()) -> None:
    """Inspect and report data types for all columns in a summary statistics
    DataFrame, comparing each against expected dtypes.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics table to check.
verbose : bool, default True
    Whether to print log messages to stdout.
log : gwaslab_agent.g_Log.Log
    Logger used for structured messages and warnings.
    Behavior
    --------
    - Logs aligned lists of column names, their dtypes, and verification flags
    ("T" for match, "F" for mismatch, "NA" for unknown header).
    - Emits targeted fix suggestions for CHR, POS, allele, and ID columns when
    their dtypes are incompatible.
    - For statistics columns present (e.g., BETA, SE, Z, P, OR, HR, CHISQ,
    INFO), warns to use `Sumstats.check_sanity()` only when those columns have
    incompatible dtypes.
"""
    
    try:
        headers = []
        dtypes = []
        verified = []
        raw_verified =[]

        for header,dtype in sumstats.dtypes.items():
            width = max(len(header),len(str(dtype)))
            
            header_fix_length = header + " "*(width- len(header) )
            
            dtype_fix_length  = str(dtype) + " "*(width- len(str(dtype)))
            
            verified_str = verify_datatype(header, dtype)
            verified_fix_length  = verified_str + " " *(width- len(verified_str))
            
            headers.append(format(header_fix_length))
            dtypes.append((str(dtype_fix_length)))
            verified.append(verified_fix_length)
            if verified_str == "F":
                raw_verified.append(header)

        log.write(" -Column  :", " ".join(headers), verbose=verbose)
        log.write(" -DType   :", " ".join(dtypes), verbose=verbose)
        log.write(" -Verified:", " ".join(verified), verbose=verbose)

        if len(raw_verified)>0:
            log.warning("Columns with possibly incompatible dtypes: {}".format(",".join(raw_verified)), verbose=verbose)
            try:
                if "CHR" in raw_verified:
                    log.warning("Consider using Sumstats.fix_chr() to fix CHR dtype", verbose=verbose)
                if "POS" in raw_verified:
                    log.warning("Consider using Sumstats.fix_pos() to fix POS dtype", verbose=verbose)
                if ("EA" in raw_verified) or ("NEA" in raw_verified) or ("REF" in raw_verified) or ("ALT" in raw_verified):
                    log.warning("Consider using Sumstats.fix_allele() to fix allele dtypes", verbose=verbose)
                if ("SNPID" in raw_verified) or ("rsID" in raw_verified):
                    log.warning("Consider using Sumstats.fix_id() to fix ID dtypes", verbose=verbose)
                stats_candidates = [
                    "BETA","SE","Z","P","MLOG10P","OR","OR_95L","OR_95U",
                    "HR","HR_95L","HR_95U","CHISQ","F","T","SNPR2","INFO"
                ]
                present_stats = [c for c in stats_candidates if c in sumstats.columns]
                bad_stats = [c for c in present_stats if verify_datatype(c, sumstats.dtypes[c]) == "F"]
                if len(bad_stats) > 0:
                    for c in bad_stats:
                        log.warning("Consider using Sumstats.check_sanity() to check {} statistics".format(c), verbose=verbose)
            except:
                pass
    except:
        pass

def verify_datatype(header: str, dtype: Any) -> str:
    """Verify a single column's dtype against expected dtypes.

Parameters
----------
header : str
    Column name to check.
dtype : object
    The pandas dtype object or its string representation.
Returns
-------
str
    "T" if dtype matches one of the expected entries, "F" if it does not,
    and "NA" if the column is not recognized.
"""

    if header in dtype_dict.keys():
        if is_valid_dtype(header, dtype):
            return "T"
        else:
            return "F"
    else:
        return "NA"

def quick_convert_datatype(sumstats: pd.DataFrame, log: Log, verbose: bool,
                           logged_as: Optional[Dict[str, str]] = None) -> pd.DataFrame:
    """Attempt to convert columns with incompatible dtypes to the preferred dtype
    for that column. Logs successes and failures.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics table to convert.
log : gwaslab_agent.g_Log.Log
    Logger used for messages.
verbose : bool
    Whether to print log messages to stdout.
logged_as : dict, optional
    Column -> dtype name the column had before the text reader converted it (the polars
    reader returns SNPID/rsID as ``string[pyarrow]`` where pandas gives object); these
    columns are logged as converted from that dtype, so the load log does not change.
Returns
-------
pandas.DataFrame
    DataFrame with columns converted where possible.
"""
    for col in sumstats.columns:
        if col in dtype_dict.keys():
            current_dtype = (logged_as or {}).get(col, str(sumstats[col].dtype))
            # Check if conversion is needed
            if col in (logged_as or {}) or not is_valid_dtype(col, sumstats[col].dtype):
                # Current dtype is not acceptable, convert to preferred dtype
                datatype = _get_preferred_dtype(col)
                if datatype is None:
                    datatype = dtype_dict[col][0]  # Fallback to first option
                
                log.write(" -Trying to convert datatype for {}: {} -> {}...".format(col, current_dtype, datatype), end="" ,verbose=verbose)
                try:
                    sumstats[col] = sumstats[col].astype(datatype)
                    log.write("Success",show_time=False, verbose=verbose)
                except:
                    log.write("Failed...",show_time=False,verbose=verbose)
                    pass
    return sumstats

def check_dataframe_shape(
    sumstats: pd.DataFrame,
    log: Log,
    verbose: bool,
    sumstats_obj: Optional[Any] = None
) -> None:
    """Log DataFrame shape and estimated memory usage in megabytes.
    Only logs if shape has changed from the last check.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics table.
log : gwaslab_agent.g_Log.Log
    Logger used for messages.
verbose : bool
    Whether to print log messages to stdout.
sumstats_obj : object, optional
    Holder of the table (any object with ``_last_shape``). If provided, checks _last_shape attribute
    to skip logging if shape is unchanged. If None, will try to get from log._sumstats_obj.
"""
    # If sumstats_obj not provided, try to get it from log object
    if sumstats_obj is None:
        sumstats_obj = getattr(log, '_sumstats_obj', None)
    # Use the standardized logging method which handles change detection
    log.log_dataframe_shape(sumstats, verbose=verbose, sumstats_obj=sumstats_obj)
    
def check_dataframe_memory_usage(sumstats: pd.DataFrame, log: Log, verbose: bool) -> None:
    """Log DataFrame memory usage in megabytes.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics table.
log : gwaslab_agent.g_Log.Log
    Logger used for messages.
verbose : bool
    Whether to print log messages to stdout.
"""
    memory_in_mb = sumstats.memory_usage().sum()/1024/1024
    try:
        log.write(" -Current Dataframe memory usage: {:.2f} MB".format(memory_in_mb), verbose=verbose)
    except:
        log.warning("Error: cannot get Memory usage...")
