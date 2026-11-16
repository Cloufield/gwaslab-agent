"""Interim (§8 steps 4-5) step decorator for L2/L3 functions not yet in the §5.3 shape.

Adds build normalisation, species, column, dtype and shape checks and QC/harmonize metadata
records around the logging of ``common/decorators``. ``qc/`` itself uses
``gwaslab.common.decorators.with_logging``; this module goes when the other groups have
moved their functions to the §5.3 shape. It never imports ``gwaslab.sumstats``: an object
holding sumstats is recognised by its ``data`` and ``meta`` attributes.
"""
from datetime import datetime
from typing import Optional, List, Tuple, Union, Callable, Any
import time
from functools import wraps
import inspect

import pandas as pd

from gwaslab.common.log import Log
from gwaslab.common.decorators import log_step_start, log_step_finish
from gwaslab.schema.build import _process_build, check_species_compatibility
from gwaslab.schema.columns import check_arg, check_col
from gwaslab.schema.dtypes import check_dataframe_shape, verify_datatype


def _is_sumstats_object(value: Any) -> bool:
    """True for an object that holds a sumstats table in ``.data`` and metadata in ``.meta``."""
    return isinstance(getattr(value, "data", None), pd.DataFrame) and isinstance(getattr(value, "meta", None), dict)


def _record_step(sumstats_obj: Any, section: str, step_name: str, params: dict) -> None:
    """Mark ``step_name`` as performed in ``meta["gwaslab"]["qc_and_harmonization_status"][section]``."""
    steps = sumstats_obj.meta.get("gwaslab", {}).get("qc_and_harmonization_status", {}).get(section, {})
    step = steps.get(step_name)
    if step is None:
        return
    step["performed"] = True
    step["last_executed"] = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    step["parameters_used"] = params


def with_logging(start_to_msg: str, 
                 finished_msg: str,
                 start_function: Optional[str] = None,
                 start_cols: Optional[List[Union[str, Tuple[str, ...], List[str]]]] = None,
                 must_kwargs: Optional[List[str]] = None,
                 show_shape: bool = True,
                 check_dtype: bool = False,
                 fix: bool = True,
                 required_species: Optional[Union[str, List[str]]] = None,
                 check_tools: Optional[List[str]] = None,
                 meta_step: Optional[str] = None,
                 meta_section: str = "qc",
                 on_missing_cols: str = "raise",
                 record_params: Optional[List[str]] = None,
                 ) -> Callable:
    """Decorator to add standardized logging, argument checks, and optional dtype
    verification to QC/processing functions.

Parameters
----------
start_to_msg : str
    Message describing the operation start.
finished_msg : str
    Message describing the operation completion.
start_function : str or None, default None
    Function label used in logs when reporting missing columns or args.
start_cols : list or None, default None
    Required columns to check in the input DataFrame prior to execution.
must_kwargs : list or None, default None
    Argument names that must be provided (non-None) for the wrapped func.
show_shape : bool, default True
    Log DataFrame shape before and after the function call when available.
check_dtype : bool, default False
    If True, verify dtypes for `start_cols` using `check_datatype_for_cols`.
fix : bool, default True
    If True and `check_dtype` is enabled, attempt dtype fixes where possible.
required_species : str or list or None, default None
    Required species name(s) for the operation. If provided, checks species compatibility
    before executing the function. Can be a single string (e.g., "homo sapiens") or a list
    of strings for multiple allowed species.
check_tools : list or None, default None
    List of tools to check for availability and version. Supported: "python", "r", "plink", "plink2",
    "tabix", "bcftools", "scdrs", or any other command-line tool name.
    - For "r": checks the "r" argument from function call, or searches for "R"/"Rscript" in PATH
    - For R packages: use format "r:PackageName" (e.g., "r:TwoSampleMR", "r:susieR") to check if
    the R package is installed and get its version
    - For "python": checks the "python" argument, or uses sys.executable, or searches for "python3"/"python" in PATH
    - For "plink"/"plink2": checks the "plink"/"plink2" argument, or searches PATH
    - For "tabix", "bcftools", "scdrs": checks the corresponding argument, or searches PATH
    - Other tools: searches PATH and checks version with --version flag
    All tools are checked for both availability and version information.
meta_step : str or None, default None
    If set, record this QC/harmonize sub-step in object metadata after successful execution.
meta_section : str, default "qc"
    Metadata section for ``meta_step``: "qc" or "harmonize".
on_missing_cols : str, default "raise"
    "raise" to raise ValueError when required columns are missing; "skip" to return unchanged data with a warning.
record_params : list or None
    Bound argument names to store in step parameters_used metadata.
    Behavior
    --------
    - Logs references (threads, VCF/FASTA/TSV) and start/end messages.
    - Validates required args and columns; skips execution if columns missing.
    - Optionally checks DataFrame dtypes and applies fixes.
    - Optionally checks species compatibility if `required_species` is provided.
    - Optionally checks tool availability (Python, R, and other tools) before execution.
    - Preserves original function metadata via `functools.wraps`.
"""
    if fix ==True:
        check_dtype=True
    if start_cols is None:
        start_cols = []
    if must_kwargs is None:
        must_kwargs = []
    if check_tools is None:
        check_tools = []
    if check_tools is None:
        check_tools = []
    if record_params is None:
        record_params = []
    if start_function is None:
        start_function = "this step"

    def _record_meta_step(sumstats_obj: Any, bound_kwargs: inspect.BoundArguments) -> None:
        if meta_step is None or sumstats_obj is None:
            return
        params = {}
        for key in record_params:
            if key in bound_kwargs.arguments:
                val = bound_kwargs.arguments[key]
                if isinstance(val, (str, int, float, bool)) or val is None:
                    params[key] = val
        try:
            _record_step(sumstats_obj, meta_section, meta_step, params)
        except (AttributeError, KeyError, TypeError) as exc:
            log_ref = bound_kwargs.arguments.get("log") or Log()
            verbose_ref = bound_kwargs.arguments.get("verbose", True)
            log_ref.warning(
                f"Failed to update metadata for step '{meta_step}': {exc}",
                verbose=verbose_ref,
            )

    def decorator(func: Callable) -> Callable:
        @wraps(func)  # This preserves the original function's metadata including __doc__
        def wrapper(*args: Any, **kwargs: Any) -> Any:
            sig = inspect.signature(func)
            bound_kwargs = sig.bind(*args, **kwargs)
            bound_kwargs.apply_defaults()
            log = bound_kwargs.arguments.get('log') or Log()
            verbose = bound_kwargs.arguments.get('verbose', True)
            
            #############################################################################################

            insumstats = bound_kwargs.arguments.get('insumstats', None)
            if insumstats is None:
                sumstats = bound_kwargs.arguments.get('sumstats', None)
            else:
                sumstats = insumstats
            #############################################################################################

            if "build" in bound_kwargs.arguments:
                bound_kwargs.arguments["build"] = _process_build(bound_kwargs.arguments["build"], log=log, verbose=verbose)
                args = bound_kwargs.args
                kwargs = bound_kwargs.kwargs

            # Record start time for timing
            start_time = time.time()
            
            log_step_start(start_to_msg, bound_kwargs, check_tools, log=log, verbose=verbose)
            
            # must_arg can not be None
            #############################################################################################
            is_kwargs_valid = True
            for key in must_kwargs:
                value = bound_kwargs.arguments.get(key,None)
                is_kwargs_valid = is_kwargs_valid & check_arg(log, verbose, key, value, start_function)
            if is_kwargs_valid==False:
                raise ValueError("{} must be provided.".format(must_kwargs))

            #############################################################################################
            # Try to find Sumstats object instance for shape/memory tracking
            # Since functions now take sumstats_obj as first parameter, args[0] should be the Sumstats object
            sumstats_obj = None
            # First argument holding sumstats (most common case)
            if args and _is_sumstats_object(args[0]):
                sumstats_obj = args[0]
            # Fallback: the object registered on the log
            if sumstats_obj is None:
                sumstats_obj = getattr(log, '_sumstats_obj', None)
            # Fallback: any argument holding sumstats
            if sumstats_obj is None:
                for value in bound_kwargs.arguments.values():
                    if _is_sumstats_object(value):
                        sumstats_obj = value
                        break
            
            # Check species compatibility if required_species is specified
            if required_species is not None:
                # Try to extract species from various sources
                species = bound_kwargs.arguments.get('species', None)
                
                # If species not in kwargs, try to get from Sumstats object
                if species is None and sumstats_obj is not None:
                    try:
                        species = sumstats_obj.meta.get("gwaslab", {}).get("species", None)
                    except (AttributeError, KeyError):
                        pass
                
                # Use function name as operation name if start_function not provided
                operation_name = start_function if start_function is not None else func.__name__
                
                # Check species compatibility
                check_species_compatibility(
                    species=species,
                    required_species=required_species,
                    operation_name=operation_name,
                    log=log,
                    verbose=verbose
                )
            
            # Extract sumstats DataFrame from sumstats_obj if sumstats is None
            if sumstats is None and sumstats_obj is not None:
                sumstats = getattr(sumstats_obj, "data", None)
            
            if sumstats is not None:
                # check sumstats shape, columns
                initial_shape = None
                if show_shape:
                    initial_shape = (len(sumstats), len(sumstats.columns))
                    check_dataframe_shape(sumstats=sumstats, 
                                        log=log, 
                                        verbose=verbose,
                                        sumstats_obj=sumstats_obj)  
                
                is_enough_col = check_col(sumstats.columns, 
                                        verbose=verbose, 
                                        log=log, 
                                        cols=start_cols, 
                                        function=start_function)
                if check_dtype:
                    if sumstats_obj is not None:
                        check_datatype_for_cols(sumstats_obj=sumstats_obj, cols=start_cols, fix=fix, verbose=verbose, log=log)
                    else:
                        # Fallback: if sumstats_obj not found, create a temporary wrapper or skip
                        log.warning("Cannot update qc_status: Sumstats object not found", verbose=verbose)
                        # For backward compatibility, we could still call with sumstats, but it won't update qc_status
                        pass

                if is_enough_col==True:
                    # Execute the original function
                    result = func(*args, **kwargs)
                    _record_meta_step(sumstats_obj, bound_kwargs)
                else:
                    if on_missing_cols == "raise":
                        function_label = start_function or func.__name__
                        missing_msg = (
                            f"Necessary columns for {function_label} were not detected; "
                            f"required: {start_cols}"
                        )
                        log.error(missing_msg, verbose=verbose)
                        raise ValueError(missing_msg)
                    log.warning(
                        f"Skipping {start_function or func.__name__}: missing required columns",
                        verbose=verbose,
                    )
                    return sumstats
            else:
                # Execute the original function
                result = func(*args, **kwargs)
                _record_meta_step(sumstats_obj, bound_kwargs)

            if sumstats is not None and show_shape:
                final_shape = (len(sumstats), len(sumstats.columns))
                if initial_shape != final_shape:
                    check_dataframe_shape(sumstats=sumstats, log=log, verbose=verbose, sumstats_obj=sumstats_obj)
            
            log_step_finish(finished_msg, start_time, log=log, verbose=verbose)
            
            return result
        return wrapper
    return decorator


def check_datatype_for_cols(
    sumstats_obj: Any,
    cols: Optional[List[str]] = None,
    *,
    log: Log,
    verbose: bool = True,
    fix: bool = False,
    **fix_kwargs: Any
) -> None:
    """Verify dtypes for a specified subset of columns and emit fix suggestions.

Parameters
----------
sumstats_obj : object
    Object holding the table in ``.data`` (and metadata in ``.meta``).
cols : list[str] or None, default None
    Column names to verify. If None, no columns are checked.
log : Log
    Logger used for messages and warnings.
verbose : bool, default True
    Whether to print log messages to stdout.
fix : bool, default False
    If True, attempt to fix incompatible dtypes with the qc fix functions.
**fix_kwargs : dict
    Keyword arguments passed to the fix functions.

Raises
------
ValueError
    Listing the columns whose dtypes are still incompatible.
"""
    from gwaslab.qc.fix_sumstats import fix_allele, fix_chr, fix_id, fix_pos

    sumstats = sumstats_obj.data
    cols = cols or []
    failed = [header for header, dtype in sumstats.dtypes.items()
              if header in cols and verify_datatype(header, dtype) == "F"]
    if not failed:
        return None

    log.warning("Data types were not fixed for : {} ".format(",".join(failed)))
    if fix is True:
        steps = []
        if "CHR" in failed:
            kw = {k: v for k, v in fix_kwargs.items() if k in ["remove"]}
            steps.append(("chr", kw, lambda df, kw=kw: fix_chr(df, chromosomes=getattr(sumstats_obj, "chromosomes", None), log=log, verbose=verbose, **kw)))
        if "POS" in failed:
            kw = {k: v for k, v in fix_kwargs.items() if k in ["remove", "lower_limit", "upper_limit"]}
            steps.append(("pos", kw, lambda df, kw=kw: fix_pos(df, log=log, verbose=verbose, **kw)))
        if set(["EA", "NEA", "REF", "ALT"]) & set(failed):
            kw = {k: v for k, v in fix_kwargs.items() if k in ["remove"]}
            steps.append(("allele", kw, lambda df, kw=kw: fix_allele(df, log=log, verbose=verbose, **kw)))
        if "SNPID" in failed or "rsID" in failed:
            kw = {k: v for k, v in fix_kwargs.items() if k in ["fixprefix", "fixchrpos", "fixid", "fixeanea", "fixeanea_flip", "fixsep", "reversea", "overwrite", "forcefixid"]}
            steps.append(("id", kw, lambda df, kw=kw: fix_id(df, log=log, verbose=verbose, **kw)))
        for step_name, kw, run in steps:
            sumstats_obj.data = run(sumstats_obj.data)
            if _is_sumstats_object(sumstats_obj):
                _record_step(sumstats_obj, "qc", step_name, kw)

        sumstats = sumstats_obj.data
        re_failed = [header for header, dtype in sumstats.dtypes.items()
                     if header in cols and verify_datatype(header, dtype) == "F"]
        if not re_failed:
            log.write(" -Dtype fixes applied successfully for requested columns.", verbose=verbose)
            return None
        log.warning("Some columns still have incompatible dtypes after fixes: {}".format(",".join(re_failed)), verbose=verbose)

    # Suggest manual next steps if fix was False or fixes failed
    if "CHR" in failed:
        log.warning("Consider using Sumstats.fix_chr() to fix CHR dtype", verbose=verbose)
    if "POS" in failed:
        log.warning("Consider using Sumstats.fix_pos() to fix POS dtype", verbose=verbose)
    if ("EA" in failed) or ("NEA" in failed) or ("REF" in failed) or ("ALT" in failed):
        log.warning("Consider using Sumstats.fix_allele() to fix allele dtypes", verbose=verbose)
    if ("SNPID" in failed) or ("rsID" in failed):
        log.warning("Consider using Sumstats.fix_id() to fix ID dtypes", verbose=verbose)

    stats_candidates = [
        "BETA", "SE", "Z", "P", "MLOG10P", "OR", "OR_95L", "OR_95U",
        "HR", "HR_95L", "HR_95U", "CHISQ", "F", "T", "SNPR2", "INFO"
    ]
    bad_stats = [c for c in stats_candidates
                 if c in sumstats.columns and verify_datatype(c, sumstats.dtypes[c]) == "F"]
    for c in bad_stats:
        log.warning("Consider using Sumstats.check_sanity() to check {} statistics".format(c), verbose=verbose)

    if fix is True:
        raise ValueError("Failed to fix dtypes for requested columns: {}".format(",".join(failed)))
    raise ValueError("Please fix dtypes using Sumstats methods (fix_chr, fix_pos, fix_allele, fix_id) for: {}. If statistics columns are present, consider Sumstats.check_sanity().".format(",".join(failed)))
