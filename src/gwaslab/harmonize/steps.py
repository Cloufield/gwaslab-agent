"""L2 harmonize: step decorator (logging, required arguments and columns) for DataFrame functions."""

from __future__ import annotations

import inspect
import time
from functools import wraps
from typing import Any, Callable, List, Optional

import pandas as pd

from gwaslab.common.decorators import log_step_finish, log_step_start
from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.schema.build import _process_build
from gwaslab.schema.columns import check_arg, check_col


def resolve_mapper(
    sumstats: pd.DataFrame,
    mapper: Optional[ChromosomeMapper],
    *,
    chrom: str = "CHR",
    species: str = "homo sapiens",
    build: Optional[str] = None,
    log: Log,
    verbose: bool = True,
) -> ChromosomeMapper:
    """Return ``mapper``, or a new one with the chromosome notation detected from ``sumstats``.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics; ``chrom`` is used to detect the notation.
mapper : ChromosomeMapper or None
    Mapper supplied by the caller (the L4 op passes the object's mapper).
chrom : str
    Chromosome column.
species : str
    Species of a new mapper.
build : str, optional
    Genome build of a new mapper.
log : Log
    Logger.
verbose : bool
    Write progress to the log.
"""
    if mapper is not None:
        return mapper
    mapper = ChromosomeMapper(species=species, build=build, log=log, verbose=verbose)
    if chrom in sumstats.columns and not sumstats.empty:
        try:
            mapper.detect_sumstats_format(sumstats[chrom])
        except (ValueError, TypeError, KeyError):
            pass
    return mapper


def harmonize_step(
    start_to_msg: str,
    finished_msg: str,
    *,
    start_cols: Optional[List[str]] = None,
    start_function: Optional[str] = None,
    must_kwargs: Optional[List[str]] = None,
    on_missing_cols: str = "raise",
    check_tools: Optional[List[str]] = None,
) -> Callable:
    """Wrap a harmonize function that takes ``sumstats: pd.DataFrame`` first.

    Logs start, finish, elapsed time and shape changes; normalises a ``build`` argument;
    checks ``must_kwargs`` (non-empty) and ``start_cols`` (present in ``sumstats``).
    Missing columns raise ``ValueError`` or, with ``on_missing_cols="skip"``, return
    ``sumstats`` unchanged with a warning. Meta and status records are written by the L4
    op, never here.

Parameters
----------
start_to_msg : str
    Message describing the operation start.
finished_msg : str
    Message describing the operation completion.
start_cols : list of str, optional
    Columns that must be present in ``sumstats``.
start_function : str, optional
    Label used in messages about missing columns or arguments.
must_kwargs : list of str, optional
    Arguments that must be given (non-None, non-empty).
on_missing_cols : {"raise", "skip"}
    Behaviour when ``start_cols`` are missing.
check_tools : list of str, optional
    Tools whose availability and version are logged at start.
"""
    start_cols = list(start_cols or [])
    must_kwargs = list(must_kwargs or [])
    label = start_function or "this step"

    def decorator(func: Callable) -> Callable:
        sig = inspect.signature(func)

        @wraps(func)
        def wrapper(*args: Any, **kwargs: Any) -> Any:
            bound = sig.bind(*args, **kwargs)
            bound.apply_defaults()
            log = bound.arguments["log"]
            verbose = bound.arguments.get("verbose", True)
            if bound.arguments.get("build") is not None:
                bound.arguments["build"] = _process_build(bound.arguments["build"], log=log, verbose=verbose)
            start = time.time()
            log_step_start(start_to_msg, bound, check_tools, log=log, verbose=verbose)
            ok = True
            for key in must_kwargs:
                ok = check_arg(log, verbose, key, bound.arguments.get(key), label) and ok
            if not ok:
                raise ValueError("{} must be provided.".format(must_kwargs))
            sumstats = bound.arguments.get("sumstats")
            if isinstance(sumstats, pd.DataFrame):
                shape = sumstats.shape
                log.log_dataframe_shape(sumstats, verbose=verbose, sumstats_obj=None)
                if not check_col(sumstats.columns, verbose=verbose, log=log, cols=start_cols, function=label):
                    if on_missing_cols == "raise":
                        msg = f"Necessary columns for {label} were not detected; required: {start_cols}"
                        log.error(msg, verbose=verbose)
                        raise ValueError(msg)
                    log.warning(f"Skipping {label}: missing required columns", verbose=verbose)
                    return sumstats
            else:
                shape = None
            result = func(*bound.args, **bound.kwargs)
            out = result[0] if isinstance(result, tuple) else result
            if shape is not None and isinstance(out, pd.DataFrame) and out.shape != shape:
                log.log_dataframe_shape(out, verbose=verbose, sumstats_obj=None)
            log_step_finish(finished_msg, start, log=log, verbose=verbose)
            return result

        return wrapper

    return decorator


def resolve_reference(
    ref_path: Optional[Any],
    ref_name: Optional[str],
    *,
    log: Log,
    verbose: bool = True,
    required: bool = True,
) -> Optional[str]:
    """Return the reference file path from exactly one of ``ref_path`` or ``ref_name``.

Parameters
----------
ref_path : path-like, optional
    Reference file given as a path.
ref_name : str, optional
    Reference registry name, resolved with ``gwaslab.reference.download.get_path``.
log : Log
    Logger.
verbose : bool
    Write progress to the log.
required : bool
    Raise ``ValueError`` when neither is given; otherwise return ``None``.
"""
    if ref_path is not None and ref_name is not None:
        raise ValueError("Give either ref_path or ref_name, not both.")
    if ref_path is not None:
        return str(ref_path)
    if ref_name is not None:
        from gwaslab.reference.download import get_path

        return str(get_path(ref_name, log=log, verbose=verbose, raise_on_missing=True))
    if required:
        raise ValueError("A reference is required: give ref_path or ref_name.")
    return None
