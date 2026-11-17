from typing import Optional, List, Callable, Any
import time
from functools import wraps
import inspect

from gwaslab.common.log import Log
from gwaslab.common.version import _get_version
from gwaslab.common.tools import check_tools as _check_tools



def log_step_start(start_to_msg: str,
                   bound_kwargs: inspect.BoundArguments,
                   check_tools: Optional[List[str]],
                   *,
                   log: Log,
                   verbose: bool) -> None:
    """Log the start of a step: start message, threads, reference paths, tool checks.
"""
    # Log start message first
    log.log_operation_start(start_to_msg, version=_get_version(), verbose=verbose)
    
    # Log thread information after operation start
    threads = bound_kwargs.arguments.get('threads', None)
    if threads is not None:
        log.write(" -Number of threads/cores to use: {}".format(threads), verbose=verbose)
    
    # Log reference paths after operation start
    ref_vcf = bound_kwargs.arguments.get('ref_vcf', None)
    ref_fasta = bound_kwargs.arguments.get('ref_fasta', None)
    ref_tsv = bound_kwargs.arguments.get('ref_tsv', None)
    if ref_vcf is not None:
        log.write(" -Reference VCF: {}".format(ref_vcf), verbose=verbose)
    if ref_fasta is not None:
        log.write(" -Reference FASTA: {}".format(ref_fasta), verbose=verbose)
    if ref_tsv is not None:
        log.write(" -Reference TSV: {}".format(ref_tsv), verbose=verbose)
    
    # Check tools if specified
    if check_tools:
        _check_tools(check_tools, bound_kwargs.arguments, log=log, verbose=verbose)


def log_step_finish(finished_msg: str, start_time: float, *, log: Log, verbose: bool) -> None:
    """Log the elapsed time since ``start_time`` and the finish message of a step.
"""
    # Calculate elapsed time
    elapsed_time = time.time() - start_time
    
    # Log finish message with timing
    log.write(f" -Time taken: {elapsed_time:.3f}s", verbose=verbose)
    log.log_operation_finish(finished_msg, verbose=verbose)


def with_logging(start_to_msg: str,
                 finished_msg: str,
                 check_tools: Optional[List[str]] = None,
                 ) -> Callable:
    """Decorator that logs start, finish and elapsed time of a function.

Parameters
----------
start_to_msg : str
    Message describing the operation start.
finished_msg : str
    Message describing the operation completion.
check_tools : list or None, default None
    Tools to check for availability and version before execution
    (see :func:`gwaslab.common.tools.check_tools`).

Notes
-----
    ``log`` and ``verbose`` are read from the wrapped function's arguments.
    Threads and reference paths (``threads``, ``ref_vcf``, ``ref_fasta``,
    ``ref_tsv``) are logged when present. Column requirements are the op's
    ``needs`` (checked by ``@op``); data fixes belong to QC ops.
"""
    if check_tools is None:
        check_tools = []

    def decorator(func: Callable) -> Callable:
        @wraps(func)
        def wrapper(*args: Any, **kwargs: Any) -> Any:
            sig = inspect.signature(func)
            bound_kwargs = sig.bind(*args, **kwargs)
            bound_kwargs.apply_defaults()
            log = bound_kwargs.arguments.get('log', Log())
            verbose = bound_kwargs.arguments.get('verbose', True)
            start_time = time.time()
            log_step_start(start_to_msg, bound_kwargs, check_tools, log=log, verbose=verbose)
            result = func(*args, **kwargs)
            log_step_finish(finished_msg, start_time, log=log, verbose=verbose)
            return result
        return wrapper
    return decorator
