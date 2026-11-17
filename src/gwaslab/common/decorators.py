from typing import Optional, List, Callable, Any, Dict
import time
import os
import sys
import shutil
import subprocess
import numpy as np
from functools import wraps
import inspect

from gwaslab.common.log import Log
from gwaslab.common.version import _get_version
from gwaslab.common.tools import _checking_r_version
from gwaslab.common.tools import _check_tool_availability
from gwaslab.common.tools import _checking_plink_version

# Constants for tool checking
TOOL_CHECK_TIMEOUT = 5
SUPPORTED_SPECIAL_TOOLS = ["python", "r", "plink", "plink2", "tabix", "bcftools", "scdrs"]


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
        log.log_threads(threads, verbose=verbose)
    
    # Log reference paths after operation start
    ref_vcf = bound_kwargs.arguments.get('ref_vcf', None)
    ref_fasta = bound_kwargs.arguments.get('ref_fasta', None)
    ref_tsv = bound_kwargs.arguments.get('ref_tsv', None)
    if ref_vcf is not None:
        log.log_reference_path("VCF", ref_vcf, verbose=verbose)
    if ref_fasta is not None:
        log.log_reference_path("FASTA", ref_fasta, verbose=verbose)
    if ref_tsv is not None:
        log.log_reference_path("TSV", ref_tsv, verbose=verbose)
    
    # Check tools if specified
    if check_tools:
        check_tools_availability(check_tools, bound_kwargs, log, verbose)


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
    (see ``check_tools_availability``).

Notes
-----
    ``log`` and ``verbose`` are read from the wrapped function's arguments.
    Threads and reference paths (``threads``, ``ref_vcf``, ``ref_fasta``,
    ``ref_tsv``) are logged when present. Sumstats-aware checks (columns,
    dtypes, build, species, shape, metadata) are in ``gwaslab.qc.decorators``.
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


###############################################################################################################
# Tool Checking Functions
###############################################################################################################

def check_tools_availability(check_tools: List[str], bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Dict[str, Optional[str]]]:
    """Check availability and version of required tools for downstream analysis.
    
Parameters
----------
check_tools : list
    List of tool names to check (e.g., ["python", "r", "plink", "tabix", "scdrs", "r:TwoSampleMR"]).
    Tool names can match parameter names (e.g., "r", "python", "plink", "plink2", "tabix", "scdrs").
    For R packages, use format "r:PackageName" (e.g., "r:TwoSampleMR", "r:susieR").
bound_kwargs : BoundArguments
    Bound arguments from function signature inspection.
log : Log
    Logger instance.
verbose : bool
    Whether to print log messages.
Returns
-------
dict
    Dictionary with tool names as keys and dicts with "available", "path", and "version" as values.
"""
    results = {}
    generic_tools = []
    
    for tool in check_tools:
        # Check if this is an R package specification (format: "r:PackageName")
        if tool.lower().startswith("r:") and ":" in tool:
            package_name = tool.split(":", 1)[1]
            result = _check_r_package(package_name, bound_kwargs, log, verbose)
            results[tool] = result
        else:
            tool_lower = tool.lower()
            
            if tool_lower in SUPPORTED_SPECIAL_TOOLS:
                # Handle special tools with custom logic
                result = _check_special_tool(tool_lower, bound_kwargs, log, verbose)
                results[tool] = result
            else:
                # Generic tools - check in batch later
                generic_tools.append(tool)
    
    # Check generic tools using existing function
    if generic_tools:
        generic_results = _check_generic_tools(generic_tools, log, verbose)
        results.update(generic_results)
    
    return results


def _check_special_tool(tool_name: str, bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Optional[str]]:
    """Check a special tool (python, r, plink, etc.) with custom logic.
"""
    tool_checkers = {
        "python": _check_python_tool,
        "r": _check_r_tool,
        "plink": lambda kwargs, log, verbose: _check_plink_tool("plink", kwargs, log, verbose),
        "plink2": lambda kwargs, log, verbose: _check_plink_tool("plink2", kwargs, log, verbose),
        "tabix": lambda kwargs, log, verbose: _check_generic_path_tool("tabix", kwargs, log, verbose),
        "bcftools": lambda kwargs, log, verbose: _check_generic_path_tool("bcftools", kwargs, log, verbose),
        "scdrs": lambda kwargs, log, verbose: _check_generic_path_tool("scdrs", kwargs, log, verbose),
    }
    
    checker = tool_checkers.get(tool_name)
    if checker:
        return checker(bound_kwargs, log, verbose)
    
    # Fallback to generic check
    return _check_generic_path_tool(tool_name, bound_kwargs, log, verbose)


def _check_python_tool(bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Optional[str]]:
    """Check Python availability and version.
"""
    result = {"available": False, "path": None, "version": None}
    
    # Try to get Python path from arguments, sys.executable, or PATH
    python_path = bound_kwargs.arguments.get("python", None)
    if python_path is None:
        python_path = sys.executable
    if python_path is None:
        python_path = shutil.which("python3") or shutil.which("python")
    
    if not python_path:
        log.warning(" -Python not found in PATH and 'python' argument not provided", verbose=verbose)
        return result
    
    result["path"] = python_path
    result["available"] = True
    
    # Get version
    version = _get_tool_version(python_path, log, verbose, "Python")
    result["version"] = version
    
    return result


def _check_r_tool(bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Optional[str]]:
    """Check R availability and version.
"""
    result = {"available": False, "path": None, "version": None}
    
    # Try to get R path from arguments or PATH
    r_path = bound_kwargs.arguments.get("r", None)
    if r_path is None:
        r_path = shutil.which("R") or shutil.which("Rscript")
    
    if not r_path:
        log.warning(" -R not found in PATH and 'r' argument not provided", verbose=verbose)
        return result
    
    result["path"] = r_path
    result["available"] = True
    
    # Use existing R version checking function
    try:
        _checking_r_version(r_path, log=log, verbose=verbose)
        # Also extract version for result dict
        version = _get_tool_version(r_path, log, verbose, "R", silent=True)
        result["version"] = version
    except Exception as e:  # noqa: BLE001 — tool probe: any failure is reported as a warning
        log.warning(f" -R found at {r_path} but version check failed: {e}", verbose=verbose)
    
    return result


def _check_r_package(package_name: str, bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Optional[str]]:
    """Check if an R package is installed and get its version.
    
Parameters
----------
package_name : str
    Name of the R package to check (e.g., "TwoSampleMR", "susieR").
bound_kwargs : BoundArguments
    Bound arguments from function signature inspection.
log : Log
    Logger instance.
verbose : bool
    Whether to print log messages.
Returns
-------
dict
    Dictionary with "available", "path" (R path), and "version" keys.
"""
    result = {"available": False, "path": None, "version": None}
    
    # First, get R path (required for checking packages)
    r_path = bound_kwargs.arguments.get("r", None)
    if r_path is None:
        r_path = shutil.which("R") or shutil.which("Rscript")
    
    if not r_path:
        log.warning(
            f" -R package '{package_name}' cannot be checked: R not found in PATH and 'r' argument not provided",
            verbose=verbose
        )
        return result
    
    result["path"] = r_path
    
    # Create temporary R script to check package version
    temp_r = None
    try:
        # Create a unique temporary file
        temp_r = f"_gwaslab_r_pkg_check_{package_name}_{np.random.randint(1, 99999999)}.R"
        
        # Write R script to check package version
        rscript = f'''if (!requireNamespace("{package_name}", quietly = TRUE)) {{
    cat("PACKAGE_NOT_INSTALLED")
    quit(status=1)
}} else {{
    cat(as.character(packageVersion("{package_name}")))
}}'''
        
        with open(temp_r, "w") as f:
            f.write(rscript)
        
        # Run R script
        try:
            output = subprocess.check_output(
                f"{r_path} {temp_r}",
                stderr=subprocess.STDOUT,
                shell=True,
                text=True,
                timeout=TOOL_CHECK_TIMEOUT
            )
            version = output.strip()
            
            if version and version != "PACKAGE_NOT_INSTALLED":
                result["available"] = True
                result["version"] = version
                log.write(f" -R package '{package_name}' version: {version}", verbose=verbose)
            else:
                log.warning(f" -R package '{package_name}' is not installed", verbose=verbose)
        except subprocess.CalledProcessError:
            log.warning(f" -R package '{package_name}' is not installed", verbose=verbose)
        except subprocess.TimeoutExpired:
            log.warning(f" -R package '{package_name}' version check timed out", verbose=verbose)
        except Exception as e:  # noqa: BLE001 — tool probe: any failure is reported as a warning
            log.warning(f" -R package '{package_name}' check failed: {e}", verbose=verbose)
    
    finally:
        # Clean up temporary file
        if temp_r and os.path.exists(temp_r):
            try:
                os.remove(temp_r)
            except OSError:
                pass  # Ignore cleanup errors
    
    return result


def _check_plink_tool(tool_name: str, bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Optional[str]]:
    """Check PLINK or PLINK2 availability and version.
"""
    result = {"available": False, "path": None, "version": None}
    
    # Get PLINK path from arguments or PATH
    plink_path = bound_kwargs.arguments.get(tool_name, None)
    if plink_path is None:
        plink_path = shutil.which(tool_name)
    
    if not plink_path:
        log.warning(
            f" -{tool_name.upper()} not found in PATH and '{tool_name}' argument not provided", 
            verbose=verbose
        )
        return result
    
    result["path"] = plink_path
    result["available"] = True
    
    # Use existing PLINK version checking function
    try:
        if tool_name == "plink":
            _checking_plink_version(plink=plink_path, log=log, verbose=verbose)
        else:
            _checking_plink_version(plink2=plink_path, log=log, verbose=verbose)
        # Also extract version for result dict
        version = _get_tool_version(plink_path, log, verbose, tool_name.upper(), silent=True)
        result["version"] = version
    except Exception as e:  # noqa: BLE001 — tool probe: any failure is reported as a warning
        log.warning(
            f" -{tool_name.upper()} found at {plink_path} but version check failed: {e}", 
            verbose=verbose
        )
    
    return result


def _check_generic_path_tool(tool_name: str, bound_kwargs: inspect.BoundArguments, log: Log, verbose: bool) -> Dict[str, Optional[str]]:
    """Check a generic tool that may have a parameter or fall back to PATH.
"""
    result = {"available": False, "path": None, "version": None}
    
    # Try to get tool path from arguments or PATH
    tool_path = bound_kwargs.arguments.get(tool_name, None)
    if tool_path is None:
        tool_path = shutil.which(tool_name)
    
    if not tool_path:
        log.warning(
            f" -{tool_name} not found in PATH and '{tool_name}' argument not provided", 
            verbose=verbose
        )
        return result
    
    result["path"] = tool_path
    result["available"] = True
    
    # Get version
    version = _get_tool_version(tool_path, log, verbose, tool_name)
    result["version"] = version
    
    return result


def _check_generic_tools(tool_names: List[str], log: Log, verbose: bool) -> Dict[str, Dict[str, Optional[str]]]:
    """Check generic tools using the existing batch checking function.
"""
    try:
        return _check_tool_availability(tools=tuple(tool_names), log=log, verbose=verbose)
    except Exception as e:  # noqa: BLE001 — tool probe: any failure is reported as a warning
        log.warning(f" -Tool availability check failed: {e}", verbose=verbose)
        # Return unavailable results for all tools
        return {
            tool: {"available": False, "path": None, "version": None}
            for tool in tool_names
        }


def _get_tool_version(tool_path: str, log: Log, verbose: bool, tool_display_name: str, silent: bool = False) -> Optional[str]:
    """Get version information for a tool by running --version command.
    
Parameters
----------
tool_path : str
    Path to the tool executable.
log : Log
    Logger instance.
verbose : bool
    Whether to print log messages.
tool_display_name : str
    Display name for the tool in log messages.
silent : bool, default False
    If True, don't log messages (useful when another function already logged).
Returns
-------
str or None
    Version string or None if version check failed.
"""
    try:
        output = subprocess.check_output(
            f"{tool_path} --version",
            stderr=subprocess.STDOUT,
            shell=True,
            text=True,
            timeout=TOOL_CHECK_TIMEOUT
        )
        version_line = output.strip().splitlines()[0] if output else ""
        
        if not silent:
            log.write(f" -{tool_display_name} version: {version_line}", verbose=verbose)
        
        return version_line
    except subprocess.TimeoutExpired:
        if not silent:
            log.warning(
                f" -{tool_display_name} version check timed out", 
                verbose=verbose
            )
        return None
    except Exception as e:  # noqa: BLE001 — tool probe: any failure is reported as a warning
        if not silent:
            log.warning(
                f" -{tool_display_name} found at {tool_path} but version check failed: {e}", 
                verbose=verbose
            )
        return None
