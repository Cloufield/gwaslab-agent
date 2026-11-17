"""L0 common: find external programs (PLINK, bcftools, Rscript, ...) and R packages, and their versions.

The owner of tool detection (ARCHITECTURE.md §3 Ownership); programs run through
:mod:`gwaslab.common.process`.
"""

from __future__ import annotations

import shutil
import sys
from typing import Any, Dict, Mapping, Optional, Sequence

from gwaslab.common.errors import DependencyError
from gwaslab.common.log import Log
from gwaslab.common.process import run_process

#: Seconds a version probe may take.
TOOL_CHECK_TIMEOUT = 5


def tool_version(program: str, *, timeout: float = TOOL_CHECK_TIMEOUT) -> Optional[str]:
    """First line of ``program --version``, or None when the program is missing or fails."""
    try:
        result = run_process([program, "--version"], timeout=timeout)
    except DependencyError:
        return None
    lines = result.output.strip().splitlines()
    return lines[0] if result.ok and lines else None


def r_package_version(package: str, *, r: str = "Rscript", timeout: float = TOOL_CHECK_TIMEOUT) -> Optional[str]:
    """Installed version of an R package, or None when it (or ``r``) is missing."""
    code = f'if (requireNamespace("{package}", quietly = TRUE)) cat(as.character(packageVersion("{package}")))'
    try:
        result = run_process([r, "-e", code], timeout=timeout, merge_stderr=False)
    except DependencyError:
        return None
    version = result.output.strip()
    return version if result.ok and version else None


def require_tool(program: str, label: str, *, log: Log, verbose: bool = True) -> str:
    """Log the version of a program a function cannot run without.

    Raises
    ------
    DependencyError
        ``program`` is missing or does not answer ``--version``.
    """
    result = run_process([program, "--version"], timeout=TOOL_CHECK_TIMEOUT * 6, check=True)
    version = result.output.strip()
    log.write(f" -{label} version: {version}", verbose=verbose)
    return version


def require_r_package(package: str, *, r: str = "Rscript", log: Log, verbose: bool = True) -> str:
    """Log the version of an R package a function cannot run without.

    Raises
    ------
    DependencyError
        The package is not installed for ``r``.
    """
    version = r_package_version(package, r=r, timeout=TOOL_CHECK_TIMEOUT * 6)
    if version is None:
        raise DependencyError(f"R package {package} is not installed for {r}",
                              hint_command=f'{r} -e \'install.packages("{package}")\'')
    log.write(f" -{package} version: {version}", verbose=verbose)
    return version


def _locate(name: str, arguments: Mapping[str, Any]) -> Optional[str]:
    """Path of a tool: the function argument of that name, else the usual executable on PATH."""
    given = arguments.get(name)
    if given:
        return str(given)
    if name == "python":
        return sys.executable or shutil.which("python3") or shutil.which("python")
    if name == "r":
        return shutil.which("Rscript") or shutil.which("R")
    return shutil.which(name)


def check_tools(tools: Sequence[str], arguments: Mapping[str, Any], *, log: Log,
                verbose: bool = True) -> Dict[str, Dict[str, Optional[str]]]:
    """Log availability and version of the tools a function uses; never raises.

    Parameters
    ----------
    tools : sequence of str
        Program names (``"plink2"``, ``"bcftools"``, ``"r"``, ``"python"``), or ``"r:Package"``
        for an R package. A function argument of the same name (``plink2="..."``) gives its path.
    arguments : mapping
        The calling function's arguments.

    Returns
    -------
    dict
        Tool → ``{"available", "path", "version"}``.
    """
    results: Dict[str, Dict[str, Optional[str]]] = {}
    for tool in tools:
        if tool.lower().startswith("r:"):
            package = tool.split(":", 1)[1]
            r = _locate("r", arguments)
            version = r_package_version(package, r=r) if r else None
            if version:
                log.write(f" -R package '{package}' version: {version}", verbose=verbose)
            else:
                log.warning(f" -R package '{package}' is not installed or R was not found", verbose=verbose)
            results[tool] = {"available": version is not None, "path": r, "version": version}
            continue
        name = tool.lower()
        path = _locate(name, arguments)
        version = tool_version(path) if path else None
        if path is None:
            log.warning(f" -{tool} not found in PATH and '{name}' argument not provided", verbose=verbose)
        elif version is None:
            log.write(f" -{tool} found: {path}", verbose=verbose)
        else:
            log.write(f" -{tool} version: {version}", verbose=verbose)
        results[tool] = {"available": path is not None, "path": path, "version": version}
    return results
