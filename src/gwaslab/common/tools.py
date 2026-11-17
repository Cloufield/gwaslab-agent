"""L0 common: find external programs (PLINK, bcftools, Rscript, ...) and R packages, and their versions.

The owner of tool detection (ARCHITECTURE.md §3 Ownership); programs run through
:mod:`gwaslab.common.process`.
"""

from __future__ import annotations

from typing import Optional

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
