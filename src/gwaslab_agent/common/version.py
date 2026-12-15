import tomllib
from functools import lru_cache
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Dict, Optional
from gwaslab_agent.common.log import Log
import sys

def _show_version(log: Optional[Log] = None) -> None:
    """Show version when loading sumstats.
"""
    if log is None:
        log = Log()
    log.write("GWASLab v{} https://cloufield.github.io/gwaslab-agent/".format(gwaslab_info()["version"]))
    log.write("(C) 2022-2026, Yunye He, Kamatani Lab, GPL-3.0 license, gwaslab@gmail.com")
    log.write(f"Python version: {sys.version}")

def _get_version() -> str:
    """Return short version string like v3.4.33.
"""
    return "v{}".format(gwaslab_info()["version"])

@lru_cache(maxsize=1)
def _package_version() -> str:
    """Version from ``pyproject.toml``, its only source: the installed distribution metadata,
    else, in a source checkout without an install, ``pyproject.toml`` itself."""
    try:
        return version("gwaslab-agent")
    except PackageNotFoundError:
        pyproject = Path(__file__).resolve().parents[3] / "pyproject.toml"
        if pyproject.is_file():
            return tomllib.loads(pyproject.read_text(encoding="utf-8"))["project"]["version"]
        return "unknown"


def gwaslab_info() -> Dict[str, str]:
    """Return version meta information.
"""
    return {"version": _package_version()}

## External tool checks moved to gwaslab_agent.extension
