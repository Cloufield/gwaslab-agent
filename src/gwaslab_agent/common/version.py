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

def gwaslab_info() -> Dict[str, str]:
    """Return version meta information.
"""
    dic: Dict[str, str] = {
       "version":"5.0.0",
       "release_date":"20261123"
    }
    return dic   

## External tool checks moved to gwaslab_agent.extension
