"""L4 api: I/O ops that create objects from files."""

from __future__ import annotations

from typing import Any

from gwaslab.common.registry import op
from gwaslab.sumstats.sumstats import Sumstats


@op(group="io", input="none", output="sumstats", params_from=Sumstats.__init__)
def load(path: str, fmt: str = "auto", **kwargs: Any) -> Sumstats:
    """Load summary statistics from a file into a Sumstats object.

Parameters
----------
path : str
    Input file (text, gzip-compressed text or other formats readable with ``fmt``).
fmt : str
    Formatbook format name (``gwaslab list formats``) or ``auto``.
"""
    return Sumstats(path, fmt=fmt, **kwargs)
