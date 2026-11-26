"""Readers for GWASLab rsID lookup stores."""

from __future__ import annotations

import pandas as pd

from gwaslab_agent.common.extras import missing_extra


def open_rsid_store(path, mode="r", **options):
    """Open the per-chromosome PyTables store containing rsID lookup groups."""
    try:
        return pd.HDFStore(path, mode=mode, **options)
    except ImportError as exc:
        raise missing_extra("tables") from exc


def rsid_group_key(group: int) -> str:
    """Return the on-disk key for one rsID modulo group."""
    return f"group_{group}"


def read_rsid_group(path, group: int) -> pd.DataFrame | None:
    """Read one rsID lookup group if it is present."""
    with open_rsid_store(path) as store:
        key = rsid_group_key(group)
        return store[key] if key in store else None
