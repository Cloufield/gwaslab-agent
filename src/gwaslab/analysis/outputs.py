"""L3 analysis: write op results to ``out`` (ARCHITECTURE.md §4.1 output kinds)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def write_table(table: pd.DataFrame, out: Path | str) -> Path:
    """Write a result table; the format follows the extension of ``out``.

    Parameters
    ----------
    table : pandas.DataFrame
        Table to write.
    out : Path or str
        ``.parquet`` writes Parquet; anything else (``.tsv``, ``.tsv.gz``, ``.txt``) writes
        tab-separated text, compressed when the name ends in ``.gz``.

    Returns
    -------
    Path
        The written path.
    """
    path = Path(out)
    if path.parent != Path(""):
        path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".parquet":
        table.to_parquet(path, index=False)
    else:
        table.to_csv(path, sep="\t", index=False)
    return path


def read_table(path: Path | str) -> pd.DataFrame:
    """Read a table written by :func:`write_table` (Parquet by extension, else tab-separated)."""
    path = Path(path)
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path, sep="\t")
