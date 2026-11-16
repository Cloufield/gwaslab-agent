"""The only place DataFrames change library (ARCHITECTURE.md §7.1).

Functions keep pandas at their boundaries and may use polars inside:
``to_polars`` → polars expressions → ``to_pandas``. Both directions go through Arrow, so
numeric columns convert without copying; string columns copy unless pandas holds them as
``string[pyarrow]``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    import polars as pl


def to_polars(df: pd.DataFrame, *, keep_index: bool = False) -> "pl.DataFrame":
    """Convert a pandas DataFrame to polars.

    Parameters
    ----------
    df : pd.DataFrame
        Input table.
    keep_index : bool
        Keep the pandas index as columns; by default it is dropped.

    Returns
    -------
    pl.DataFrame
        The same table in polars.
    """
    import polars as pl

    if keep_index:
        df = df.reset_index()
    return pl.from_pandas(df, include_index=False)


def to_pandas(df: "pl.DataFrame | pl.LazyFrame", *, arrow_strings: bool = False) -> pd.DataFrame:
    """Convert a polars DataFrame (or LazyFrame, collected first) to pandas.

    Parameters
    ----------
    df : pl.DataFrame or pl.LazyFrame
        Input table.
    arrow_strings : bool
        Keep string columns as ``string[pyarrow]`` instead of ``object``.

    Returns
    -------
    pd.DataFrame
        The same table in pandas with a fresh ``RangeIndex``.
    """
    import polars as pl

    if isinstance(df, pl.LazyFrame):
        df = df.collect()
    if arrow_strings:
        return df.to_pandas(use_pyarrow_extension_array=False, types_mapper=_string_mapper)
    return df.to_pandas()


def _string_mapper(dtype):  # pragma: no cover - thin pyarrow hook
    import pyarrow as pa

    if pa.types.is_string(dtype) or pa.types.is_large_string(dtype):
        return pd.StringDtype("pyarrow")
    return None
