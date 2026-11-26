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


def to_pandas(
    df: "pl.DataFrame | pl.LazyFrame",
    *,
    arrow_strings: bool = False,
    nullable_int: bool = False,
    split_blocks: bool = False,
) -> pd.DataFrame:
    """Convert a polars DataFrame (or LazyFrame, collected first) to pandas.

    Parameters
    ----------
    df : pl.DataFrame or pl.LazyFrame
        Input table.
    arrow_strings : bool
        Keep string columns as ``string[pyarrow]`` instead of ``object``.
    nullable_int : bool
        Return integer columns as pandas nullable ``Int64``/``Int32`` (missing values stay
        ``<NA>``) instead of ``int64``, or ``float64`` when they contain nulls.
    split_blocks : bool
        Keep columns in separate pandas blocks to avoid consolidation during conversion.

    Returns
    -------
    pd.DataFrame
        The same table in pandas with a fresh ``RangeIndex``.
    """
    import polars as pl

    if isinstance(df, pl.LazyFrame):
        df = df.collect()
    if arrow_strings or nullable_int:
        return df.to_pandas(use_pyarrow_extension_array=False,
                            types_mapper=_types_mapper(arrow_strings, nullable_int), split_blocks=split_blocks)
    return df.to_pandas(split_blocks=split_blocks)


def _types_mapper(arrow_strings: bool, nullable_int: bool):
    import pyarrow as pa

    ints = {pa.int64(): pd.Int64Dtype(), pa.int32(): pd.Int32Dtype(),
            pa.int16(): pd.Int16Dtype(), pa.int8(): pd.Int8Dtype()}

    def mapper(dtype):  # pragma: no cover - thin pyarrow hook
        if arrow_strings and (pa.types.is_string(dtype) or pa.types.is_large_string(dtype)
                              or pa.types.is_string_view(dtype)):
            return pd.StringDtype("pyarrow")
        if nullable_int and dtype in ints:
            return ints[dtype]
        return None

    return mapper
