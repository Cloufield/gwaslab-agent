"""L2 qc: sort variants by coordinate and columns by the reserved order."""

from typing import List, Optional
import pandas as pd
import numpy as np

from gwaslab_agent.common.log import Log
from gwaslab_agent.qc.fix_helpers import _whole_numbers_int64


from gwaslab_agent.schema.headers import order as header_order


###############################################################################################################
# 20220426
def sort_coordinate(sumstats: pd.DataFrame, *, reindex: bool = True, log: Log) -> pd.DataFrame:
    """Sort variants by genomic coordinates (CHR, then POS).

    POS that is not Int64 is converted first; a non-integer POS (13.5) becomes missing, as in
    ``fix_pos``, and sorts last.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with CHR and POS columns.
reindex : bool
    Reset the index to 0..n-1 after sorting.
log : Log
    Logger.

Returns
-------
pd.DataFrame
    A new, sorted table.
"""
    chrom, pos = "CHR", "POS"
    if sumstats[pos].dtype != "Int64":
        try:
            log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt")
            # As in fix_pos: a fractional, infinite or out-of-range POS (13.5, inf, 1e20) is missing
            sumstats = sumstats.assign(**{pos: _whole_numbers_int64(sumstats[pos])})
        except (TypeError, ValueError):
            pass
    order = _row_order(sumstats[[chrom, pos]])
    out = sumstats.take(order)
    if reindex:
        out = out.reset_index(drop=True)
    return out


def _row_order(keys: pd.DataFrame, *, descending: bool = False) -> np.ndarray:
    """Stable row order by the key columns, NA last within each key, as pandas sorts (polars)."""
    from gwaslab_agent.common.frames import to_polars

    keys = keys.copy(deep=False)
    for col in keys.columns:
        if isinstance(keys[col].dtype, pd.CategoricalDtype):
            # pandas orders categoricals by category position
            keys[col] = keys[col].cat.codes.where(keys[col].notna()).astype("Int64")
    frame = to_polars(_polars_safe_keys(keys)).with_row_index("_row")
    ordered = frame.sort(list(keys.columns), descending=descending, nulls_last=True, maintain_order=True)
    return ordered["_row"].to_numpy()


def _polars_safe_keys(keys: pd.DataFrame) -> pd.DataFrame:
    """Key columns polars can take: object columns become Arrow strings."""
    obj = [c for c in keys.columns if keys[c].dtype == object]
    if not obj:
        return keys
    return keys.astype({c: "string[pyarrow]" for c in obj})

###############################################################################################################
# 20230430 added HR HR_95 BETA_95 N_CASE N_CONTROL
def sort_column(sumstats: pd.DataFrame, *, order: Optional[List[str]] = None, log: Log) -> pd.DataFrame:
    """Reorder columns: reserved columns by group (``schema/headers.order``), then all others.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
order : list of str, optional
    Column order to use instead of the default reserved-column order.
log : Log
    Logger.

Returns
-------
pd.DataFrame
    A new table with reordered columns.
"""
    if order is None:
        output_columns = header_order(sumstats.columns)
    else:
        order_set = set(order)
        sumstats_columns_set = set(sumstats.columns)
        output_columns = [col for col in order if col in sumstats_columns_set]
        output_columns.extend([col for col in sumstats.columns if col not in order_set])
    log.write(" -Reordering columns to    :", ",".join(output_columns))
    return sumstats[output_columns]
