"""L2 qc: sort variants by coordinate and columns by the reserved order."""

from typing import List, Optional
import pandas as pd
import numpy as np

from gwaslab.common.log import Log
from gwaslab.common.decorators import with_logging


from gwaslab.schema.reserved_headers import DEFAULT_COLUMN_ORDER
from gwaslab.qc.fix_helpers import _has_columns


###############################################################################################################
# 20220426
@with_logging(start_to_msg="sort the genome coordinates", finished_msg="sorting coordinates")
def sort_coordinate(sumstats: pd.DataFrame, *, reindex: bool = True, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Sort variants by genomic coordinates (CHR, then POS).

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with CHR and POS columns.
reindex : bool
    Reset the index to 0..n-1 after sorting.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new, sorted table.
"""
    if not _has_columns(sumstats, ["CHR", "POS"], function=".sort_coordinate()", log=log, verbose=verbose):
        return sumstats
    chrom, pos = "CHR", "POS"
    if sumstats[pos].dtype != "Int64":
        try:
            log.log_datatype_change("POS", str(sumstats[pos].dtype), "Int64", status="attempt", verbose=verbose)
            sumstats = sumstats.assign(**{pos: np.floor(pd.to_numeric(sumstats[pos], errors='coerce')).astype('Int64')})
        except (TypeError, ValueError):
            pass
    order = _row_order(sumstats[[chrom, pos]])
    out = sumstats.take(order)
    if reindex:
        out = out.reset_index(drop=True)
    return out


def _row_order(keys: pd.DataFrame, *, descending: bool = False) -> np.ndarray:
    """Stable row order by the key columns, NA last within each key, as pandas sorts (polars)."""
    from gwaslab.common.frames import to_polars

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
@with_logging(start_to_msg="reorder the columns", finished_msg="reordering the columns")
def sort_column(sumstats: pd.DataFrame, *, order: Optional[List[str]] = None, log: Log, verbose: bool = True) -> pd.DataFrame:
    """Reorder columns: reserved GWAS columns in the standard order, then all others.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
order : list of str, optional
    Column order to use instead of the default reserved-column order.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    A new table with reordered columns.
"""
    if order is None:
        order = DEFAULT_COLUMN_ORDER
    order_set = set(order)
    sumstats_columns_set = set(sumstats.columns)
    output_columns = [col for col in order if col in sumstats_columns_set]
    output_columns.extend([col for col in sumstats.columns if col not in order_set])
    log.write(" -Reordering columns to    :", ",".join(output_columns), verbose=verbose)
    return sumstats[output_columns]
