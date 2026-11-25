from typing import Optional, List, Tuple
import numpy as np
import pandas as pd
from gwaslab.common.frames import to_polars
from gwaslab.common.log import Log
from gwaslab.schema.status import ensure_status_int
from gwaslab.schema.headers import REGISTRY, order as header_order, shared_columns


def study_to_polars(df: pd.DataFrame):
    """Prepare a study for merging, including STATUS from legacy tables."""
    casts = {col: object for col in df.select_dtypes("category") if col not in ("EA", "NEA")}
    df = df.astype(casts) if casts else df.copy(deep=False)
    for col in ("CHR", "POS"):
        if not pd.api.types.is_integer_dtype(df[col].dtype):
            value = pd.to_numeric(df[col], errors="coerce")
            df[col] = value.where(np.isfinite(value) & (value == np.floor(value))).astype("Int64")
    return to_polars(ensure_status_int(df, "STATUS"))


def _sort_pair_cols(
    molded_sumstats: pd.DataFrame,
    *,
    log: Log,
    order: Optional[List[str]] = None,
    stats_order: Optional[List[str]] = None,
    suffixes: Tuple[str, str] = ("_1","_2")
) -> pd.DataFrame:
    if stats_order is None:
        # shared columns once, then every other reserved column per study (schema/headers)
        base_cols = list(shared_columns())
        stats_order = [col for col in header_order(REGISTRY.headers) if col not in base_cols]
        order = base_cols.copy()

    for suffix in suffixes:
        for i in stats_order:
            order.append(i+suffix)

    log.write(" -Reordering the columns...")

    output_columns = []

    for i in order:
        if i in molded_sumstats.columns:
            output_columns.append(i)
    for i in molded_sumstats.columns:
        if i not in order:
            output_columns.append(i)

    log.write(" -Reordering columns to    :", ",".join(output_columns))
    molded_sumstats = molded_sumstats[ output_columns]

    return molded_sumstats
