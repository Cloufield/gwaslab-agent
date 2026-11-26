from typing import Optional, List, Tuple
import numpy as np
import pandas as pd
from gwaslab_agent.common.frames import to_polars
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.chromosomes import chromosome_words
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.schema.status import ensure_status_int
from gwaslab_agent.schema.headers import REGISTRY, order as header_order, shared_columns


def _chrom_text_as_number(chrom: pd.Series) -> pd.Series:
    """Text chromosomes as numbers: ``chr`` prefix dropped, human X/Y/MT/M -> 23/24/25."""
    text = categorical_safe_str(chrom).str.strip().str.upper().str.replace(r"^CHR", "", regex=True)
    return pd.to_numeric(text, errors="coerce").fillna(text.map(chromosome_words(None)))


def study_to_polars(df: pd.DataFrame):
    """Prepare a study for merging, including STATUS from legacy tables.

    CHR and POS become ``Int64``. Text chromosomes of an unchecked study are mapped like
    ``qc.fix_chr`` (``chr`` prefix dropped, X/Y/MT -> 23/24/25), so ``"chr1"`` and ``1``
    match; unrecognised or non-integer values become missing.
    """
    casts = {col: object for col in df.select_dtypes("category") if col not in ("EA", "NEA")}
    df = df.astype(casts) if casts else df.copy(deep=False)
    for col in ("CHR", "POS"):
        if not pd.api.types.is_integer_dtype(df[col].dtype):
            if col == "CHR" and not pd.api.types.is_numeric_dtype(df[col].dtype):
                value = _chrom_text_as_number(df[col])
            else:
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
