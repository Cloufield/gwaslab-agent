"""L2 qc: helpers shared by the qc fixers (polars results written back; STATUS valid/invalid fields)."""

import numpy as np
import pandas as pd


# Public functions in this module:
# - fix_id: Fix SNPID/rsID format, extract CHR/POS/EA/NEA from IDs
# - strip_snpid / flip_snpid: rewrite SNPID strings
# - remove_dup: Remove duplicate or multiallelic variants
# - fix_chr: Standardize chromosome notation (handle X, Y, MT, prefixes)
# - fix_pos: Validate and standardize genomic positions
# - fix_allele: Validate and standardize allele representations (EA/NEA)
# - normalize_allele: left-align and trim indels
# - flip_allele_stats: Adjust statistics when alleles are flipped/reverse complemented
# - sort_coordinate: Sort variants by genomic coordinates (CHR, then POS)
# - sort_column: Reorder DataFrame columns according to standard order



# ---------------------------------------------------------------------------------------------
# polars helpers (ARCHITECTURE.md §7.1). Accelerated functions convert only the columns they
# read to polars (common/frames.py), compute new columns and row masks there, and write the
# results back into the pandas table, so the index and untouched columns pass through.
# ---------------------------------------------------------------------------------------------

def _arrow_strings_back(values, index: pd.Index) -> pd.Series:
    """A polars string Series as a ``string[pyarrow]`` pandas Series on ``index``."""
    from gwaslab_agent.common.frames import to_pandas

    out = to_pandas(values.to_frame(), arrow_strings=True).iloc[:, 0]
    if out.dtype != pd.StringDtype("pyarrow"):  # an all-null column comes back untyped
        out = out.astype("string[pyarrow]")
    out.index = index
    return out


def write_valid(sumstats: pd.DataFrame, field: str, valid, invalid=None) -> None:
    """STATUS ``field`` = valid on ``valid`` rows and invalid on ``invalid`` (default: the rest).

    No-op without STATUS; ``chr``/``pos`` of rows in neither stay as they are.
    """
    from gwaslab_agent.schema.status import write_status

    valid = np.asarray(valid, dtype=bool)
    invalid = ~valid if invalid is None else np.asarray(invalid, dtype=bool)
    write_status(sumstats, valid, **{field: "valid"})
    write_status(sumstats, invalid, **{field: "invalid"})


def _whole_numbers_int64(values: pd.Series) -> pd.Series:
    """``values`` as Int64; text or numbers that are not whole (13.5), not finite or beyond
    the Int64 range (1e20) become missing. Text such as "13.0" or "1.5e+06" is whole."""
    numeric = pd.to_numeric(values, errors="coerce").to_numpy(dtype="float64", na_value=np.nan)
    with np.errstate(invalid="ignore"):
        whole = np.isfinite(numeric) & (numeric == np.floor(numeric)) & (np.abs(numeric) < 2.0**62)
    ints = np.where(whole, numeric, 0).astype(np.int64)
    return pd.Series(pd.arrays.IntegerArray(ints, ~whole), index=values.index)

