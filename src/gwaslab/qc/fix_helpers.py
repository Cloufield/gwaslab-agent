"""L2 qc: helpers shared by the qc fixers (STATUS updates computed in polars and written back)."""

from typing import List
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

def _pl_status_digit(expr, digit: int):
    """polars expression: digit ``digit`` (1 = leftmost of 7) of an integer STATUS expression."""
    return (expr // (10 ** (7 - digit))) % 10


def _pl_vchange_status(expr, digit: int, before: str, after: str):
    """polars twin of ``schema.status.vchange_status`` for a whole column expression."""
    mapping = {int(b): int(a) for b, a in zip(str(before), str(after)) if b != a}
    if not mapping:
        return expr
    d = _pl_status_digit(expr, digit)
    new_d = d.replace(mapping)
    return expr + (new_d - d) * (10 ** (7 - digit))


# STATUS digit 4 holds the CHR and POS states together:
# 0 (valid, valid), 2 (invalid, invalid), 3 (invalid, valid), 4 (valid, invalid),
# 5 (valid, unknown), 6 (unknown, valid), 7 (invalid, unknown), 8 (unknown, invalid), 9 (unknown, unknown).
# Each mapping below sets one of the two states and keeps the other.
CHRPOS_DIGIT_BEFORE = "023456789"
CHR_VALID_AFTER = "040450545"
CHR_INVALID_AFTER = "323273727"
POS_VALID_AFTER = "033006366"
POS_INVALID_AFTER = "422448288"

# STATUS digit 3 holds the rsID and SNPID states together:
# 0 (valid, valid), 1 (valid, invalid), 2 (invalid, valid), 3 (invalid, invalid), 4 (valid, valid),
# 5 (valid, unknown), 6 (unknown, valid), 7 (invalid, unknown), 8 (unknown, invalid), 9 (unknown, unknown).
# Each mapping below sets one of the two states and keeps the other.
IDS_DIGIT_BEFORE = "0123456789"
SNPID_VALID_AFTER = "0022406266"
SNPID_INVALID_AFTER = "1133118388"
RSID_VALID_AFTER = "0101450515"
RSID_INVALID_AFTER = "2323272737"
# (digit, before, after) of each change, for _pl_status_steps
SNPID_VALID, SNPID_INVALID = (3, IDS_DIGIT_BEFORE, SNPID_VALID_AFTER), (3, IDS_DIGIT_BEFORE, SNPID_INVALID_AFTER)
RSID_VALID, RSID_INVALID = (3, IDS_DIGIT_BEFORE, RSID_VALID_AFTER), (3, IDS_DIGIT_BEFORE, RSID_INVALID_AFTER)


def _pl_status_match(expr, digit: int, values: List[int]):
    """polars twin of ``schema.status.status_match``: null STATUS gives False."""
    return _pl_status_digit(expr, digit).is_in(list(values)).fill_null(False)


def _pl_status_steps(frame, steps, status: str = "STATUS"):
    """Apply ``(mask, digit, before, after)`` STATUS changes in order to the rows of each mask.

    Masks are evaluated first (they must not read STATUS); each change is materialised before
    the next one so the expression does not grow with the number of steps.
    """
    import polars as pl

    names = ["_status_mask_{}".format(i) for i in range(len(steps))]
    frame = frame.with_columns([m.fill_null(False).alias(name) for (m, *_), name in zip(steps, names)])
    s = pl.col(status)
    for (_, digit, before, after), name in zip(steps, names):
        frame = frame.with_columns(
            pl.when(pl.col(name)).then(_pl_vchange_status(s, digit, before, after)).otherwise(s).alias(status))
    return frame.drop(names)


def _status_frame_column(sumstats: pd.DataFrame, status: str = "STATUS") -> pd.Series:
    """STATUS as an integer Series that polars can take without copying."""
    col = sumstats[status]
    if col.dtype.name in ("Int64", "int64", "Int32", "int32"):
        return col
    from gwaslab.schema.status import _normalize_to_integer_series
    return _normalize_to_integer_series(col)


def _arrow_strings_back(values, index: pd.Index) -> pd.Series:
    """A polars string Series as a ``string[pyarrow]`` pandas Series on ``index``."""
    from gwaslab.common.frames import to_pandas

    out = to_pandas(values.to_frame(), arrow_strings=True).iloc[:, 0]
    if out.dtype != pd.StringDtype("pyarrow"):  # an all-null column comes back untyped
        out = out.astype("string[pyarrow]")
    out.index = index
    return out


def _status_back(values: pd.Series, original: pd.Series) -> pd.Series:
    """Polars result (Int64) back in the original STATUS dtype."""
    if original.dtype.name in ("int64", "int32") and not values.isna().any():
        return values.astype(original.dtype.name)
    return values


def shadow_valid(sumstats: pd.DataFrame, field: str, valid, invalid=None) -> None:
    """``_STATUS5`` ``field`` = valid on ``valid`` rows and invalid on ``invalid`` (default: the rest).

    No-op without the shadow column; ``chr``/``pos`` of rows in neither stay as they are.
    """
    from gwaslab.schema.status import shadow_set

    valid = np.asarray(valid, dtype=bool)
    invalid = ~valid if invalid is None else np.asarray(invalid, dtype=bool)
    shadow_set(sumstats, valid, **{field: "valid"})
    shadow_set(sumstats, invalid, **{field: "invalid"})
