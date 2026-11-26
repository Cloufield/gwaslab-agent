"""Value comparison with one tolerance table (ARCHITECTURE.md §5.7 "Tolerances").

Tolerances come from the column's header kind (``schema/headers``), so a new column gets the
right rule by being registered. Identifiers, positions, alleles, counts and STATUS compare
exactly; floats compare within ``(rtol, atol)``. Tests comparing floats use these helpers,
never ``==``.

    assert_stats_close(out, expected, sort_by=["CHR", "POS"])
    assert_stats_close(out, r_output, overrides={"P": (1e-4, 0)})  # R printed 5 digits
    with unchanged(df):
        op(df)
"""

from __future__ import annotations

from contextlib import contextmanager
from typing import Iterator, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.schema import headers

Tol = Optional[tuple[float, float]]  # (rtol, atol); None means exact

#: (rtol, atol) per header kind; kinds not listed compare exactly.
KIND_TOLERANCE: dict[str, tuple[float, float]] = {
    "effect_additive": (1e-9, 1e-12),
    "effect_ratio": (1e-9, 1e-12),
    "se": (1e-9, 1e-12),
    "stat_signed": (1e-9, 1e-12),
    "stat_unsigned": (1e-9, 1e-12),
    "real": (1e-9, 1e-12),
    "allele_freq": (0.0, 1e-9),
    "frequency": (0.0, 1e-9),
    "allele_freq_difference": (0.0, 1e-9),  # DAF: a difference of frequencies, absolute
    "pvalue": (1e-6, 0.0),  # relative: P spans 1 to 1e-300
    "mlog10p": (1e-9, 1e-6),
}
#: For columns that are not registered but hold floats.
DEFAULT_FLOAT: tuple[float, float] = (1e-9, 1e-12)
#: float32 carries ~7 significant digits; tolerances never go below this.
FLOAT32_FLOOR: tuple[float, float] = (1e-6, 1e-7)


def _is_float(dtype) -> bool:
    return pd.api.types.is_float_dtype(dtype)


def tolerance(column: str, dtype=None) -> Tol:
    """``(rtol, atol)`` for ``column``, or ``None`` when it must match exactly."""
    header = headers.get(column)
    if header is not None:
        tol = KIND_TOLERANCE.get(header.kind.name)
    else:
        tol = DEFAULT_FLOAT if dtype is not None and _is_float(dtype) else None
    if tol is not None and dtype is not None and str(dtype).lower() == "float32":
        tol = (max(tol[0], FLOAT32_FLOOR[0]), max(tol[1], FLOAT32_FLOOR[1]))
    return tol


def _same_dtype(a: pd.Series, b: pd.Series) -> bool:
    if isinstance(a.dtype, pd.CategoricalDtype) or isinstance(b.dtype, pd.CategoricalDtype):
        return isinstance(a.dtype, pd.CategoricalDtype) and isinstance(b.dtype, pd.CategoricalDtype)
    return str(a.dtype) == str(b.dtype)


def _describe(index, a, b, rows: np.ndarray, limit: int = 5) -> str:
    shown = [f"  [{index[i]!r}] actual={a[i]!r} expected={b[i]!r}" for i in rows[:limit]]
    more = f"\n  ... {len(rows) - limit} more" if len(rows) > limit else ""
    return "\n".join(shown) + more


def assert_series_close(actual: pd.Series, expected: pd.Series, tol: Tol, name: str = "") -> None:
    """Values equal within ``tol`` (``None``: exactly), with missing values in the same rows."""
    name = name or str(expected.name)
    assert len(actual) == len(expected), f"{name}: {len(actual)} rows, expected {len(expected)}"
    index = expected.index
    if tol is None:
        a = actual.astype(object).where(actual.notna(), None).to_numpy()
        b = expected.astype(object).where(expected.notna(), None).to_numpy()
        bad = np.flatnonzero(np.array([x != y for x, y in zip(a, b)], dtype=bool))
        assert len(bad) == 0, f"{name}: {len(bad)} values differ\n" + _describe(index, a, b, bad)
        return
    a = pd.to_numeric(actual, errors="raise").to_numpy(dtype=float, na_value=np.nan)
    b = pd.to_numeric(expected, errors="raise").to_numpy(dtype=float, na_value=np.nan)
    na_a, na_b = np.isnan(a), np.isnan(b)
    bad = np.flatnonzero(na_a != na_b)
    assert len(bad) == 0, f"{name}: missing values in different rows\n" + _describe(index, a, b, bad)
    rtol, atol = tol
    close = np.isclose(a, b, rtol=rtol, atol=atol, equal_nan=True)
    bad = np.flatnonzero(~close)
    assert len(bad) == 0, (
        f"{name}: {len(bad)} values outside rtol={rtol:g} atol={atol:g}\n" + _describe(index, a, b, bad)
    )


def assert_stats_close(
    actual: pd.DataFrame,
    expected: pd.DataFrame,
    *,
    columns: Optional[Sequence[str]] = None,
    sort_by: Optional[Sequence[str]] = None,
    check_dtype: bool = True,
    check_index: bool = True,
    check_order: bool = True,
    overrides: Optional[Mapping[str, Tol]] = None,
) -> None:
    """Two tables hold the same statistics, each column within its tolerance.

    columns:     compare only these (default: all, and the column sets must match).
    sort_by:     sort both on these keys first (implies ``check_index=False``).
    check_dtype: dtypes match (categoricals compare as categorical, not by category order).
    overrides:   ``{column: (rtol, atol) | None}``, e.g. looser for an oracle printed to few digits.
    """
    overrides = dict(overrides or {})
    if columns is None:
        if check_order:
            assert list(actual.columns) == list(expected.columns), (
                f"columns differ:\n  actual={list(actual.columns)}\n  expected={list(expected.columns)}"
            )
        else:
            assert set(actual.columns) == set(expected.columns), (
                f"column sets differ: only actual {sorted(set(actual.columns) - set(expected.columns))}, "
                f"only expected {sorted(set(expected.columns) - set(actual.columns))}"
            )
        columns = list(expected.columns)
    else:
        missing = [c for c in columns if c not in actual.columns or c not in expected.columns]
        assert not missing, f"columns missing: {missing}"
    if sort_by:
        actual = actual.sort_values(list(sort_by), kind="stable").reset_index(drop=True)
        expected = expected.sort_values(list(sort_by), kind="stable").reset_index(drop=True)
        check_index = False
    assert len(actual) == len(expected), f"{len(actual)} rows, expected {len(expected)}"
    if check_index:
        pd.testing.assert_index_equal(actual.index, expected.index)
    else:
        actual = actual.reset_index(drop=True)
        expected = expected.reset_index(drop=True)
    for col in columns:
        a, b = actual[col], expected[col]
        if check_dtype:
            assert _same_dtype(a, b), f"{col}: dtype {a.dtype}, expected {b.dtype}"
        tol = overrides[col] if col in overrides else tolerance(col, b.dtype)
        assert_series_close(a, b, tol, name=col)


@contextmanager
def unchanged(*frames: pd.DataFrame) -> Iterator[None]:
    """The frames are not modified inside the block (copy-on-write, ARCHITECTURE.md §7.3).

    Checks on exit even when the block raises, so error paths are covered too.
    """
    before = [f.copy(deep=True) for f in frames]
    try:
        yield
    finally:
        for i, (f, b) in enumerate(zip(frames, before)):
            pd.testing.assert_frame_equal(f, b, obj=f"input frame {i}")

