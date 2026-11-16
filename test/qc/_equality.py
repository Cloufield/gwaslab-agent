"""Helpers for the polars-accelerator output-equality tests (ARCHITECTURE.md §7.1 gate).

Each accelerated function is compared with a frozen copy of its pandas implementation
(``_fix_sumstats_pandas_ref.py``, ``test/io/_load_pandas_ref.py``) on the ``test/raw``
fixtures and on a synthetic dirty frame: same rows, index, column order, dtypes, values and
log messages.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

from gwaslab.common.log import Log

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "test" / "raw"
if str(ROOT / "benchmarks") not in sys.path:
    sys.path.insert(0, str(ROOT / "benchmarks"))

from _synthetic import make_sumstats  # noqa: E402

_TIME = re.compile(r"Time taken: [0-9.]+s")


def log_messages(log: Log) -> list[str]:
    """Logged messages without timestamps and elapsed times."""
    return [_TIME.sub("Time taken: <t>s", e["message"]) for e in log.log_entries]


def assert_same_frame(new: pd.DataFrame, ref: pd.DataFrame) -> None:
    """Identical tables; categorical columns compare values and category sets, not order."""
    assert list(new.columns) == list(ref.columns)
    pd.testing.assert_index_equal(new.index, ref.index)
    for col in ref.columns:
        a, b = new[col], ref[col]
        if isinstance(b.dtype, pd.CategoricalDtype):
            assert isinstance(a.dtype, pd.CategoricalDtype), (col, a.dtype)
            assert set(a.cat.categories) == set(b.cat.categories), col
            pd.testing.assert_series_equal(a.astype(object), b.astype(object), obj=col)
        else:
            pd.testing.assert_series_equal(a, b, obj=col)


def run_both(new_fn, ref_fn, df: pd.DataFrame, **kwargs):
    """Run both implementations on the same input; check the input is left untouched."""
    before = df.copy(deep=True)
    log_new, log_ref = Log(), Log()
    out_new = new_fn(df, log=log_new, verbose=False, **kwargs)
    out_ref = ref_fn(df, log=log_ref, verbose=False, **kwargs)
    pd.testing.assert_frame_equal(df, before)
    return out_new, out_ref, log_messages(log_new), log_messages(log_ref)


def assert_equivalent(new_fn, ref_fn, df: pd.DataFrame, **kwargs) -> pd.DataFrame:
    out_new, out_ref, log_new, log_ref = run_both(new_fn, ref_fn, df, **kwargs)
    assert_same_frame(out_new, out_ref)
    assert log_new == log_ref
    return out_new
