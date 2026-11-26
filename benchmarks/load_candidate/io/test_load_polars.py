"""Output equality of the polars text reader in ``io/sumstats/load`` (ARCHITECTURE.md §7.1 gate).

``_read_table`` must return exactly what ``pd.read_table`` returns, and ``_preformat`` must
return the same table and log as the frozen pandas copy ``_load_pandas_ref.py``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "qc")]

import _load_pandas_ref as ref  # noqa: E402
from _equality import RAW, assert_same_frame, log_messages, make_sumstats  # noqa: E402

from gwaslab_agent.common.log import Log  # noqa: E402
from gwaslab_agent.io.sumstats import load as new  # noqa: E402

FIXTURES = {
    "dirty": dict(fmt="gwaslab", other=["NOTE"]),
    "realistic": dict(fmt="gwaslab"),
    "target": dict(fmt="gwaslab"),
    "to_harmonize": dict(fmt="gwaslab"),
    "fixid": dict(fmt="gwaslab"),
    "duplicate": dict(rsid="rsID", snpid="SNP", chrom="CHR", pos="POS", ref="REF", alt="ALT", eaf="Frq",
                      beta="BETA", se="SE", p="P"),
}
FILES = {name: RAW / ("{}_sumstats.tsv".format(name) if name in ("dirty", "realistic", "target")
                      else "{}.tsv".format(name)) for name in FIXTURES}


_PD_READ_TABLE = pd.read_table


def _read_table_round_trip(*args, **kwargs):
    kwargs.setdefault("float_precision", "round_trip")
    return _PD_READ_TABLE(*args, **kwargs)


@pytest.fixture(autouse=True)
def round_trip_floats(monkeypatch):
    """The reference reads floats exactly: the new reader does (pandas' default is not exact)."""
    monkeypatch.setattr(pd, "read_table", _read_table_round_trip)


def _assert_preformat(path, **kwargs):
    log_new, log_ref = Log(), Log()
    try:
        expected = ref._preformat(str(path), log=log_ref, verbose=True, **kwargs)
    except Exception as exc:  # noqa: BLE001 - both must fail the same way
        with pytest.raises(type(exc)):
            new._preformat(str(path), log=Log(), verbose=True, **kwargs)
        return
    out = new._preformat(str(path), log=log_new, verbose=True, **kwargs)
    assert_same_frame(out, expected)
    assert log_messages(log_new) == log_messages(log_ref)


def _assert_reader(path, usecols, dtype=None, **readargs):
    expected = pd.read_table(path, usecols=set(usecols), dtype=dtype, **readargs)
    out = new._read_table(str(path), usecols=usecols, dtype=dtype, readargs=readargs)
    pd.testing.assert_frame_equal(out, expected, check_exact=True, check_categorical=True)


@pytest.mark.parametrize("name", list(FIXTURES))
def test_preformat_fixtures(name):
    _assert_preformat(FILES[name], **FIXTURES[name])


@pytest.mark.parametrize("name", list(FIXTURES))
def test_reader_fixtures(name):
    cols = pd.read_table(FILES[name], nrows=0).columns.tolist()
    dtype = {c: "category" for c in cols if c in ("EA", "NEA", "REF", "ALT")}
    dtype.update({c: "string" for c in cols if c == "CHR"})
    _assert_reader(FILES[name], cols, dtype)
    _assert_reader(FILES[name], cols[: max(1, len(cols) // 2)])


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory):
    d = tmp_path_factory.mktemp("load")
    df = make_sumstats(30_000, dirty=True, seed=5).drop(columns=["STATUS"])
    paths = {"tsv": d / "s.tsv", "gz": d / "s.tsv.gz", "csv": d / "s.csv"}
    df.to_csv(paths["tsv"], sep="\t", index=False)
    df.to_csv(paths["gz"], sep="\t", index=False)
    df.to_csv(paths["csv"], sep=",", index=False)
    return paths


@pytest.mark.parametrize("kind", ["tsv", "gz"])
@pytest.mark.parametrize("kwargs", [{}, {"nrows": 1000}, {"nrows": 0}, {"na_values": ["0.5"]},
                                    {"snpid": "SNPID", "chrom": "CHR", "pos": "POS", "ea": "EA", "nea": "NEA",
                                     "p": "P"}])
def test_preformat_synthetic(synthetic, kind, kwargs):
    fmt = {} if "snpid" in kwargs else {"fmt": "gwaslab"}
    _assert_preformat(synthetic[kind], **fmt, **kwargs)


def test_preformat_csv(synthetic):
    _assert_preformat(synthetic["csv"], fmt="gwaslab", sep=",")
    _assert_preformat(synthetic["csv"], fmt="gwaslab")  # wrong separator: same failure or table


def test_preformat_options_left_to_pandas(synthetic):
    """Options polars cannot express are read by pandas (same result as before)."""
    _assert_preformat(synthetic["tsv"], fmt="gwaslab", comment="#")
    _assert_preformat(synthetic["tsv"], fmt="gwaslab", skiprows=[3, 5])
    _assert_preformat(synthetic["tsv"], fmt="gwaslab", sep=r"\s+")


def _write(tmp_path, text, name="t.tsv"):
    path = tmp_path / name
    path.write_text(text)
    return path


EDGE_FILES = {
    # an integer column that turns float / text after the inferred rows
    "late_float": "A\tB\tC\n" + "1\tx\t2\n" * 12000 + "1.5\ty\tz\n",
    "late_text": "A\tB\n" + "1\t2.5\n" * 12000 + "abc\t3\n",
    "missing": "A\tB\tC\tD\n1\t\tNA\tx\n2\t2.5\tnan\t\n\t3\t-nan\tNULL\n",
    "all_missing": "A\tB\n1\t\n2\tNA\n",
    "inf": "A\tB\n1\tinf\n2\t-inf\n3\t1e-400\n4\t1.7976931348623157e308\n",
    "quoted": 'A\tB\n"1"\t"a b"\n2\t"c\td"\n',
    "bool": "A\tB\n1\tTrue\n2\tFalse\n",
    "blank_lines": "A\tB\n1\t2\n\n3\t4\n",
    "ragged": "A\tB\tC\n1\t2\n3\t4\t5\n",
    "dup_header": "A\tA\tB\n1\t2\t3\n",
    "crlf": "A\tB\r\n1\t2\r\n3\t4\r\n",
    "bom": "﻿A\tB\n1\t2\n",
    "big_int": "A\tB\n9223372036854775807\t1\n18446744073709551615\t2\n",
    "spaces": "A\tB\n 1\t 2.5 \n3 \tx\n",
}


@pytest.mark.parametrize("name", list(EDGE_FILES))
def test_reader_edge_files(tmp_path, name):
    path = _write(tmp_path, EDGE_FILES[name])
    cols = pd.read_table(path, nrows=0).columns.tolist()
    try:
        expected = pd.read_table(path, usecols=set(cols))
    except Exception as exc:  # noqa: BLE001
        with pytest.raises(type(exc)):
            new._read_table(str(path), usecols=cols, dtype={}, readargs={})
        return
    out = new._read_table(str(path), usecols=cols, dtype={}, readargs={})
    pd.testing.assert_frame_equal(out, expected, check_exact=True)
    as_category = {cols[-1]: "category"}
    _assert_reader(path, cols, as_category)


def test_reader_skiprows_and_missing_column(tmp_path):
    path = _write(tmp_path, "## meta\n## meta\nA\tB\n1\t2\n")
    _assert_reader(path, ["A", "B"], skiprows=2)
    _assert_reader(path, ["A"], skiprows=[0, 1])
    with pytest.raises(ValueError):
        new._read_table(str(path), usecols=["A", "Z"], dtype={}, readargs={"skiprows": 2})


def test_floats_within_one_ulp_of_pandas_default(synthetic):
    """Against pandas' default (not round-trip) float parser the values differ by less than 1e-12 (relative)."""
    cols = ["EAF", "BETA", "SE", "P"]
    out = new._read_table(str(synthetic["tsv"]), usecols=cols, dtype={}, readargs={})
    default = _PD_READ_TABLE(synthetic["tsv"], usecols=cols)
    for col in cols:
        a, b = out[col].to_numpy(), default[col].to_numpy()
        ok = np.isnan(a) & np.isnan(b) | (np.abs(a - b) <= 1e-12 * np.abs(b))
        assert ok.all(), col


def test_reader_int64_dtype(tmp_path):
    path = _write(tmp_path, "A\tSTATUS\n1\t1999999\n2\t\n")
    _assert_reader(path, ["A", "STATUS"], {"STATUS": "Int64"})
    _assert_reader(path, ["A", "STATUS"], {"STATUS": "string"})
