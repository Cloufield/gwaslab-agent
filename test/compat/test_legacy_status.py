"""STATUS at the boundaries (ARCHITECTURE §8 step 18 phases 3 and 6): load, assignment, save, GSF, pickle.

STATUS holds v5 field codes in memory; files may hold either form (7-digit codes are
converted on the way in) and are written with v5 codes unless ``legacy_status=True``.
"""
import gzip
from pathlib import Path

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema import status

V4 = [1960010, 1960364, 1960002, 9999999]
I64 = "Int64"


def _table(codes=V4) -> pd.DataFrame:
    n = len(codes)
    return pd.DataFrame({
        "SNPID": [f"1:{100 + i}:A:G" for i in range(n)], "CHR": [1] * n, "POS": [100 + i for i in range(n)],
        "EA": ["G", "AT", "C", "G"][:n], "NEA": ["A", "A", "G", "A"][:n],
        "BETA": [0.1] * n, "SE": [0.01] * n, "P": [0.01] * n,
        "STATUS": pd.Series(codes, dtype=I64),
    })


def _sumstats(df):
    return gl.Sumstats(df, fmt="gwaslab", verbose=False)


def _v5(codes=V4, df=None) -> pd.Series:
    alleles = {} if df is None else {"ea": df["EA"], "nea": df["NEA"]}
    return status.from_legacy(pd.Series(codes, dtype=I64), **alleles)


def test_memory_form_is_v5():
    assert status.unchecked_status() == int(status.new(1)[0])
    s = _sumstats(_table())
    assert (s.data["STATUS"] >= 1 << 60).all()
    assert s.data["STATUS"].tolist() == _v5(df=_table()).tolist()  # allele types from EA/NEA
    assert status.to_legacy(s.data["STATUS"]).tolist() == V4


def test_assignment_converts_v4_codes_with_a_log_line():
    log = Log()
    df = pd.DataFrame({"STATUS": pd.Series(V4, dtype=I64),
                       "STATUS_2": pd.Series(V4[:3] + [pd.NA], dtype=I64)})
    status.ensure_status_int(df, log=log)
    assert df["STATUS"].tolist() == _v5().tolist()
    assert df["STATUS_2"].tolist()[:3] == _v5(V4[:3]).tolist() and pd.isna(df["STATUS_2"][3])
    assert "Converted 4 v4 7-digit STATUS codes in STATUS" in log.log_text


def test_memory_form_table_is_untouched_and_strings_are_cast():
    df = pd.DataFrame({"STATUS": _v5()})
    assert status.ensure_status_int(df) is df and df["STATUS"].tolist() == _v5().tolist()
    df = pd.DataFrame({"STATUS": [str(c) for c in _v5()]})
    status.ensure_status_int(df)
    assert str(df["STATUS"].dtype) == I64 and df["STATUS"].tolist() == _v5().tolist()


def test_load_converts_7_digit_codes_from_a_file(tmp_path):
    path = tmp_path / "v4.tsv"
    _table().to_csv(path, sep="\t", index=False)
    s = gl.Sumstats(str(path), fmt="gwaslab", verbose=False)
    assert s.data["STATUS"].tolist() == _v5(df=_table()).tolist()
    assert "v4 STATUS codes" in s.log.log_text


def _written_status(path: Path) -> pd.Series:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        return pd.read_csv(f, sep="\t", dtype={"STATUS": "Int64"})["STATUS"]


@pytest.mark.parametrize("legacy", [False, True])
def test_save_writes_v5_codes_unless_legacy_status(tmp_path, legacy):
    s = _sumstats(_table())
    files = s.save(fmt="gwaslab", out=tmp_path / "out", legacy_status=legacy, verbose=False)
    written = _written_status(files["sumstats"])
    assert written.tolist() == (V4 if legacy else s.data["STATUS"].tolist())
    back = gl.Sumstats(str(files["sumstats"]), fmt="gwaslab", verbose=False)
    assert back.data["STATUS"].tolist() == s.data["STATUS"].tolist()


def test_gsf_round_trip(tmp_path):
    s = _sumstats(_table())
    out = s.save(fmt="gsf", out=tmp_path / "s.gsf", verbose=False)["sumstats"]
    legacy = s.save(fmt="gsf", out=tmp_path / "l.gsf", legacy_status=True, verbose=False)["sumstats"]
    assert pd.read_parquet(out)["STATUS"].tolist() == s.data["STATUS"].tolist()
    assert gl.load_gsf(str(out), verbose=False).data["STATUS"].tolist() == s.data["STATUS"].tolist()
    assert pd.read_parquet(legacy)["STATUS"].tolist() == V4


def test_pickle_with_7_digit_codes_loads_as_v5(tmp_path):
    from gwaslab_agent.sumstats.pickle import dump_pickle, load_pickle

    s = _sumstats(_table())
    data = s.data.copy()
    data["STATUS"] = pd.Series(V4, dtype=I64)
    object.__setattr__(s, "data", data)  # as a pickle written by v4 holds them
    path = tmp_path / "s.pickle"
    dump_pickle(s, str(path), overwrite=True)
    assert status.to_legacy(load_pickle(str(path)).data["STATUS"]).tolist() == V4
