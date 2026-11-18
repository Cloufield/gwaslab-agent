"""STATUS at the boundaries (ARCHITECTURE §8 step 18 phase 3): load, assignment, save, GSF, pickle.

Until the switch-over STATUS is 7-digit in memory; files may hold either form and files are
written with v5 codes unless ``legacy_status=True``.
"""
import gzip
from pathlib import Path

import pandas as pd
import pytest

import gwaslab as gl
from gwaslab.schema import status
from gwaslab.common.log import Log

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


def _v5(codes=V4) -> pd.Series:
    return status.from_legacy(pd.Series(codes, dtype=I64))


def test_assignment_converts_v5_codes_to_memory_form_with_a_log_line():
    log = Log()
    df = pd.DataFrame({"STATUS": _v5(), "STATUS_2": pd.concat([_v5(V4[:3]), pd.Series([pd.NA], dtype=I64)],
                                                               ignore_index=True)})
    status.ensure_status_int(df, log=log)
    assert df["STATUS"].tolist() == V4
    assert df["STATUS_2"].tolist()[:3] == V4[:3] and pd.isna(df["STATUS_2"][3])
    assert "Converted 4 v5 STATUS codes in STATUS" in log.log_text


def test_memory_form_table_is_untouched_and_strings_are_cast():
    df = pd.DataFrame({"STATUS": pd.Series(V4, dtype=I64)})
    assert status.ensure_status_int(df) is df and df["STATUS"].tolist() == V4
    df = pd.DataFrame({"STATUS": [str(c) for c in _v5()]})
    status.ensure_status_int(df)
    assert str(df["STATUS"].dtype) == I64 and df["STATUS"].tolist() == V4


def test_large_non_status_integers_are_not_decoded():
    df = pd.DataFrame({"STATUS": pd.Series([123456789], dtype=I64)})
    status.ensure_status_int(df)
    assert df["STATUS"].tolist() == [123456789]  # left for load to reject


def test_load_keeps_v5_codes_from_a_file(tmp_path):
    path = tmp_path / "v5.tsv"
    df = _table()
    df["STATUS"] = _v5().astype(str)  # as text, the way a TSV holds them
    df.to_csv(path, sep="\t", index=False)
    s = gl.Sumstats(str(path), fmt="gwaslab", verbose=False)
    assert s.data["STATUS"].tolist() == V4
    assert "v5 STATUS codes" in s.log.log_text


def _written_status(path: Path) -> pd.Series:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        return pd.read_csv(f, sep="\t", dtype={"STATUS": "Int64"})["STATUS"]


@pytest.mark.parametrize("legacy", [False, True])
def test_save_writes_v5_codes_unless_legacy_status(tmp_path, legacy):
    s = _sumstats(_table())
    files = s.save(fmt="gwaslab", out=tmp_path / "out", legacy_status=legacy, verbose=False)
    written = _written_status(files["sumstats"])
    if legacy:
        assert written.tolist() == V4
    else:
        assert (written >= 1 << 60).all()
        assert written.tolist() == status.from_legacy(pd.Series(V4, dtype=I64), ea=s.data["EA"],
                                                       nea=s.data["NEA"]).tolist()
    back = gl.Sumstats(str(files["sumstats"]), fmt="gwaslab", verbose=False)
    assert back.data["STATUS"].tolist() == V4
    assert s.data["STATUS"].tolist() == V4  # the object itself is not changed


def test_gsf_round_trip(tmp_path):
    s = _sumstats(_table())
    out = s.save(fmt="gsf", out=tmp_path / "s.gsf", verbose=False)["sumstats"]
    on_disk = pd.read_parquet(out)["STATUS"]
    assert (on_disk >= 1 << 60).all()
    assert gl.load_gsf(str(out), verbose=False).data["STATUS"].tolist() == V4
    legacy = s.save(fmt="gsf", out=tmp_path / "l.gsf", legacy_status=True, verbose=False)["sumstats"]
    assert pd.read_parquet(legacy)["STATUS"].tolist() == V4


def test_pickle_with_v5_codes_loads_in_memory_form(tmp_path):
    from gwaslab.sumstats.pickle import dump_pickle, load_pickle

    s = _sumstats(_table())
    data = s.data.copy()
    data["STATUS"] = _v5()
    object.__setattr__(s, "data", data)  # as a pickle written after the switch-over holds them
    path = tmp_path / "s.pickle"
    dump_pickle(s, str(path), overwrite=True)
    assert load_pickle(str(path)).data["STATUS"].tolist() == V4


def test_unchecked_status_is_the_memory_form():
    assert status.MEMORY_FORM == "v4" and status.unchecked_status() == 9999999
