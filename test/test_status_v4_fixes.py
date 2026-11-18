"""Fixes to the 7-digit STATUS writers (ARCHITECTURE §3 schema/status, audit 2026-11-18)."""
import pandas as pd
import pytest

from gwaslab.common.log import Log
from gwaslab.qc.build import set_build
from gwaslab.qc.fix_chr_pos import fix_chr, fix_pos
from gwaslab.schema.status import set_status_build


def _log():
    log = Log()
    log.verbose = False
    return log


def _digit4(status):
    return list((pd.Series(status).astype("Int64") // 1000) % 10)


@pytest.mark.parametrize("build, expected", [("19", 1960010), ("38", 3860010), ("13", 1360010)])
def test_set_status_build(build, expected):
    assert set_status_build(9960010, build) == expected


def test_set_status_build_series_keeps_na():
    out = set_status_build(pd.Series([9999999, pd.NA], dtype="Int64"), "38")
    assert out.iloc[0] == 3899999
    assert pd.isna(out.iloc[1])


@pytest.mark.parametrize("build, prefix", [("19", 19), ("38", 38), ("hg19", 19), ("GRCh38", 38)])
def test_set_build_writes_the_build(build, prefix):
    df = pd.DataFrame({"STATUS": pd.array([9999999, 1999999, 3899999, 9899999], dtype="Int64")})
    out = set_build(df, build=build, log=_log())
    assert list(out["STATUS"] // 100000) == [prefix] * 4


def test_set_build_keeps_unmapped_rows():
    df = pd.DataFrame({"STATUS": pd.array([9799999, 9999999], dtype="Int64")})
    out = set_build(df, build="38", log=_log())
    assert list(out["STATUS"]) == [9799999, 3899999]


def test_fix_chr_marks_valid_and_invalid_labels():
    df = pd.DataFrame({
        "CHR": ["1", "chrX", "foo", "99"],
        "STATUS": pd.array([1999999] * 4, dtype="Int64"),
    })
    out = fix_chr(df, remove=False, log=_log())
    # valid CHR, POS unknown -> 5; invalid CHR, POS unknown -> 7
    assert _digit4(out["STATUS"]) == [5, 5, 7, 7]


def test_fix_chr_keeps_pos_state():
    # digit 4 = 6 (CHR unknown, POS valid) and 8 (CHR unknown, POS invalid)
    df = pd.DataFrame({
        "CHR": ["1", "1", "foo", "foo"],
        "STATUS": pd.array([1996999, 1998999, 1996999, 1998999], dtype="Int64"),
    })
    out = fix_chr(df, remove=False, log=_log())
    assert _digit4(out["STATUS"]) == [0, 4, 3, 2]


def test_fix_pos_after_valid_chr():
    # digit 4 = 5 (CHR valid, POS unknown): valid POS -> 0, invalid POS -> 4
    df = pd.DataFrame({
        "POS": pd.Series(["100", "abc"], dtype="string"),
        "STATUS": pd.array([1995999, 1995999], dtype="Int64"),
    })
    out = fix_pos(df, log=_log())
    assert _digit4(out["STATUS"]) == [0, 4]


def test_fix_pos_after_invalid_chr():
    # digit 4 = 7 (CHR invalid, POS unknown): valid POS -> 3, invalid POS -> 2
    df = pd.DataFrame({
        "POS": pd.Series(["100", "abc"], dtype="string"),
        "STATUS": pd.array([1997999, 1997999], dtype="Int64"),
    })
    out = fix_pos(df, log=_log())
    assert _digit4(out["STATUS"]) == [3, 2]


def test_fix_chr_then_fix_pos_order_does_not_matter():
    df = pd.DataFrame({
        "CHR": ["1", "foo", "1", "foo"],
        "POS": pd.Series(["100", "100", "abc", "abc"], dtype="string"),
        "STATUS": pd.array([1999999] * 4, dtype="Int64"),
    })
    a = fix_pos(fix_chr(df.copy(), remove=False, log=_log()), log=_log())
    b = fix_chr(fix_pos(df.copy(), log=_log()), remove=False, log=_log())
    assert _digit4(a["STATUS"]) == _digit4(b["STATUS"]) == [0, 3, 4, 2]
