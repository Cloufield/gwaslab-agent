"""Canonical dtypes of ``schema/reserved_headers.json`` (ARCHITECTURE.md §7.1, V5_PLAN step 5.0).

SNPID and rsID are ``string[pyarrow]`` (cheap pandas <-> polars conversion); EA/NEA stay
categorical. The canonical dtype must hold after loading from text or a DataFrame, after
``fix_id`` and through the GSF round trip.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

import gwaslab as gl
from gwaslab.common.log import Log
from gwaslab.qc.fix_sumstats import fix_id
from gwaslab.schema.dtypes import dtype_names, is_valid_dtype, quick_convert_datatype, verify_datatype

RAW = Path(__file__).resolve().parents[1] / "raw"
ARROW = pd.StringDtype("pyarrow")


def test_dtype_names_storage():
    assert dtype_names(ARROW) == ("string", "string[pyarrow]")
    assert dtype_names(pd.StringDtype("python")) == ("string", "string[python]")
    assert dtype_names(pd.Int64Dtype()) == ("Int64",)


@pytest.mark.parametrize("col", ["SNPID", "rsID"])
def test_id_columns_need_arrow_strings(col):
    assert is_valid_dtype(col, ARROW)
    assert not is_valid_dtype(col, pd.StringDtype("python"))
    assert not is_valid_dtype(col, object)
    assert verify_datatype(col, ARROW) == "T"
    assert verify_datatype(col, "object") == "F"
    # other string columns accept either storage
    assert is_valid_dtype("DIRECTION", ARROW) and is_valid_dtype("DIRECTION", pd.StringDtype("python"))


def test_quick_convert_casts_ids():
    df = pd.DataFrame({"SNPID": ["1:1:A:G", None], "rsID": pd.Series(["rs1", "rs2"], dtype="string"),
                       "EA": ["A", "G"], "NEA": ["G", "A"]})
    out = quick_convert_datatype(df, log=Log(), verbose=False)
    assert out["SNPID"].dtype == ARROW and out["rsID"].dtype == ARROW
    assert isinstance(out["EA"].dtype, pd.CategoricalDtype)
    assert out["SNPID"].isna().tolist() == [False, True]


def test_load_text_and_dataframe():
    s = gl.Sumstats(str(RAW / "target_sumstats.tsv"), fmt="gwaslab", verbose=False)
    assert s.data["SNPID"].dtype == ARROW
    assert s.data["rsID"].dtype == ARROW
    assert isinstance(s.data["EA"].dtype, pd.CategoricalDtype)
    s2 = gl.Sumstats(s.data.assign(SNPID=s.data["SNPID"].astype(object)), verbose=False)
    assert s2.data["SNPID"].dtype == ARROW
    # created when absent
    s3 = gl.Sumstats(s.data.drop(columns=["SNPID", "rsID"]), verbose=False)
    assert s3.data["SNPID"].dtype == ARROW


def test_fix_id_casts_ids():
    df = pd.DataFrame({"SNPID": pd.Series(["1:10:A:G", "chr2_20_C_T"], dtype="string"),
                       "rsID": ["rs1", "."], "STATUS": pd.Series([1999999, 1999999], dtype="Int64")})
    out = fix_id(df, fixsep=True, fixprefix=True, log=Log(), verbose=False)
    assert out["SNPID"].dtype == ARROW and out["rsID"].dtype == ARROW
    assert out["SNPID"].tolist() == ["1:10:A:G", "2:20:C:T"]


def test_gsf_round_trip(tmp_path):
    s = gl.Sumstats(str(RAW / "target_sumstats.tsv"), fmt="gwaslab", verbose=False)
    path = tmp_path / "x.gsf"
    s.to_gsf(str(path), verbose=False)
    back = gl.load_gsf(str(path), verbose=False)
    assert back.data["SNPID"].dtype == ARROW
    assert back.data["rsID"].dtype == ARROW
    assert isinstance(back.data["EA"].dtype, pd.CategoricalDtype)
    pd.testing.assert_series_equal(back.data["SNPID"], s.data["SNPID"])
    pd.testing.assert_series_equal(back.data["rsID"], s.data["rsID"])
