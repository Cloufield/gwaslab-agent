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
    out = quick_convert_datatype(df, log=Log())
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
    out = fix_id(df, fixsep=True, fixprefix=True, log=Log())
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


def test_cast_target_is_declared_datatype():
    """The cast target is ``Datatype`` (Int64 for POS), not the first ``ValidDtypes`` entry."""
    from gwaslab.schema.dtypes import _get_preferred_dtype
    from gwaslab.schema.reserved_headers import _reserved_headers_dict

    for header, spec in _reserved_headers_dict.items():
        if spec.get("ValidDtypes"):
            assert spec["Datatype"] in spec["ValidDtypes"], header
            assert _get_preferred_dtype(header) == spec["Datatype"], header
    df = pd.DataFrame({"POS": [1.0, None], "STATUS": ["1960999", "1960999"]})
    out = quick_convert_datatype(df, log=Log())
    assert out["POS"].dtype == "Int64" and out["POS"].isna().tolist() == [False, True]
    assert out["STATUS"].dtype == "Int64"


def test_merge_restores_canonical_dtypes():
    from gwaslab.common.frames import to_pandas, to_polars
    from gwaslab.ops.merge import _restore_dtypes

    df = pd.DataFrame({"SNPID": pd.array(["1:1:A:G", None], dtype=ARROW), "rsID": pd.array(["rs1", "rs2"], dtype=ARROW),
                       "POS": [1.0, None], "EA": ["A", "G"], "N_1": [10.0, None], "EAF_1": [0.1, 0.2]})
    out = _restore_dtypes(to_pandas(to_polars(df)))
    assert out["SNPID"].dtype == ARROW and out["rsID"].dtype == ARROW
    assert out["POS"].dtype == "Int64" and out["N_1"].dtype == "Int64"
    assert isinstance(out["EA"].dtype, pd.CategoricalDtype)
    assert out["EAF_1"].dtype == "float64"


def test_check_sanity_keeps_canonical_floats():
    from gwaslab.qc.sanity_check import check_sanity

    df = pd.DataFrame({"SNPID": ["a", "b"], "EAF": [0.1, 0.2], "MAF": [0.1, 0.2], "INFO": [0.9, 1.0], "P": [0.1, 0.2]})
    out = check_sanity(df, log=Log())
    assert out["EAF"].dtype == "float64" and out["MAF"].dtype == "float64" and out["INFO"].dtype == "float64"
    assert out["EAF"].tolist() == [0.1, 0.2]
