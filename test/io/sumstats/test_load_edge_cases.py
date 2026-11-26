"""Loader edge cases: NEAF with missing values, parquet options, row patterns, bad input files."""

import numpy as np
import pandas as pd
import pytest

from _support import edge_cases
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.sumstats.load import _preformat

COLUMNS = ["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "EAF"]


def _write(df, path, **kwargs):
    df[[c for c in COLUMNS if c in df.columns]].to_csv(path, sep="\t", index=False, **kwargs)
    return str(path)


def _load(path, **kwargs):
    return _preformat(path, fmt="gwaslab", log=Log(verbose=False), **kwargs)


@pytest.mark.parametrize("case", edge_cases.params("empty"))
def test_header_only_file_loads_as_zero_rows(tmp_path, case):
    out = _load(_write(edge_cases.make(case), tmp_path / "h.tsv"))
    assert len(out) == 0
    assert {"SNPID", "CHR", "POS", "EA", "NEA", "P"} <= set(out.columns)


def test_empty_file_raises_input_error(tmp_path):
    (tmp_path / "e.tsv").write_text("")
    for fmt in ("gwaslab", "auto"):
        with pytest.raises(InputError, match="is empty"):
            _preformat(str(tmp_path / "e.tsv"), fmt=fmt, log=Log(verbose=False))


@pytest.mark.parametrize("case", edge_cases.params("duplicate_ids"))
def test_duplicate_rows_all_load(tmp_path, case):
    df = edge_cases.make(case)  # 8 rows plus rows 0 and 3 repeated
    out = _load(_write(df, tmp_path / "d.tsv"))
    assert len(out) == 10
    assert out["SNPID"].tolist() == df["SNPID"].tolist()


@pytest.mark.parametrize("case", edge_cases.params("nan_EAF", "all_nan_EAF"))
def test_neaf_keeps_missing_rows(tmp_path, case):
    df = edge_cases.make(case).rename(columns={"EAF": "NEAF"})
    path = tmp_path / "n.tsv"
    df[["SNPID", "CHR", "POS", "EA", "NEA", "P", "NEAF"]].to_csv(path, sep="\t", index=False)
    out = _load(str(path), neaf="NEAF")
    # base NEAF 0.1 0.25 0.5 0.75 0.9 0.33 0.05 0.6 -> EAF 1 - NEAF; missing stays missing
    expected = [0.9, 0.75, 0.5, 0.25, 0.1, 0.67, 0.95, 0.4]
    if case == "nan_EAF":
        expected[2] = np.nan
    else:
        expected = [np.nan] * 8
    assert len(out) == 8
    np.testing.assert_allclose(out["EAF"].to_numpy(dtype=float), expected, atol=1e-12)


def test_neaf_out_of_range_and_nonnumeric_rows_are_dropped(tmp_path):
    path = tmp_path / "n.tsv"
    path.write_text("SNPID\tCHR\tPOS\tEA\tNEA\tNEAF\n"
                    "1:1:A:G\t1\t1\tG\tA\t0.3\n1:2:A:G\t1\t2\tG\tA\t\n"
                    "1:3:A:G\t1\t3\tG\tA\t1.5\n1:4:A:G\t1\t4\tG\tA\tx\n1:5:A:G\t1\t5\tG\tA\t0\n")
    out = _load(str(path), neaf="NEAF")
    assert out["POS"].tolist() == [1, 2, 5]
    np.testing.assert_allclose(out["EAF"].to_numpy(dtype=float), [0.7, np.nan, 1.0])


@pytest.fixture
def parquet_path(tmp_path):
    df = edge_cases.make("clean").astype({"EA": str, "NEA": str})
    path = tmp_path / "s.parquet"
    df[COLUMNS].to_parquet(path)
    return str(path)


def test_parquet_nrows(parquet_path):
    out = _load(parquet_path, tab_fmt="parquet", nrows=3)
    assert out["POS"].tolist() == [10_177, 752_566, 1_000_000]


def test_parquet_chrom_and_snpid_patterns(parquet_path):
    # CHR 1 1 2 3 5 8 13 22: "^1$" keeps the first two rows; "1" also matches 13
    assert _load(parquet_path, tab_fmt="parquet", chrom_pat="^1$")["POS"].tolist() == [10_177, 752_566]
    assert _load(parquet_path, tab_fmt="parquet", chrom_pat="1")["CHR"].tolist() == [1, 1, 13]
    assert _load(parquet_path, tab_fmt="parquet", snpid_pat="22:")["POS"].tolist() == [16_050_075]


def test_parquet_rejects_text_read_options(parquet_path):
    with pytest.raises(InputError, match="sep cannot be used with parquet"):
        _load(parquet_path, tab_fmt="parquet", sep=",")


def test_text_chrom_and_snpid_patterns_both_apply(tmp_path):
    path = _write(edge_cases.make("clean"), tmp_path / "c.tsv")
    out = _load(path, chrom_pat="1", snpid_pat="1:")  # CHR 1, 1, 13; SNPID "13:..." does not match "1:"
    assert out["POS"].tolist() == [10_177, 752_566]


def test_chrom_pat_without_chr_column_raises(tmp_path):
    path = tmp_path / "s.tsv"
    path.write_text("SNPID\tP\n1:1:A:G\t0.1\n")
    with pytest.raises(InputError, match="chrom_pat='1' needs a CHR column"):
        _load(str(path), chrom_pat="1")
    with pytest.raises(InputError, match="snpid_pat='1' needs a SNPID column"):
        _preformat(str(path), fmt="gwaslab", p="P", exclude=["SNPID"], snpid_pat="1", log=Log(verbose=False))


def test_wrong_separator_raises(tmp_path):
    path = _write(edge_cases.make("clean"), tmp_path / "t.tsv")
    with pytest.raises(InputError, match="Make sure the separator is correct"):
        _load(path, sep=",")


def test_duplicate_header_warns(tmp_path):
    path = tmp_path / "d.tsv"
    path.write_text("SNPID\tBETA\tBETA\n1:1:A:G\t0.1\t0.2\n")
    log = Log(verbose=False)
    out = _preformat(str(path), fmt="gwaslab", log=log)
    assert out["BETA"].tolist() == [0.1]
    assert 'Header "BETA" appears more than once' in log.log_text


@pytest.mark.parametrize("case", edge_cases.params("extreme_p"))
def test_p_underflow_warns_without_changing_values(tmp_path, case):
    df = edge_cases.make(case)  # rows 0 and 1 have P = 0
    path = tmp_path / "p.tsv"
    df_text = df[COLUMNS].astype({"P": object})
    df_text.loc[1, "P"] = "1e-400"  # below float64: read as 0
    df_text.to_csv(path, sep="\t", index=False)
    log = Log(verbose=False)
    out = _preformat(str(path), fmt="gwaslab", log=log)
    assert out["P"].tolist()[:3] == [0.0, 0.0, 1e-300]
    assert "2 variants have P = 0" in log.log_text
