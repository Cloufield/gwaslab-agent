"""The shared test helpers in ``test/_support`` (ARCHITECTURE.md §5.7)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from _support import edge_cases, golden
from _support.compare import assert_stats_close, tolerance, unchanged


# --- compare -------------------------------------------------------------------------------

def test_tolerance_follows_header_kind():
    assert tolerance("CHR") is None
    assert tolerance("EA") is None
    assert tolerance("STATUS") is None
    assert tolerance("N") is None
    assert tolerance("P") == (1e-6, 0.0)
    assert tolerance("P_HET") == tolerance("P")  # same kind, no extra entry needed
    assert tolerance("MLOG10P")[1] > 0
    assert tolerance("BETA", "float32")[0] >= 1e-6
    assert tolerance("UNREGISTERED_X", "float64") is not None
    assert tolerance("UNREGISTERED_X", "object") is None


def test_every_float_header_kind_has_a_tolerance():
    from pathlib import Path

    from _support.compare import KIND_TOLERANCE

    path = Path(__file__).resolve().parents[2] / "src" / "gwaslab_agent" / "data" / "headers" / "kinds.json"
    kinds = json.loads(path.read_text())["kinds"]
    floats = {name for name, k in kinds.items() if k["dtype"].startswith("float")}
    assert "allele_freq_difference" in floats
    assert floats <= set(KIND_TOLERANCE), f"no tolerance for kinds {sorted(floats - set(KIND_TOLERANCE))}"
    assert tolerance("DAF") == (0.0, 1e-9)


def test_close_values_pass_and_far_values_fail():
    a = edge_cases.make("clean")
    b = a.copy()
    b["BETA"] = b["BETA"] * (1 + 1e-12)
    assert_stats_close(a, b)
    b["BETA"] = b["BETA"] + 1e-3
    with pytest.raises(AssertionError, match="BETA: 8 values outside"):
        assert_stats_close(a, b)


def test_relative_p_tolerance_catches_tiny_p_errors():
    a = pd.DataFrame({"P": [1e-300, 0.5]})
    b = pd.DataFrame({"P": [2e-300, 0.5]})
    with pytest.raises(AssertionError, match="P: 1 values"):
        assert_stats_close(a, b)


def test_exact_columns_and_missing_rows():
    a = edge_cases.make("clean")
    b = a.copy()
    b["POS"] = b["POS"] + 1
    with pytest.raises(AssertionError, match="POS"):
        assert_stats_close(a, b)
    c = edge_cases.make("nan_SE")
    with pytest.raises(AssertionError, match="missing values in different rows"):
        assert_stats_close(c, a)


def test_dtype_is_part_of_the_result():
    a = edge_cases.make("clean")
    b = a.copy()
    b["N"] = b["N"].astype("float64")
    with pytest.raises(AssertionError, match="N: dtype"):
        assert_stats_close(b, a)
    assert_stats_close(b, a, check_dtype=False)


def test_categorical_order_is_ignored_and_sort_by():
    a = edge_cases.make("clean")
    b = a.iloc[::-1].copy()
    b["EA"] = b["EA"].cat.reorder_categories(sorted(b["EA"].cat.categories, reverse=True))
    assert_stats_close(b, a, sort_by=["CHR", "POS"])


def test_overrides_loosen_one_column():
    a = pd.DataFrame({"P": [0.012345]})
    b = pd.DataFrame({"P": [0.01235]})
    with pytest.raises(AssertionError):
        assert_stats_close(a, b)
    assert_stats_close(a, b, overrides={"P": (1e-3, 0)})


def test_unchanged_detects_mutation_even_on_error():
    df = edge_cases.make("clean")
    with pytest.raises(AssertionError, match="input frame 0"):
        with unchanged(df):
            df.loc[0, "BETA"] = 9.0
    df = edge_cases.make("clean")
    with pytest.raises(AssertionError, match="input frame 0"):
        with unchanged(df):
            df.loc[0, "BETA"] = 9.0
            raise ValueError("op failed")


# --- edge cases ----------------------------------------------------------------------------

def test_base_frame_is_consistent_and_canonical():
    from gwaslab_agent.schema.headers import is_valid_dtype

    df = edge_cases.base_frame()
    for col in df.columns:
        assert is_valid_dtype(col, df[col].dtype), (col, df[col].dtype)
    np.testing.assert_allclose(df["Z"], df["BETA"] / df["SE"])
    np.testing.assert_allclose(df["MLOG10P"], -np.log10(df["P"]), rtol=1e-12)


@pytest.mark.parametrize("case", edge_cases.params())
def test_every_case_builds_a_fresh_frame(case):
    a, b = edge_cases.make(case), edge_cases.make(case)
    assert list(a.columns) == list(edge_cases.base_frame().columns)
    assert a is not b
    if len(a):
        a.iloc[0, a.columns.get_loc("BETA")] = 123.0
        assert b["BETA"].iloc[0] != 123.0 or case.startswith("all_nan_")


def test_case_selection():
    assert {p.id for p in edge_cases.params(prefix="all_nan_")} == {
        f"all_nan_{c}" for c in edge_cases.NAN_COLUMNS}
    assert "empty" not in edge_cases.names(exclude=("empty",))
    with pytest.raises(KeyError, match="unknown edge case"):
        edge_cases.make("no_such_case")
    assert edge_cases.make("nan_EA")["EA"].isna().sum() == 1
    assert edge_cases.make("all_nan_POS")["POS"].isna().all()
    assert len(edge_cases.make("empty")) == 0


# --- golden --------------------------------------------------------------------------------

@pytest.fixture
def golden_dir(tmp_path, monkeypatch):
    monkeypatch.setattr(golden, "GOLDEN_DIR", tmp_path)
    return tmp_path


def test_golden_round_trip(golden_dir, monkeypatch):
    df = pd.concat([edge_cases.make("extreme_p"), edge_cases.make("indels")], ignore_index=True)
    df["EA"], df["NEA"] = df["EA"].astype("category"), df["NEA"].astype("category")
    df["NOVEL"] = [i % 2 == 0 for i in range(len(df))]
    df["FLAG"] = pd.array([True, False, None] + [True] * (len(df) - 3), dtype="boolean")
    monkeypatch.setenv(golden.UPDATE_ENV, "1")
    golden.assert_matches_golden(df, "demo/roundtrip", source={"tool": "gwaslab"})
    meta = json.loads((golden_dir / "demo/roundtrip/meta.json").read_text())
    assert meta["source"]["tool"] == "gwaslab" and "version" in meta["source"]
    assert meta["n_rows"] == len(df)
    monkeypatch.delenv(golden.UPDATE_ENV)
    # same values in another row order and category order still match
    shuffled = df.sample(frac=1, random_state=0)
    shuffled["NEA"] = shuffled["NEA"].cat.reorder_categories(list(reversed(shuffled["NEA"].cat.categories)))
    golden.assert_matches_golden(shuffled, "demo/roundtrip", source={"tool": "gwaslab"})


def test_golden_detects_changes(golden_dir, monkeypatch):
    df = edge_cases.make("clean")
    monkeypatch.setenv(golden.UPDATE_ENV, "1")
    golden.assert_matches_golden(df, "demo/change", source={"tool": "gwaslab"})
    monkeypatch.delenv(golden.UPDATE_ENV)
    changed = df.copy()
    changed.loc[3, "BETA"] += 0.01
    with pytest.raises(AssertionError, match="BETA"):
        golden.assert_matches_golden(changed, "demo/change", source={"tool": "gwaslab"})
    with pytest.raises(AssertionError, match="n_rows"):
        golden.assert_matches_golden(df.iloc[1:], "demo/change", source={"tool": "gwaslab"})


def test_golden_missing_fails_without_writing(golden_dir, monkeypatch):
    monkeypatch.delenv(golden.UPDATE_ENV, raising=False)
    with pytest.raises(pytest.fail.Exception, match="missing"):
        golden.assert_matches_golden(edge_cases.make("clean"), "demo/absent", source={"tool": "gwaslab"})
    assert not (golden_dir / "demo/absent").exists()


# --- isolation fixture ---------------------------------------------------------------------

def test_options_leak_part1():
    from gwaslab_agent.common.settings import options

    options.paths["__leak_probe__"] = "x"


def test_options_leak_part2():
    from gwaslab_agent.common.settings import options

    assert "__leak_probe__" not in options.paths


def test_golden_compares_status_per_row(tmp_path, monkeypatch):
    """Swapping STATUS between two rows keeps the counts but must fail the golden."""
    df = pd.DataFrame({"CHR": [1, 1], "POS": [10, 20], "EA": ["A", "C"], "NEA": ["G", "T"],
                       "STATUS": pd.array([1980000, 1960000], dtype="Int64")})
    monkeypatch.setattr(golden, "GOLDEN_DIR", tmp_path)
    monkeypatch.setenv(golden.UPDATE_ENV, "1")
    golden.assert_matches_golden(df, "swap", source={"tool": "test"})
    monkeypatch.setenv(golden.UPDATE_ENV, "0")
    golden.assert_matches_golden(df, "swap", source={"tool": "test"})
    swapped = df.assign(STATUS=pd.array(df["STATUS"].iloc[::-1].to_numpy(), dtype="Int64"))
    with pytest.raises(AssertionError, match="STATUS differs in 2 rows"):
        golden.assert_matches_golden(swapped, "swap", source={"tool": "test"})
