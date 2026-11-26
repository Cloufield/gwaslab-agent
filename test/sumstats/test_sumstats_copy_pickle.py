"""Sumstats object plumbing: copy independence, offload/reload, pickle and GSF round trips,
manual-edit tracking after a GSF load, and the get_ess wrapper (src/gwaslab_agent/sumstats/sumstats.py)."""

import os

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.sumstats.pickle import load_pickle
from gwaslab_agent.sumstats.sumstats import Sumstats


def _frame(n: int = 6) -> pd.DataFrame:
    return pd.DataFrame({
        "SNPID": [f"1:{100 * (i + 1)}" for i in range(n)], "CHR": [1] * n, "POS": [100 * (i + 1) for i in range(n)],
        "EA": ["A", "C", "G", "A", "C", "T"][:n], "NEA": ["G", "T", "A", "C", "A", "G"][:n],
        "EAF": [0.3] * n, "BETA": [0.1] * n, "SE": [0.05] * n,
        "P": [1e-9, 0.5, 0.2, 0.01, 0.3, 0.4][:n], "N": [1000] * n,
    })


@pytest.fixture
def sumstats():
    return Sumstats(_frame(), fmt="gwaslab", build="19", study="A", verbose=False)


@pytest.fixture
def in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)  # offload writes to ./<id>
    return tmp_path


def test_copy_is_independent(sumstats):
    copy = sumstats.copy()
    assert copy.id != sumstats.id and copy.id == id(copy)
    assert copy.tmp_path != sumstats.tmp_path
    assert copy.mapper is not sumstats.mapper and copy.chromosomes is not sumstats.chromosomes
    copy.data.loc[0, "BETA"] = 9.0
    copy.meta["gwaslab"]["study_name"] = "X"
    copy.log.write("only-in-copy", verbose=False)
    assert sumstats.data.loc[0, "BETA"] == 0.1
    assert sumstats.meta["gwaslab"]["study_name"] == "A"
    assert "only-in-copy" not in sumstats.log.log_text
    copy.data = copy.data.head(2)  # a manual edit on the copy is recorded on the copy only
    assert copy.meta["gwaslab"]["steps"][-1]["op"] == "manual_edit"
    assert [s["op"] for s in sumstats.meta["gwaslab"].get("steps", [])] == []


@pytest.mark.parametrize("first", ["original", "copy"])
def test_offload_reload_of_copy_and_original_are_independent(in_tmp, sumstats, first):
    copy = sumstats.copy()
    copy.filter_value(expr="P < 0.05", verbose=False)
    objs = {"original": sumstats, "copy": copy}
    expected = {"original": [100, 200, 300, 400, 500, 600], "copy": [100, 400]}
    sumstats.offload()
    copy.offload()
    assert "data" not in sumstats.__dict__ and "data" not in copy.__dict__
    second = "copy" if first == "original" else "original"
    for name in (first, second):
        objs[name].reload()
        assert objs[name].data["POS"].tolist() == expected[name]
    assert not os.path.exists(sumstats.tmp_path) and not os.path.exists(copy.tmp_path)


def test_pickle_round_trip(tmp_path, sumstats):
    sumstats.basic_check(verbose=False)
    sumstats.get_gc(verbose=False)
    path = tmp_path / "s.pkl"
    sumstats.to_pickle(str(path))
    back = load_pickle(str(path))
    pd.testing.assert_frame_equal(back.data, sumstats.data)
    assert back._build == "19" and back.build == "19"
    assert back.species == "homo sapiens"
    assert [s["op"] for s in back.meta["gwaslab"]["steps"]] == ["qc.basic_check", "ops.get_gc"]
    back.data = back.data.head(1)
    assert back.meta["gwaslab"]["steps"][-1]["op"] == "manual_edit"


def test_to_pickle_keeps_existing_file(tmp_path, sumstats):
    path = tmp_path / "s.pkl"
    path.write_bytes(b"keep")
    sumstats.to_pickle(str(path))
    assert path.read_bytes() == b"keep"


def test_gsf_load_tracks_manual_edits_and_builds_helpers(tmp_path, sumstats):
    path = tmp_path / "a.gsf"
    sumstats.save(fmt="gsf", out=str(path), verbose=False)
    loaded = gl.load(str(path), verbose=False)
    assert loaded._tracking is True
    assert loaded.mapper.build == "19" and loaded.mapper.species == "homo sapiens"
    assert loaded.chromosomes.species == "homo sapiens"
    n_steps = len(loaded.meta["gwaslab"]["steps"])
    loaded.data = loaded.data.head(2)
    steps = loaded.meta["gwaslab"]["steps"]
    assert len(steps) == n_steps + 1
    assert steps[-1]["op"] == "manual_edit" and steps[-1]["rows_in"] == 6 and steps[-1]["rows_out"] == 2


def test_gsf_load_does_not_log_path_creation(tmp_path, sumstats):
    path = tmp_path / "a.gsf"
    sumstats.save(fmt="gsf", out=str(path), verbose=False)
    loaded = gl.load_gsf(str(path), verbose=False)
    assert "Path component detected" not in loaded.log.log_text
    assert "Creating path" not in loaded.log.log_text
    assert loaded.tmp_path == f"./{loaded.id}"


def test_get_ess_value_through_wrapper(sumstats):
    out = sumstats.get_ess(value=2500.0, verbose=False)
    assert out is sumstats
    np.testing.assert_array_equal(sumstats.data["N_EFF"].to_numpy(dtype=float), np.full(6, 2500.0))
    assert sumstats.meta["gwaslab"]["steps"][-1]["op"] == "ops.get_ess"
    assert sumstats.meta["gwaslab"]["steps"][-1]["params"]["value"] == 2500.0


def test_get_ess_formula_through_wrapper():
    frame = _frame(3).assign(N_CASE=[1000, 500, 0], N_CONTROL=[3000, 500, 100])
    s = Sumstats(frame, fmt="gwaslab", build="19", verbose=False)
    s.get_ess(verbose=False)
    # 4 * case * control / (case + control): 4*1000*3000/4000, 4*500*500/1000, zero cases -> 0
    np.testing.assert_allclose(s.data["N_EFF"].to_numpy(dtype=float), [3000.0, 1000.0, 0.0], rtol=1e-12)


def test_history_appends_its_own_step(sumstats):
    """As docs/SumstatsObject.md states: each history() call is recorded as an io.history step."""
    sumstats.get_ess(value=10.0, verbose=False)
    sumstats.history()
    sumstats.history()
    assert [s["op"] for s in sumstats.meta["gwaslab"]["steps"]] == ["ops.get_ess", "io.history", "io.history"]
