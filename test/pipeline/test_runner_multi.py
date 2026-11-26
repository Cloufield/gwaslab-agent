"""pipeline/runner.py with several inputs: multi-input steps carry their result forward (§4.4, §4.9)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab_agent.pipeline.runner import run
from gwaslab_agent.sumstats.sumstats import load_gsf

HM3_SMALL = Path(__file__).resolve().parents[1] / "fixtures" / "hm3_small.tsv"

PIPE = """
pipeline: m
inputs:
  a: {kind: sumstats, fmt: gwaslab, load: {build: "19"}}
  b: {kind: sumstats, fmt: gwaslab, load: {build: "19"}}
steps:
  - op: qc.basic_check
    on: a
  - op: qc.basic_check
    on: b
  - op: ops.filter_value_multi
    on: [a, b]
    expr: "P_1 < 0.05"
    checkpoint: true
  - op: ops.run_meta_analysis
    on: [b, a]
    out: ${out_dir}/meta.gsf
"""


def _run(tmp_path: Path, **kwargs) -> dict:
    p = tmp_path / "m.yaml"
    p.write_text(PIPE)
    return run(p, inputs={"a": str(HM3_SMALL), "b": str(HM3_SMALL)}, out_dir=tmp_path / "o", verbose=False, **kwargs)


def test_meta_analysis_runs_on_the_filtered_multi_object(tmp_path):
    raw = pd.read_csv(HM3_SMALL, sep="\t")
    n_kept = int((raw["P"] < 0.05).sum())  # both studies are the same file
    result = _run(tmp_path)
    by_op = {s["op"]: s for s in result["steps"]}
    assert by_op["ops.filter_value_multi"]["rows_in"] == len(raw)
    assert by_op["ops.filter_value_multi"]["rows_out"] == n_kept
    assert by_op["ops.run_meta_analysis"]["rows_in"] == n_kept
    meta = load_gsf(tmp_path / "o" / "meta.gsf", verbose=False)
    assert len(meta.data) == n_kept
    # fixed-effect meta-analysis of two identical studies: BETA unchanged, SE / sqrt(2)
    kept = raw[raw["P"] < 0.05].set_index("SNPID")
    got = meta.data.set_index("SNPID").loc[kept.index]
    np.testing.assert_allclose(got["BETA"], kept["BETA"], rtol=1e-9)
    np.testing.assert_allclose(got["SE"], kept["SE"] / np.sqrt(2), rtol=1e-9)
    # the meta GSF carries the step record of the op that made it
    steps = meta.meta["gwaslab"]["steps"]
    assert steps[-1]["op"] == "ops.run_meta_analysis" and steps[-1]["rows_out"] == n_kept


def test_new_object_from_a_multi_op_gets_the_step_and_log_lines():
    from gwaslab_agent.api.io import load
    from gwaslab_agent.sumstats.multi import SumstatsMulti

    a, b = (load(str(HM3_SMALL), fmt="gwaslab", build="19", verbose=False) for _ in range(2))
    result = SumstatsMulti([a, b], verbose=False).run_meta_analysis(verbose=False)
    steps = result.meta["gwaslab"]["steps"]
    assert [s["op"] for s in steps] == ["ops.run_meta_analysis"]
    assert steps[0]["params"] == {"verbose": False} and steps[0]["rows_out"] == 40
    lines = result.log.for_step(0)
    assert lines.splitlines()[0].split(" ", 2)[2].startswith("Start ops.run_meta_analysis")
    assert "Finished ops.run_meta_analysis" in lines.splitlines()[-1]


def test_resume_reloads_the_carried_multi_object(tmp_path):
    first = _run(tmp_path)
    state = json.loads((tmp_path / "o" / "run.json").read_text())
    assert set(state["steps"][2]["checkpoint_multi"]) == {"a+b"}
    again = _run(tmp_path, resume=True)
    assert again["resumed_from"] == 4
    assert again["steps"][-1]["rows_in"] == first["steps"][-1]["rows_in"]
