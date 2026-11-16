"""pipeline/: YAML validation, in-memory run, checkpoints, resume, step records, history."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from gwaslab.common.errors import InputError, UsageError
from gwaslab.pipeline import history, spec
from gwaslab.pipeline.runner import run

RAW = Path(__file__).resolve().parent / "raw" / "realistic_sumstats.tsv"

PIPE = """
pipeline: t
description: test pipeline
params:
  remove: {type: bool, default: false}
inputs:
  sumstats: {kind: sumstats, fmt: auto}
steps:
  - op: qc.fix_chr
    remove: ${remove}
    checkpoint: true
  - op: ops.get_lead
    out: ${out_dir}/leads.tsv
"""


@pytest.fixture()
def pipe_file(tmp_path):
    p = tmp_path / "t.yaml"
    p.write_text(PIPE)
    return p


def test_run_writes_outputs_and_run_json(pipe_file, tmp_path):
    out = tmp_path / "o"
    result = run(pipe_file, inputs={"sumstats": str(RAW)}, out_dir=out, overrides={"remove": "true"}, verbose=False)
    assert result["status"] == "ok"
    assert (out / "leads.tsv").exists()
    state = json.loads((out / "run.json").read_text())
    assert state["status"] == "ok" and [s["op"] for s in state["steps"]] == ["qc.fix_chr", "ops.get_lead"]
    assert Path(state["steps"][0]["checkpoint"]["sumstats"]).exists()
    assert result["checksums"]["sumstats"]


def test_resume_skips_checkpointed_steps(pipe_file, tmp_path):
    out = tmp_path / "o"
    first = run(pipe_file, inputs={"sumstats": str(RAW)}, out_dir=out, verbose=False)
    again = run(pipe_file, inputs={"sumstats": str(RAW)}, out_dir=out, resume=True, verbose=False)
    assert again["resumed_from"] == 2
    assert again["checksums"] == first["checksums"]


def test_resume_refuses_other_pipeline(pipe_file, tmp_path):
    out = tmp_path / "o"
    run(pipe_file, inputs={"sumstats": str(RAW)}, out_dir=out, verbose=False)
    with pytest.raises(UsageError):
        run(pipe_file, inputs={"sumstats": str(RAW)}, out_dir=out, overrides={"remove": "true"},
            resume=True, verbose=False)


@pytest.mark.parametrize("step, message", [
    ("  - op: qc.no_such_op\n", "unknown op"),
    ("  - op: qc.fix_chr\n    bogus: 1\n", "unknown parameter bogus"),
    ("  - op: qc.fix_chr\n    remove: maybe\n", "remove expects bool"),
])
def test_validation_errors(tmp_path, step, message):
    p = tmp_path / "bad.yaml"
    p.write_text("pipeline: bad\ninputs:\n  sumstats: {kind: sumstats}\nsteps:\n" + step)
    with pytest.raises(UsageError, match=message):
        spec.resolve(spec.load(p), inputs={"sumstats": str(RAW)}, out_dir=tmp_path)


def test_required_param_and_inputs(tmp_path):
    p = tmp_path / "req.yaml"
    p.write_text("pipeline: r\nparams:\n  x: {type: path, required: true}\ninputs:\n  sumstats: {kind: sumstats}\n"
                 "steps:\n  - op: qc.fix_chr\n")
    with pytest.raises(UsageError, match="x is required"):
        spec.resolve(spec.load(p), inputs={"sumstats": str(RAW)}, out_dir=tmp_path)
    with pytest.raises(UsageError, match="inputs not given"):
        spec.resolve(spec.load(p), inputs={}, out_dir=tmp_path, overrides={"x": "a"})


def test_missing_input_file(pipe_file, tmp_path):
    with pytest.raises(InputError):
        run(pipe_file, inputs={"sumstats": str(tmp_path / "nope.tsv")}, out_dir=tmp_path, verbose=False)


def test_step_records_and_history():
    from gwaslab.api.io import load

    s = load(str(RAW), fmt="auto", verbose=False)
    s.fix_chr(verbose=False)
    records = history.steps_of(s.meta)
    assert [r["op"] for r in records] == ["io.load", "qc.fix_chr"]
    assert records[0]["inputs"]["path"]["blake2b"]
    pipe = history.as_pipeline(records)
    assert pipe["inputs"]["sumstats"]["fmt"] == "auto"
    assert [s["op"] for s in pipe["steps"]] == ["qc.fix_chr"]
    spec.from_dict(pipe)
