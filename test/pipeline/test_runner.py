"""pipeline/: YAML validation, in-memory run, checkpoints, resume, step records, history."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common import history
from gwaslab_agent.pipeline import spec
from gwaslab_agent.pipeline.runner import run

RAW = Path(__file__).resolve().parents[1] / "raw" / "realistic_sumstats.tsv"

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
    assert state["params"] == {"remove": True}  # the resolved value, not the --set text
    assert sorted(p.name for p in out.iterdir()) == ["checkpoints", "leads.tsv", "run.json"]  # no temp file left


def test_resume_skips_checkpointed_steps(pipe_file, tmp_path):
    out = tmp_path / "o"
    first = run(pipe_file, inputs={"sumstats": str(RAW)}, out_dir=out, verbose=False)
    assert json.loads((out / "run.json").read_text())["params"] == {"remove": False}  # the default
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
    from gwaslab_agent.api.io import load

    s = load(str(RAW), fmt="auto", verbose=False)
    s.fix_chr(verbose=False)
    records = history.steps_of(s.meta)
    assert [r["op"] for r in records] == ["io.load", "qc.fix_chr"]
    assert records[0]["inputs"]["path"]["blake2b"]
    pipe = history.as_pipeline(records)
    assert pipe["inputs"]["sumstats"]["fmt"] == "auto"
    assert [s["op"] for s in pipe["steps"]] == ["qc.fix_chr"]
    spec.from_dict(pipe)


REQUIRED = {"harmonize-standard": {"ref_seq": "ref.fa"}, "liftover": {"to_build": "38"},
            "format-convert": {"to_fmt": "ldsc"}}


@pytest.mark.parametrize("name", spec.builtin_names())
def test_builtin_pipelines_validate(name, tmp_path):
    pipe = spec.load(name)
    spec.resolve(pipe, inputs={"sumstats": str(RAW)}, out_dir=tmp_path, overrides=REQUIRED.get(name, {}))
    assert pipe.resolved_steps


def test_builtin_names_cover_architecture():
    assert set(spec.builtin_names()) == {"qc-standard", "harmonize-standard", "liftover", "format-convert",
                                         "ldsc-munge", "plot-standard", "lead-and-novel", "report"}


@pytest.mark.parametrize("name, expected", [
    ("qc-standard", ["qc.gsf"]),
    ("plot-standard", ["mqq.png", "qq.png"]),
])
def test_builtin_pipelines_run(name, expected, tmp_path):
    result = run(name, inputs={"sumstats": str(RAW)}, out_dir=tmp_path, verbose=False)
    assert result["status"] == "ok"
    for f in expected:
        assert (tmp_path / f).exists(), f


def test_history_op_writes_replayable_pipeline(tmp_path):
    from gwaslab_agent.api.io import load

    s = load(str(RAW), fmt="auto", verbose=False)
    s.fix_chr(verbose=False)
    s.fix_pos(verbose=False)
    gsf = tmp_path / "s.gsf"
    s.save(fmt="gsf", out=str(gsf), verbose=False)
    from gwaslab_agent.sumstats.sumstats import load_gsf

    loaded = load_gsf(str(gsf), verbose=False)
    yaml_path = tmp_path / "steps.yaml"
    records = loaded.history(as_pipeline=yaml_path)
    assert [r["op"] for r in records][:3] == ["io.load", "qc.fix_chr", "qc.fix_pos"]
    replay = run(yaml_path, inputs={"sumstats": str(RAW)}, out_dir=tmp_path / "replay", verbose=False)
    direct = load(str(RAW), fmt="auto", verbose=False)
    direct.fix_chr(verbose=False)
    direct.fix_pos(verbose=False)
    from gwaslab_agent.pipeline.outputs import table_checksum

    assert replay["checksums"]["sumstats"] == table_checksum(direct)


def test_gsf_load_continues_history():
    from gwaslab_agent.common.history import as_pipeline

    records = [{"op": "io.load", "params": {"path": "raw.tsv", "fmt": "auto"}},
               {"op": "qc.fill_data", "params": {"cols": ["MLOG10P"]}},
               {"op": "io.load", "params": {"path": "s.gsf"}},
               {"op": "qc.fill_data", "params": {"cols": ["Z"]}}]
    pipe = as_pipeline(records)
    assert [s["op"] for s in pipe["steps"]] == ["qc.fill_data", "qc.fill_data"]
    assert pipe["inputs"]["sumstats"]["fmt"] == "auto"


def test_manual_edit_stops_the_pipeline():
    from gwaslab_agent.common.history import as_pipeline

    records = [{"op": "qc.fill_data", "params": {"cols": ["MLOG10P"]}},
               {"index": 1, "op": "manual_edit", "params": {}, "replayable": False},
               {"op": "qc.fill_data", "params": {"cols": ["Z"]}}]
    pipe = as_pipeline(records)
    assert [s["op"] for s in pipe["steps"]] == ["qc.fill_data"]
    assert "step 1 (manual_edit)" in pipe["description"]


def test_status_is_a_view_of_the_step_records():
    from gwaslab_agent.sumstats.meta import status_from_steps

    records = [{"op": "qc.basic_check", "end": "t1", "params": {"remove": False},
                "events": [{"kind": "substep", "name": "chr", "ran": True},
                           {"kind": "substep", "name": "normalize", "ran": False}]},
               {"op": "harmonize.harmonize", "end": "t2", "params": {"ref_seq": "x.fa"},
                "events": [{"kind": "substep", "name": "check_ref", "ran": True},
                           {"kind": "substep", "name": "flip_allele_stats", "ran": True},
                           {"kind": "substep", "name": "infer_strand", "ran": False}]},
               {"op": "harmonize.liftover", "end": "t3", "params": {"to_build": "38"}}]
    view = status_from_steps(records)
    assert view["basic_check"] == {"performed": True, "last_executed": "t1", "parameters_used": {"remove": False}}
    qc, harm = view["qc_and_harmonization_status"]["qc"], view["qc_and_harmonization_status"]["harmonize"]
    assert qc["chr"]["performed"] and not qc["normalize"]["performed"]
    assert harm["check_ref"]["performed"] and harm["flip_allele_stats"]["performed"]
    assert not harm["infer_strand"]["performed"]
    assert harm["liftover"]["parameters_used"] == {"to_build": "38"}
    assert status_from_steps([])["basic_check"]["performed"] is False


def test_status_invariant_on_every_assignment():
    import pandas as pd
    from gwaslab_agent.schema.status import ensure_status_int
    from gwaslab_agent.sumstats.sumstats import sumstats_from_frame

    ss = sumstats_from_frame(pd.DataFrame({"CHR": [1, 2], "STATUS": ["1999999", "1999999"]}))
    assert ss.data["STATUS"].dtype == "Int64"
    ss.data = pd.DataFrame({"STATUS": pd.Categorical(["1980000"])})
    assert ss.data["STATUS"].dtype == "Int64"
    ss["STATUS"] = 1900000
    assert ss.data["STATUS"].dtype == "Int64"
    assert ensure_status_int(ss.data) is ss.data


# --- input load parameters (ARCHITECTURE.md §4.4) ------------------------------------------

LOAD_PIPE = """
pipeline: l
params:
  build: {type: str, default: "19"}
inputs:
  sumstats:
    kind: sumstats
    fmt: gwaslab
    load: {build: "${build}", nrows: 5}
steps:
  - op: qc.fix_chr
"""


def test_input_load_parameters_reach_io_load(tmp_path):
    p = tmp_path / "l.yaml"
    p.write_text(LOAD_PIPE)
    result = run(p, inputs={"sumstats": str(RAW)}, out_dir=tmp_path / "o", overrides={"build": "38"},
                 verbose=False)
    assert result["steps"][0]["rows_in"] == 5
    pipe = spec.load(p)
    spec.resolve(pipe, inputs={"sumstats": str(RAW)}, out_dir=tmp_path, overrides={"build": "38"})
    assert pipe.inputs["sumstats"]["load"] == {"build": "38", "nrows": 5}


@pytest.mark.parametrize("load, message", [
    ({"no_such": 1}, "unknown io.load parameter no_such"),
    ({"path": "x.tsv"}, "load cannot set path"),
    ({"nrows": "five"}, "load nrows expects int"),
])
def test_input_load_validation(load, message, tmp_path):
    pipe = spec.from_dict({"pipeline": "l", "inputs": {"sumstats": {"kind": "sumstats", "load": load}},
                           "steps": [{"op": "qc.fix_chr"}]})
    with pytest.raises(UsageError, match=message):
        spec.resolve(pipe, inputs={"sumstats": str(RAW)}, out_dir=tmp_path)


def test_input_load_rejected_for_gsf_and_bad_shapes(tmp_path):
    pipe = spec.from_dict({"pipeline": "l", "inputs": {"sumstats": {"kind": "sumstats", "fmt": "gsf",
                                                                    "load": {"build": "19"}}},
                           "steps": [{"op": "qc.fix_chr"}]})
    with pytest.raises(UsageError, match="load applies to tabular sumstats inputs"):
        spec.resolve(pipe, inputs={"sumstats": str(RAW)}, out_dir=tmp_path)
    with pytest.raises(UsageError, match="load must be a mapping"):
        spec.from_dict({"pipeline": "l", "inputs": {"sumstats": {"kind": "sumstats", "load": ["x"]}},
                        "steps": [{"op": "qc.fix_chr"}]})
    with pytest.raises(UsageError, match="unknown keys"):
        spec.from_dict({"pipeline": "l", "inputs": {"sumstats": {"kind": "sumstats", "build": "19"}},
                        "steps": [{"op": "qc.fix_chr"}]})


def test_load_parameters_change_the_resume_fingerprint(tmp_path):
    p = tmp_path / "l.yaml"
    p.write_text(LOAD_PIPE.replace("  - op: qc.fix_chr", "  - op: qc.fix_chr\n    checkpoint: true"))
    run(p, inputs={"sumstats": str(RAW)}, out_dir=tmp_path / "o", verbose=False)
    with pytest.raises(UsageError, match="different pipeline or inputs"):
        run(p, inputs={"sumstats": str(RAW)}, out_dir=tmp_path / "o", overrides={"build": "38"},
            resume=True, verbose=False)


def test_power_pipeline_standalone_models_and_output(tmp_path, capsys):
    import pandas as pd

    import gwaslab_agent as gl

    config = """pipeline: power
steps:
  - op: ops.get_power
    genotype_or: 1.5
  - op: ops.get_power
    genotype_or: 1.5
    or_to_rr: false
  - op: ops.get_power
    genotype_or: 1.5
    or_to_rr: true
  - op: ops.get_beta
    mode: b
    n_case: 1000
    n_control: 2000
    prevalence: 0.3
    n_matrix: 10
    out: ${out_dir}/beta.tsv
    checkpoint: true
"""
    pipe = tmp_path / "power.yaml"
    pipe.write_text(config)
    out_dir = tmp_path / "results"
    expected = [gl.get_power(genotype_or=1.5, or_to_rr=mode, verbose=False)
                for mode in (None, False, True)]
    result = run(pipe, inputs={}, out_dir=out_dir, verbose=False)
    assert [step["value"] for step in result["steps"][:3]] == pytest.approx(expected)
    assert len(set(expected)) == 3
    assert result["outputs"]["step4.out"] == str(out_dir / "beta.tsv")
    exported = pd.read_csv(out_dir / "beta.tsv", sep="\t")
    assert exported.columns.tolist() == ["0", "1"]
    assert not exported.empty
    assert run(pipe, inputs={}, out_dir=out_dir, verbose=False, resume=True)["resumed_from"] == 5
    assert capsys.readouterr() == ("", "")


def test_standalone_pipeline_step_rejects_study_binding():
    pipe = spec.from_dict({"pipeline": "power", "steps": [{"op": "ops.get_power", "on": "study"}]})
    with pytest.raises(UsageError, match="omit 'on'"):
        spec.resolve(pipe, inputs={}, out_dir=".")
