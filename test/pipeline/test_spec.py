"""pipeline/spec.py: hand-written YAML is read as written and malformed specs fail before any step (§4.4)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.pipeline import spec

RAW = str(Path(__file__).resolve().parents[1] / "raw" / "realistic_sumstats.tsv")

TWO_INPUTS = """
pipeline: two
inputs:
  a: {kind: sumstats, fmt: gwaslab}
  b: {kind: sumstats, fmt: gwaslab}
steps:
"""


def _resolve(text: str, tmp_path: Path, inputs: dict | None = None) -> spec.Pipeline:
    p = tmp_path / "p.yaml"
    p.write_text(text)
    return spec.resolve(spec.load(p), inputs=inputs or {"sumstats": RAW}, out_dir=tmp_path)


def test_unquoted_on_key_is_the_on_field(tmp_path):
    text = TWO_INPUTS + "  - op: qc.basic_check\n    on: b\n  - op: ops.run_meta_analysis\n    on: [a, b]\n"
    assert True in yaml.safe_load(text)["steps"][0]  # YAML 1.1 reads the bare key `on` as true
    pipe = _resolve(text, tmp_path, {"a": RAW, "b": RAW})
    assert [s.on for s in pipe.resolved_steps] == [["b"], ["a", "b"]]


@pytest.mark.parametrize("text, message", [
    ("pipeline: x\nversion: one\nsteps:\n  - op: qc.fix_chr\n", "version must be an integer"),
    ("pipeline: x\nparams: [a]\nsteps:\n  - op: qc.fix_chr\n", "params must be a mapping"),
    ("pipeline: x\ninputs: [x]\nsteps:\n  - op: qc.fix_chr\n", "inputs must be a mapping"),
    ("pipeline: x\nsteps:\n  - op: [a]\n", "op must be an op id"),
    ("pipeline: x\nsteps:\n  - op: qc.fix_chr\n    checkpoint: 'false'\n", "checkpoint must be true or false"),
    ("pipeline: x\nsteps:\n  - op: qc.fix_chr\n    'on': {a: 1}\n", "'on' must be an input name"),
    ("pipeline: x\nsteps:\n  - op: qc.fix_chr\n    off: 1\n", "keys must be names"),
])
def test_malformed_spec_is_a_usage_error(text, message):
    with pytest.raises(UsageError, match=message):
        spec.from_dict(yaml.safe_load(text))


def test_checkpoint_stays_boolean(tmp_path):
    text = ("pipeline: x\ninputs:\n  sumstats: {kind: sumstats}\nsteps:\n"
            "  - op: qc.fix_chr\n    checkpoint: true\n  - op: qc.fix_pos\n")
    assert [s.checkpoint for s in _resolve(text, tmp_path).resolved_steps] == [True, False]


@pytest.mark.parametrize("step, message", [
    ("  - op: ops.run_meta_analysis\n", r"step 1: pipeline has several inputs; set 'on' \(ops.run_meta_analysis"),
    ("  - op: ops.run_meta_analysis\n    'on': a\n", "needs at least 2 inputs in 'on'"),
    ("  - op: qc.basic_check\n    'on': [a, b]\n", "runs on one sumstats input"),
    ("  - op: qc.basic_check\n", "set 'on' \\(qc.basic_check runs on one input\\)"),
])
def test_on_is_checked_before_the_first_step(step, message, tmp_path):
    with pytest.raises(UsageError, match=message):
        _resolve(TWO_INPUTS + step, tmp_path, {"a": RAW, "b": RAW})


@pytest.mark.parametrize("text, message", [
    ("inputs:\n  sumstats: {kind: sumstats, fmt: nosuchfmt}\nsteps:\n  - op: qc.fix_chr\n",
     "input sumstats: unknown format 'nosuchfmt'"),
    ("inputs:\n  sumstats: {kind: sumstats}\nsteps:\n  - op: io.save\n    fmt: nosuchfmt\n    out: x\n",
     r"step 1 \(io.save\): unknown format 'nosuchfmt'"),
    ("inputs:\n  sumstats: {kind: sumstats}\nsteps:\n  - op: io.save\n    fmt: auto\n    out: x\n",
     "unknown format 'auto'"),  # auto reads, it does not write
])
def test_formats_are_checked_before_the_first_step(text, message, tmp_path):
    with pytest.raises(UsageError, match=message):
        _resolve("pipeline: x\n" + text, tmp_path)


@pytest.mark.parametrize("fmt", ["gsf", "ldsc", "ssf", "vcf", "bed", "parquet"])
def test_known_save_formats_pass(fmt, tmp_path):
    text = f"pipeline: x\ninputs:\n  sumstats: {{kind: sumstats}}\nsteps:\n  - op: io.save\n    fmt: {fmt}\n    out: x\n"
    assert _resolve(text, tmp_path).resolved_steps[0].params["fmt"] == fmt
