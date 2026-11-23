"""CLI with multi-study inputs: N single GSFs or one multi GSF (``multi``/``viz``/``ops`` groups)."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "test" / "raw" / "realistic_sumstats.tsv"


def run(*args: str) -> tuple[int, dict]:
    proc = subprocess.run(
        [sys.executable, "-m", "gwaslab_cli.main", *args],
        cwd=REPO, capture_output=True, text=True,
        env={"PYTHONPATH": str(REPO / "src"), "PATH": os.environ.get("PATH", "/usr/bin:/bin"), "MPLBACKEND": "Agg"},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    assert len(lines) == 1, proc.stdout + proc.stderr
    return proc.returncode, json.loads(lines[0])


@pytest.fixture(scope="module")
def gsfs(tmp_path_factory):
    import gwaslab as gl

    d = tmp_path_factory.mktemp("multi_cli")
    df = pd.read_csv(RAW, sep="\t")
    flipped = df.iloc[3:].copy()
    flipped["EA"], flipped["NEA"] = flipped["NEA"].values, flipped["EA"].values
    flipped["BETA"] = -flipped["BETA"]
    flipped["EAF"] = 1 - flipped["EAF"]
    paths = []
    for name, frame in (("A", df.iloc[:9].copy()), ("B", flipped), ("C", df.copy())):
        path = d / f"{name}.gsf"
        gl.Sumstats(frame, fmt="gwaslab", study=name, verbose=False).save(fmt="gsf", out=str(path), verbose=False)
        paths.append(path)
    return d, paths


def test_merge_two_gsfs_to_multi_gsf(gsfs):
    d, (a, b, _c) = gsfs
    out = d / "ab.gsf"
    code, result = run("multi", "merge", "--in", str(a), "--in", str(b), "--out", str(out), "--quiet")
    assert code == 0, result
    assert result["outputs"]["out"] == str(out)
    from gwaslab.sumstats.multi import is_multi_gsf, load_multi_gsf

    assert is_multi_gsf(out)
    m = load_multi_gsf(out, verbose=False)
    assert m.names == ["A", "B"] and len(m.data) == 12


def test_pairwise_op_on_two_gsfs_and_multi_gsf(gsfs):
    d, (a, b, _c) = gsfs
    fig = d / "miami.png"
    code, result = run("viz", "plot-miami", "--in", str(a), "--in", str(b), "--out", str(fig), "--quiet")
    assert code == 0, result
    assert fig.exists()

    merged = d / "ab2.gsf"
    run("multi", "merge", "--in", str(a), "--in", str(b), "--out", str(merged), "--quiet")
    table = d / "long.tsv"
    code, result = run("multi", "to-long", "--in", str(merged), "--out", str(table), "--quiet")
    assert code == 0, result
    long = pd.read_csv(table, sep="\t")
    assert set(long["STUDY"]) == {"A", "B"}


def test_wrong_number_of_studies_is_usage_error(gsfs):
    _d, (a, b, c) = gsfs
    code, result = run("viz", "plot-miami", "--in", str(a), "--in", str(b), "--in", str(c), "--out", "x.png",
                       "--quiet")
    assert code == 2
    assert result["error"]["type"] == "UsageError"
    code, result = run("multi", "merge", "--in", str(a), "--out", "x.gsf", "--quiet")
    assert code == 2


def test_multi_gsf_to_single_study_op_is_usage_error(gsfs):
    d, (a, b, _c) = gsfs
    merged = d / "ab3.gsf"
    run("multi", "merge", "--in", str(a), "--in", str(b), "--out", str(merged), "--quiet")
    code, result = run("qc", "fix-chr", "--in", str(merged), "--out", str(d / "x.gsf"), "--quiet")
    assert code == 2
    assert result["error"]["type"] == "UsageError"


def test_meta_analysis_from_three_gsfs(gsfs):
    d, paths = gsfs
    out = d / "meta.gsf"
    args = [x for p in paths for x in ("--in", str(p))]
    code, result = run("ops", "run-meta-analysis", *args, "--out", str(out), "--quiet")
    assert code == 0, result
    import gwaslab as gl

    meta = gl.load_gsf(str(out), verbose=False)
    assert len(meta.data) == 12


def test_pipeline_multi_steps(gsfs, tmp_path):
    from gwaslab.pipeline.runner import run as run_pipeline

    d, (a, b, _c) = gsfs
    spec = {
        "pipeline": "multi-demo",
        "inputs": {"a": {"kind": "sumstats", "fmt": "gsf"}, "b": {"kind": "sumstats", "fmt": "gsf"}},
        "steps": [
            {"op": "multi.merge", "on": ["a", "b"], "out": str(tmp_path / "ab.gsf")},
            {"op": "ops.run_meta_analysis", "on": ["a", "b"], "out": str(tmp_path / "meta.gsf")},
        ],
    }
    import yaml

    pipe_file = tmp_path / "multi.yaml"
    pipe_file.write_text(yaml.safe_dump(spec))
    result = run_pipeline(pipe_file, inputs={"a": str(a), "b": str(b)}, out_dir=tmp_path / "run", verbose=False)
    assert result["status"] == "ok", result
    from gwaslab.sumstats.multi import is_multi_gsf

    assert is_multi_gsf(tmp_path / "ab.gsf")
    assert (tmp_path / "meta.gsf").exists()
