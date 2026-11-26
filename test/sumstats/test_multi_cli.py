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
        [sys.executable, "-m", "gwaslab_agent_cli.main", *args],
        cwd=REPO, capture_output=True, text=True,
        env={"PYTHONPATH": str(REPO / "src"), "PATH": os.environ.get("PATH", "/usr/bin:/bin"), "MPLBACKEND": "Agg"},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    assert len(lines) == 1, proc.stdout + proc.stderr
    return proc.returncode, json.loads(lines[0])


@pytest.fixture(scope="module")
def gsfs(tmp_path_factory):
    import gwaslab_agent as gl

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
    from gwaslab_agent.sumstats.multi import is_multi_gsf, load_multi_gsf

    assert is_multi_gsf(out)
    m = load_multi_gsf(out, verbose=False)
    assert m.names == ["A", "B"] and len(m.data) == 12


def test_align_to_template_gsf_uses_the_same_orientation_as_merge(gsfs):
    import gwaslab_agent as gl

    d, (a, b, _c) = gsfs
    out = d / "template_aligned.gsf"
    code, result = run("harmonize", "align-to-template", "--in", str(b), "--template", str(a),
                       "--out", str(out), "--quiet")
    assert code == 0, result
    template, study = (gl.load_gsf(path, verbose=False) for path in (a, b))
    multi = gl.SumstatsMulti([template, study], keep_all_variants=False, verbose=False).study(2)
    columns = ["SNPID", "EA", "NEA", "BETA", "EAF", "STATUS"]
    aligned = gl.load_gsf(out, verbose=False).data
    pd.testing.assert_frame_equal(aligned[columns], multi[columns], check_categorical=False)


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
    import gwaslab_agent as gl

    meta = gl.load_gsf(str(out), verbose=False)
    assert len(meta.data) == 12

    merged = d / "abc.gsf"
    code, result = run("multi", "merge", *args, "--out", str(merged), "--quiet")
    assert code == 0, result
    from_merged = d / "meta_from_merged.gsf"
    code, result = run("ops", "run-meta-analysis", "--in", str(merged), "--out", str(from_merged), "--quiet")
    assert code == 0, result
    pd.testing.assert_frame_equal(gl.load_gsf(str(from_merged), verbose=False).data, meta.data)

    studies = [gl.load_gsf(str(p), verbose=False) for p in paths]
    api = gl.SumstatsMulti(studies, verbose=False).run_meta_analysis(verbose=False)
    expected = api.data.reset_index(drop=True)
    written = meta.data.reset_index(drop=True)
    assert list(written.columns) == list(expected.columns)
    for col in expected.columns:
        if pd.api.types.is_float_dtype(expected[col]):
            assert written[col].to_numpy(dtype=float) == pytest.approx(
                expected[col].to_numpy(dtype=float), rel=1e-12, nan_ok=True), col
        else:
            assert written[col].astype(str).tolist() == expected[col].astype(str).tolist(), col


@pytest.mark.parametrize("random_effects", [False, True])
def test_meta_analysis_cli_matches_python(gsfs, tmp_path, random_effects):
    import gwaslab_agent as gl
    from gwaslab_agent.pipeline.outputs import table_checksum

    _d, paths = gsfs
    out = tmp_path / "meta.gsf"
    flag = "--random-effects" if random_effects else "--no-random-effects"
    code, result = run("ops", "run-meta-analysis", *[x for p in paths for x in ("--in", str(p))], flag,
                       "--out", str(out), "--quiet")
    assert code == 0, result
    cli = gl.load_gsf(result["outputs"]["out"], verbose=False)
    api = gl.SumstatsMulti([gl.load_gsf(str(p), verbose=False) for p in paths],
                           verbose=False).run_meta_analysis(random_effects=random_effects, verbose=False)
    assert list(cli.data.columns) == list(api.data.columns)
    assert table_checksum(cli) == table_checksum(api)


def test_pipeline_multi_steps(gsfs, tmp_path):
    from gwaslab_agent.pipeline.runner import run as run_pipeline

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
    from gwaslab_agent.sumstats.multi import is_multi_gsf

    assert is_multi_gsf(tmp_path / "ab.gsf")
    assert (tmp_path / "meta.gsf").exists()
