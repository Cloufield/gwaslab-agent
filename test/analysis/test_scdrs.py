"""scDRS runner: generated script and failure handling."""
from __future__ import annotations

import os

import pytest

import gwaslab_agent.analysis.scdrs as scdrs
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import ProcessResult


def _capture(monkeypatch, code=0):
    calls = []

    def fake(args, **kwargs):
        calls.append(args)
        return ProcessResult(command="bash", returncode=code, output="boom", seconds=0.0)
    monkeypatch.setattr(scdrs, "run_process", fake)
    return calls


def test_score_file_uses_out_folder_and_gs_trait(tmp_path, monkeypatch):
    gs = tmp_path / "given.gs"
    gs.write_text("TRAIT\tGENESET\nHEIGHT\tGENE1:1.0\n")
    calls = _capture(monkeypatch)
    out = scdrs._run_scdrs(None, study="Study1", out_file=str(gs), h5ad_file="cells.h5ad", munge_gs=False,
                           out_dir=str(tmp_path), log=Log(verbose=False))
    script = calls[0][2]
    assert calls[0][:2] == ["bash", "-c"]
    assert script.splitlines()[1] == "set -e"
    assert f"--score-file {os.path.join(str(tmp_path), 'HEIGHT.full_score.gz')} " in script
    assert f"--out-folder {tmp_path} " in script
    assert out == {"gs_file": str(gs), "out_folder": str(tmp_path)}


def test_score_file_from_zscore_header_when_munging(tmp_path, monkeypatch):
    zscore = tmp_path / "z.tsv"
    zscore.write_text("GENE\tBMI\tT2D\nG1\t1.0\t2.0\n")
    calls = _capture(monkeypatch)
    scdrs._run_scdrs(None, zscore_file=str(zscore), h5ad_file="cells.h5ad", out_dir=str(tmp_path),
                     log=Log(verbose=False))
    assert f"--score-file {os.path.join(str(tmp_path), '@.full_score.gz')} " in calls[0][2]
    zscore.write_text("GENE\tBMI\nG1\t1.0\n")
    scdrs._run_scdrs(None, zscore_file=str(zscore), h5ad_file="cells.h5ad", out_dir=str(tmp_path),
                     log=Log(verbose=False))
    assert f"--score-file {os.path.join(str(tmp_path), 'BMI.full_score.gz')} " in calls[1][2]


def test_failed_scdrs_raises(tmp_path, monkeypatch):
    _capture(monkeypatch, code=1)
    with pytest.raises(OpError, match="scDRS failed \\(exit code 1\\)"):
        scdrs._run_scdrs(None, out_dir=str(tmp_path), log=Log(verbose=False))


def test_first_failing_step_stops_the_script(tmp_path):
    fake = tmp_path / "python"
    fake.write_text(f'#!/bin/sh\necho "$2" >> "{tmp_path}/steps.txt"\nexit 1\n')
    fake.chmod(0o755)
    with pytest.raises(OpError, match="scDRS failed"):
        scdrs._run_scdrs(None, python=str(fake), zscore_file="z.tsv", h5ad_file="c.h5ad", out_dir=str(tmp_path),
                         log=Log(verbose=False))
    assert (tmp_path / "steps.txt").read_text().splitlines() == ["munge-gs"]
