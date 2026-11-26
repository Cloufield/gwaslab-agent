"""MTAG runner: command line, failure handling and input checks (fake mtag.py)."""
from __future__ import annotations

import json
import sys

import pandas as pd
import pytest

from gwaslab_agent.analysis.mtag import _run_mtag
from gwaslab_agent.common.errors import InputError, OpError
from gwaslab_agent.common.log import Log


def _table():
    stats = {f"{c}_{i}": [0.1, 0.2] for c in ("Z", "P", "EAF", "N") for i in (1, 2)}
    return pd.DataFrame({"rsID": ["rs1", "rs2"], "CHR": [1, 1], "POS": [1, 2], "EA": ["A", "C"], "NEA": ["G", "T"],
                         **stats})


def _fake(tmp_path, code):
    script = tmp_path / "mtag.py"
    script.write_text("import json, sys\n"
                      f"json.dump(sys.argv[1:], open({str(tmp_path / 'argv.json')!r}, 'w'))\n"
                      f"sys.exit({code})\n")
    return str(script)


def test_command_line_is_run_synchronously(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    out = _run_mtag(_table(), python=sys.executable, mtag=_fake(tmp_path, 0), special_flags="--foo",
                    perfect_gencov=True, fdr=True, ld_ref_panel="ld", out_prefix=str(tmp_path / "res"),
                    traits=["a", "b"], log=Log(verbose=False))
    argv = json.loads((tmp_path / "argv.json").read_text())  # exists on return: no background job
    assert argv == ["--foo", "--perfect_gencov", "--fdr", "--ld_ref_panel", "ld",
                    "--sumstats", f"{out['input_1']},{out['input_2']}", "--out", str(tmp_path / "res"),
                    "--n_min", "0", "--stream_stdout"]
    assert not list(tmp_path.glob("*.sh"))
    written = pd.read_csv(out["input_2"], sep="\t")
    assert list(written.columns) == ["snpid", "chr", "bpos", "a1", "a2", "z", "pval", "freq", "n"]


def test_failed_mtag_raises(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(OpError, match="MTAG failed \\(exit code 2\\)"):
        _run_mtag(_table(), python=sys.executable, mtag=_fake(tmp_path, 2), out_prefix=str(tmp_path / "res"),
                  log=Log(verbose=False))


def test_missing_study_column_is_an_input_error(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(InputError, match="EAF_2"):
        _run_mtag(_table().drop(columns=["EAF_2"]), python=sys.executable, mtag=_fake(tmp_path, 0),
                  log=Log(verbose=False))
    assert not (tmp_path / "argv.json").exists()
