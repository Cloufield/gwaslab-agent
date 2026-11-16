"""v5 generated CLI: manifest-only commands, op execution, JSON result and exit codes."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "test" / "raw" / "realistic_sumstats.tsv"


def run(*args: str, cwd: Path = REPO) -> tuple[int, dict, str]:
    proc = subprocess.run(
        [sys.executable, "-m", "gwaslab_cli.main", *args],
        cwd=cwd, capture_output=True, text=True, env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    assert len(lines) == 1, proc.stdout + proc.stderr
    return proc.returncode, json.loads(lines[0]), proc.stderr


def test_list_and_describe_do_not_import_gwaslab():
    code = (
        "import sys; from gwaslab_cli import v5; "
        "v5.main(['list','ops']); v5.main(['describe','qc.fix_chr']); "
        "print(sorted(m for m in sys.modules if m == 'gwaslab' or m.startswith('gwaslab.')), file=sys.stderr)"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"})
    assert proc.returncode == 0, proc.stderr
    assert proc.stderr.strip().splitlines()[-1] == "[]"


def test_describe_schema():
    code, result, _ = run("describe", "qc.fix_chr")
    assert code == 0
    entry = result["value"]
    assert entry["command"] == "gwaslab qc fix-chr"
    assert entry["input"] == "sumstats" and entry["output"] == "sumstats"
    names = {p["name"] for p in entry["params"]}
    assert "remove" in names


def test_unknown_op_is_usage_error():
    code, result, _ = run("qc", "no-such-op")
    assert code == 2
    assert result["status"] == "error" and result["error"]["type"] == "UsageError"


def test_chain_load_fix_lead_plot(tmp_path):
    gsf = tmp_path / "s.gsf"
    code, result, _ = run("io", "load", "--path", str(RAW), "--fmt", "auto", "--out", str(gsf), "--quiet")
    assert code == 0, result
    assert gsf.exists()

    code, result, _ = run("qc", "fix-chr", "--in", str(gsf), "--out", str(gsf), "--quiet")
    assert code == 0, result
    assert result["summary"]["rows_in"] == result["summary"]["rows_out"]

    leads = tmp_path / "leads.tsv"
    code, result, _ = run("ops", "get-lead", "--in", str(gsf), "--out", str(leads), "--quiet")
    assert code == 0, result
    assert leads.exists()

    png = tmp_path / "mqq.png"
    code, result, _ = run("viz", "plot-mqq", "--in", str(gsf), "--out", str(png), "--quiet")
    assert code == 0, result
    assert png.stat().st_size > 0


def test_missing_input_is_input_error(tmp_path):
    code, result, _ = run("qc", "fix-chr", "--in", str(tmp_path / "missing.gsf"), "--out", str(tmp_path / "o.gsf"))
    assert code == 3
    assert result["error"]["type"] == "InputError"


def test_bad_flag_is_usage_error(tmp_path):
    code, result, _ = run("qc", "fix-chr", "--in", "x.gsf", "--bogus", "1")
    assert code == 2


def test_dry_run_runs_nothing(tmp_path):
    out = tmp_path / "o.gsf"
    code, result, _ = run("io", "load", "--path", str(RAW), "--out", str(out), "--dry-run")
    assert code == 0 and result["dry_run"] is True
    assert not out.exists()


def test_manifest_is_current():
    code, result, _ = run("dev", "manifest", "--check")
    assert code == 0, result


@pytest.mark.parametrize("argv", [["version"], ["config"]])
def test_v4_commands_still_routed(argv):
    from gwaslab_cli import v5

    assert not v5.handles(argv)
