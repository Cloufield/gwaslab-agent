"""Start-up budgets (ARCHITECTURE.md §7.4), measured in fresh interpreters.

Times are medians of several runs. On a loaded machine set ``GWASLAB_BUDGET_FACTOR``
(e.g. ``3``) to scale every budget. Under pytest-xdist the other workers load the machine, so the
default factor there is 2 (the heavy-module checks stay strict); run this file alone for exact budgets.
"""
from __future__ import annotations

import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
ENV = {"PYTHONPATH": str(REPO / "src"), "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
       "HOME": os.environ.get("HOME", "/tmp")}
FACTOR = float(os.environ.get("GWASLAB_BUDGET_FACTOR", "2" if "PYTEST_XDIST_WORKER" in os.environ else "1"))
RUNS = 5

CLI_BUDGET_S = 0.2
IMPORT_BUDGET_S = 0.5
HEAVY = ("matplotlib", "seaborn", "scipy", "pysam", "h5py", "allel", "requests", "polars")


def _python(code: str) -> dict:
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=ENV, cwd=REPO,
                          timeout=120)
    assert proc.returncode == 0, proc.stderr
    return json.loads(proc.stdout.strip().splitlines()[-1])


def _cli_wall(args: list[str]) -> float:
    """Median wall time of ``python -m gwaslab_cli.main <args>`` (interpreter start included)."""
    times = []
    for _ in range(RUNS):
        start = time.perf_counter()
        proc = subprocess.run([sys.executable, "-m", "gwaslab_cli.main", *args], capture_output=True,
                              text=True, env=ENV, cwd=REPO, timeout=120)
        times.append(time.perf_counter() - start)
        assert proc.returncode == 0, proc.stderr
    return statistics.median(times)


_CLI_MODULES = """
import contextlib, io, json, sys
from gwaslab_cli.main import main
sys.argv = ["gwaslab", *{args!r}]
with contextlib.redirect_stdout(io.StringIO()):
    try:
        main()
    except SystemExit:
        pass
print(json.dumps(sorted(m for m in sys.modules if m == "gwaslab" or m.startswith("gwaslab."))))
"""


@pytest.mark.parametrize("args", [["version"], ["list", "ops"], ["describe", "qc.fix_chr"]],
                         ids=["version", "list-ops", "describe"])
def test_cli_metadata_commands_are_fast_and_import_no_gwaslab(args):
    loaded = _python(_CLI_MODULES.format(args=args))
    assert loaded == [], f"gwaslab {' '.join(args)} imported {loaded}"
    wall = _cli_wall(args)
    print(f"gwaslab {' '.join(args)}: median {wall:.3f} s over {RUNS} runs")
    assert wall < CLI_BUDGET_S * FACTOR, f"gwaslab {' '.join(args)} took {wall:.3f} s (budget {CLI_BUDGET_S} s)"


_IMPORT = """
import json, sys, time
start = time.perf_counter()
import gwaslab
elapsed = time.perf_counter() - start
heavy = {heavy!r}
print(json.dumps({{"time": elapsed, "heavy": [m for m in heavy if m in sys.modules]}}))
"""


def test_import_gwaslab_is_light():
    runs = [_python(_IMPORT.format(heavy=HEAVY)) for _ in range(RUNS)]
    elapsed = statistics.median(r["time"] for r in runs)
    heavy = runs[-1]["heavy"]
    print(f"import gwaslab: median {elapsed:.3f} s over {RUNS} runs; heavy modules loaded: {heavy}")
    assert not heavy, f"import gwaslab loaded {heavy} (median {elapsed:.3f} s)"
    assert elapsed < IMPORT_BUDGET_S * FACTOR, f"import gwaslab took {elapsed:.3f} s (budget {IMPORT_BUDGET_S} s)"
