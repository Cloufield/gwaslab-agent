"""Start-up import contracts and timing budgets (ARCHITECTURE.md §7.4).

Import checks use one fresh interpreter per probe. With ``GWASLAB_PERF=1``, timing tests
take the median of five runs. ``GWASLAB_BUDGET_FACTOR`` scales timing budgets and defaults
to 2 under pytest-xdist and 1 otherwise.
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

REPO = Path(__file__).resolve().parents[2]
ENV = {"PYTHONPATH": str(REPO / "src"), "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
       "HOME": os.environ.get("HOME", "/tmp")}
FACTOR = float(os.environ.get("GWASLAB_BUDGET_FACTOR", "2" if "PYTEST_XDIST_WORKER" in os.environ else "1"))
RUNS = 5

CLI_BUDGET_S = 0.2
IMPORT_BUDGET_S = 0.5
HEAVY = ("matplotlib", "seaborn", "scipy", "pysam", "h5py", "allel", "requests", "polars")


def _python(code: str) -> dict | list[str]:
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
    except SystemExit as exc:
        if exc.code != 0:
            raise
print(json.dumps(sorted(m for m in sys.modules if m == "gwaslab" or m.startswith("gwaslab."))))
"""


CLI_METADATA_ARGS = pytest.mark.parametrize(
    "args", [["version"], ["list", "ops"], ["describe", "qc.fix_chr"]],
    ids=["version", "list-ops", "describe"],
)


@CLI_METADATA_ARGS
def test_cli_metadata_commands_import_no_gwaslab(args):
    loaded = _python(_CLI_MODULES.format(args=args))
    assert loaded == [], f"gwaslab {' '.join(args)} imported {loaded}"


@pytest.mark.perf
@CLI_METADATA_ARGS
def test_cli_metadata_commands_meet_startup_budget(args):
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
    result = _python(_IMPORT.format(heavy=HEAVY))
    assert not result["heavy"], f"import gwaslab loaded {result['heavy']}"


@pytest.mark.perf
def test_import_gwaslab_meets_startup_budget():
    probe = _IMPORT.format(heavy=HEAVY)
    elapsed = statistics.median(_python(probe)["time"] for _ in range(RUNS))
    print(f"import gwaslab: median {elapsed:.3f} s over {RUNS} runs")
    assert elapsed < IMPORT_BUDGET_S * FACTOR, f"import gwaslab took {elapsed:.3f} s (budget {IMPORT_BUDGET_S} s)"
