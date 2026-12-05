"""Ensure in-repo ``src/`` is preferred over any installed ``gwaslab`` package."""

from __future__ import annotations

import importlib.util
import os
import shutil
import sys
from pathlib import Path

import pytest

from timing_log import get_timing_log, is_xdist_controller, is_xdist_worker, outcome_to_status

from _support import offline

pytest_plugins = ("_support.docs_evidence",)

ROOT = Path(__file__).resolve().parent.parent
SRC = str(ROOT / "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)


def _put_interpreter_bin_on_path() -> None:
    """Put the running interpreter's ``bin`` first on PATH, as activating its environment does.

    ``envs/<name>/bin/python -m pytest`` without ``conda activate`` otherwise misses the tools
    installed in that environment (bcftools, plink2, ...), and their tests skip. Subprocesses
    inherit the PATH.
    """
    bin_dir = os.path.dirname(sys.executable)
    parts = os.environ.get("PATH", "").split(os.pathsep)
    if bin_dir and bin_dir not in parts:
        os.environ["PATH"] = os.pathsep.join([bin_dir, *parts])


_put_interpreter_bin_on_path()


def pytest_sessionstart(session: pytest.Session) -> None:
    config = session.config
    if is_xdist_worker(config):
        get_timing_log().start_run(
            "pytest",
            mode="xdist_worker",
            worker_id=config.workerinput["workerid"],
        )
    elif is_xdist_controller(config):
        get_timing_log().start_run(
            "pytest",
            mode="xdist_controller",
            worker_count=config.getoption("numprocesses"),
        )
    else:
        get_timing_log().start_run("pytest")


def pytest_runtest_logreport(report: pytest.TestReport) -> None:
    if report.when == "call":
        should_log = True
    elif report.when == "setup" and report.outcome != "passed":
        should_log = True
    else:
        should_log = False

    if not should_log:
        return

    duration = report.duration if report.duration is not None else 0.0
    status = outcome_to_status(report.outcome)
    get_timing_log().record(duration, status, report.nodeid)


def pytest_sessionfinish(session: pytest.Session, exitstatus: int) -> None:
    get_timing_log().finish_run()


def _missing_requirements(item: pytest.Item) -> list[str]:
    missing: list[str] = []
    for mark in item.iter_markers("tool"):
        missing += [f"tool {name}" for name in mark.args if shutil.which(name) is None]
    for mark in item.iter_markers("extra"):
        missing += [f"package {name}" for name in mark.args if importlib.util.find_spec(name) is None]
    for mark in item.iter_markers("reference"):
        missing += [f"reference {path}" for path in mark.args if not (ROOT / path).exists()]
    return missing


SLOW_TESTS = Path(__file__).resolve().parent / "slow_tests.txt"


def _slow_ids() -> set[str]:
    """Node ids listed in ``test/slow_tests.txt`` (regenerate with scripts/update_slow_tests.py)."""
    try:
        lines = SLOW_TESTS.read_text(encoding="utf-8").splitlines()
    except FileNotFoundError:
        return set()
    return {ln.strip() for ln in lines if ln.strip() and not ln.startswith("#")}


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Mark listed slow tests; turn missing tools, extras and references into skips."""
    slow = _slow_ids()
    for item in items:
        if item.nodeid in slow:
            item.add_marker(pytest.mark.slow)
        if item.get_closest_marker("perf") and os.environ.get("GWASLAB_AGENT_PERF") != "1":
            item.add_marker(pytest.mark.skip(reason="performance budget; set GWASLAB_AGENT_PERF=1 (nightly)"))
            continue
        missing = _missing_requirements(item)
        if missing:
            item.add_marker(pytest.mark.skip(reason="missing " + ", ".join(sorted(set(missing)))))


@pytest.fixture(autouse=True)
def _reset_global_state():
    """Restore process-wide mutable state after each test (ARCHITECTURE.md §5.7 "Isolation").

    Only modules already imported are touched, so tests that check ``sys.modules`` are not
    affected. Read-only data caches keyed by path (GTF, HapMap3, recombination rates) are kept:
    they return copies or immutable frames.
    """
    settings = sys.modules.get("gwaslab_agent.common.settings")
    saved_paths = dict(settings.options.paths) if settings else None
    mpl = sys.modules.get("matplotlib")
    saved_rc = dict(mpl.rcParams) if mpl else None
    yield
    if settings is not None:
        settings.options.paths = saved_paths
    run_plan = sys.modules.get("gwaslab_agent.harmonize.run_plan")
    if run_plan is not None:
        run_plan._COMPUTE_PROFILE_CACHE = None
        run_plan._CALIBRATION_CACHE = None
    plt = sys.modules.get("matplotlib.pyplot")
    if plt is not None:
        plt.close("all")
    if saved_rc is not None:
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            dict.update(mpl.rcParams, saved_rc)


# --- offline guard -----------------------------------------------------------------------
# Tests without the ``network`` mark may not reach remote hosts, in this process or in its
# Python subprocesses (test/_support/offline.py). A clean CI runner once downloaded the full
# Ensembl GTF in such a test and ran out of memory.
offline.install()
_OFFLINE_SITE = str(Path(__file__).resolve().parent / "_support" / "offline_site")


@pytest.fixture(autouse=True)
def _offline_unless_marked_network(request, tmp_path_factory, monkeypatch):
    if request.node.get_closest_marker("network") is not None:
        yield
        return
    log = tmp_path_factory.getbasetemp() / "offline-attempts" / f"{abs(hash(request.node.nodeid))}.txt"
    log.parent.mkdir(exist_ok=True)
    log.unlink(missing_ok=True)
    monkeypatch.setenv(offline.ENV, str(log))
    path = os.environ.get("PYTHONPATH")
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join((_OFFLINE_SITE, path)) if path else _OFFLINE_SITE)
    yield
    if log.exists():
        attempts = log.read_text(encoding="utf-8").split()
        pytest.fail(f"test not marked network tried to reach: {', '.join(sorted(set(attempts)))}",
                    pytrace=False)
