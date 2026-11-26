"""Opt-in pytest reporting of the small public inputs and outputs a test selects."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import tempfile

import pytest


def _snapshot(value: dict) -> dict:
    # Only explicit JSON values are accepted. Do not serialize dataframes, paths,
    # captured logs, exceptions or arbitrary objects.
    if not isinstance(value, dict):
        raise TypeError("documentation evidence must be a dictionary")
    payload = json.dumps(value, allow_nan=False)
    if len(payload.encode("utf-8")) > 16_384:
        raise ValueError("documentation evidence exceeds 16 KiB")
    return json.loads(payload)


class Case:
    def __init__(self, branches):
        self.data = {}
        self.branches = set(branches)

    def describe(self, inputs: dict, expected: dict) -> None:
        self.data.update(inputs=_snapshot(inputs), expected=_snapshot(expected))

    def describe_workflow(self, settings: dict, scenarios: list[tuple]) -> None:
        """Record (condition, branch IDs, input, expected) for each result row."""
        rows = {label: {"branches": list(branches), "input": inputs}
                for label, branches, inputs, _ in scenarios}
        expected = {label: outcome for label, _, _, outcome in scenarios}
        assert len(rows) == len(scenarios), "Workflow conditions must be unique"
        assert {branch for row in rows.values() for branch in row["branches"]} == self.branches
        self.describe(settings, expected)
        self.data["workflow_rows"] = _snapshot(rows)

    def verify(self, actual: dict, *, tolerances: dict[str, dict[str, float]] | None = None) -> None:
        expected = self.data["expected"]
        comparisons = {
            key: pytest.approx(value, **tolerances[key]) if tolerances and key in tolerances else value
            for key, value in expected.items()
        }
        actual = self.data["actual"] = _snapshot(actual)
        self.data["checks"] = {key: key in actual and actual[key] == value for key, value in comparisons.items()}
        for key, passed in self.data["checks"].items():
            assert passed, f"{key}: expected {comparisons[key]!r}, got {actual.get(key)!r}"


@pytest.fixture
def docs_case(request):
    marker = request.node.get_closest_marker("docs_case")
    case = Case(marker.args[1:] if marker else ())
    request.node._docs_case = case
    return case


def pytest_addoption(parser):
    parser.addoption("--docs-evidence", type=Path, help="Write the serial run of docs_case tests to JSON.")


def pytest_configure(config):
    path = config.getoption("--docs-evidence")
    if path is not None:
        if config.getoption("numprocesses", 0):
            raise pytest.UsageError("--docs-evidence requires a serial pytest run")
        config.pluginmanager.register(Evidence(path), "documentation-evidence")


class Evidence:
    def __init__(self, path: Path):
        self.path = path
        self.cases = {}

    @pytest.hookimpl(hookwrapper=True)
    def pytest_runtest_makereport(self, item, call):
        outcome = yield
        report = outcome.get_result()
        if not item.get_closest_marker("docs_case"):
            return
        entry = self.cases.setdefault(item.nodeid, {"status": "not run", "seconds": 0.0})
        entry["seconds"] += report.duration
        if report.failed:
            entry["status"] = "failed"
            entry["phase"] = report.when
        elif entry["status"] != "failed":
            if report.skipped:
                entry["status"] = "skipped"
                entry["phase"] = report.when
            elif report.when == "call":
                entry["status"] = "passed"
        case = getattr(item, "_docs_case", None)
        if case is not None:
            entry.update(case.data)
        if report.when == "call" and report.passed and "checks" not in entry:
            entry.update(status="failed", phase="evidence")

    def pytest_sessionfinish(self, session, exitstatus):
        if exitstatus == pytest.ExitCode.OK and any(entry.get("phase") == "evidence" for entry in self.cases.values()):
            exitstatus = session.exitstatus = pytest.ExitCode.TESTS_FAILED
        data = {
            "schema": 1,
            "commit": os.environ.get("GWASLAB_AGENT_TEST_DOCS_COMMIT"),
            "working_tree": os.environ.get("GWASLAB_AGENT_TEST_DOCS_WORKTREE") == "1",
            "run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "exit_code": int(exitstatus),
            "cases": {nodeid: {**entry, "seconds": round(entry["seconds"], 3)}
                      for nodeid, entry in sorted(self.cases.items())},
        }
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=self.path.parent, mode="w", encoding="utf-8", delete=False) as file:
            pending = Path(file.name)
            try:
                json.dump(data, file, ensure_ascii=False, allow_nan=False)
                file.write("\n")
                file.close()
                pending.replace(self.path)
            finally:
                pending.unlink(missing_ok=True)
