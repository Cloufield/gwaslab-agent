"""STATUS golden snapshots: every v4 writer still gives the recorded codes (phase 1 gate).

The snapshots in test/golden/status_v4/ are the reference for the STATUS re-encoding
(ARCHITECTURE §8 step 18). A deliberate change to a writer regenerates them with
``python test/golden/status_cases.py`` and adds a row to docs_build/LOG.md.
"""
import sys
import warnings
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
import status_cases  # noqa: E402


def _diff_report(expected: pd.DataFrame, actual: pd.DataFrame) -> str:
    lines = []
    for step in expected.columns:
        e, a = expected[step], actual[step]
        changed = (e.fillna(-1) != a.fillna(-1))
        if changed.any():
            pairs = pd.Series(list(zip(e[changed].fillna(-1), a[changed].fillna(-1))))
            top = ", ".join(f"{o}->{n} x{c}" for (o, n), c in pairs.value_counts().head(5).items())
            lines.append(f"  {step}: {int(changed.sum())} rows changed ({top})")
    return "\n".join(lines)


@pytest.mark.parametrize("name", list(status_cases.CASES))
def test_status_matches_snapshot(name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        actual = status_cases.CASES[name]()
    expected = status_cases.read_snapshot(name)
    assert list(actual.columns) == list(expected.columns), "steps differ from the snapshot"
    assert actual.index.equals(expected.index), "rows differ from the snapshot"
    report = _diff_report(expected, actual)
    assert not report, (
        f"STATUS differs from test/golden/status_v4/{name}.tsv.gz:\n{report}\n"
        "If the change is deliberate: python test/golden/status_cases.py, and log it in docs_build/LOG.md."
    )


def test_snapshots_cover_every_writer_step():
    # each snapshot step changes STATUS somewhere, except steps that only add columns
    no_status_change = {("chr7", "assign_rsid")}
    for name in status_cases.CASES:
        snap = status_cases.read_snapshot(name)
        cols = list(snap.columns)
        for before, after in zip(cols, cols[1:]):
            moved = (snap[before].fillna(-1) != snap[after].fillna(-1)).any()
            assert moved or (name, after) in no_status_change, f"{name}: step {after} changes no STATUS"
