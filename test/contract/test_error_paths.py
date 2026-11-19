"""Error paths of ops (ARCHITECTURE.md §4.5, §5.7 "Error paths").

For invalid input an op raises a ``GwaslabError`` (the class sets the CLI exit code), never a
bare Python exception (exit 1, "bug"), and it leaves the object as it was: same table, same
STATUS, no step record. A missing ``needs`` column is either reported or tolerated (some ops
create STATUS when it is absent); it never surfaces as a ``KeyError``.
"""

from __future__ import annotations

import pytest

from _support import edge_cases
from _support.op_cases import CASES, op_id
from gwaslab.common.errors import DependencyError, GwaslabError
from gwaslab.common.history import steps_of
from gwaslab.common.registry import MANIFEST_PATH, load_manifest

MANIFEST = {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}
CASE_ARGS = {op_id(c): kw for c, (_, kw) in CASES.items()}
EDGE_ARGS = {
    "ops.filter_flanking": {"variant_ids": ["1:10177:G:A"], "window_kb": 500},
    "ops.search": {"variant_ids": ["1:10177:G:A"]},
    "ops.filter_region": {"region": "1:1-1000000"},
}
NO_VERBOSE = {"qc.lookup_status"}


def _sumstats(df):
    from gwaslab.sumstats.sumstats import Sumstats

    return Sumstats(df, fmt="gwaslab", verbose=False)


def _state(s):
    return s.data.copy(deep=True), len(steps_of(s.meta))


def _assert_untouched(s, state):
    import pandas as pd

    data, n_steps = state
    pd.testing.assert_frame_equal(s.data, data)
    assert len(steps_of(s.meta)) == n_steps, "a failed op left a step record"


def _missing_column_cases():
    out = []
    for oid, entry in sorted(MANIFEST.items()):
        if entry["input"] != "sumstats" or not entry["needs"]:
            continue
        kwargs = EDGE_ARGS.get(oid, CASE_ARGS.get(oid, {}))
        if any(p.get("required") and p["name"] not in kwargs for p in entry["params"]):
            continue  # needs files or ids this generic test cannot supply
        for col in entry["needs"]:
            if col in edge_cases.base_frame().columns:
                out.append(pytest.param(oid, col, kwargs, id=f"{oid}-{col}"))
    return out


@pytest.mark.parametrize("oid, col, kwargs", _missing_column_cases())
def test_missing_needed_column(oid, col, kwargs):
    s = _sumstats(edge_cases.make("clean").drop(columns=col))
    state = _state(s)
    method = MANIFEST[oid]["qualname"].split(".")[-1]
    extra = {} if oid in NO_VERBOSE else {"verbose": False}
    try:
        getattr(s, method)(**kwargs, **extra)
    except DependencyError:
        _assert_untouched(s, state)  # a missing tool is checked first; fine
    except GwaslabError:
        _assert_untouched(s, state)
    # success is allowed: the op tolerates the absence (e.g. creates STATUS)


INVALID = [
    ("ops.filter_value", {"expr": "P <"}),
    ("ops.filter_value", {"expr": "NO_SUCH_COLUMN > 1"}),
    ("ops.filter_region", {"region": "not-a-region"}),
    ("ops.filter_variants", {"kind": "no_such_kind"}),
    ("ops.filter_status", {}),
    ("ops.filter_status", {"preset": "no_such_preset"}),
    ("ops.random_variants", {"n_variants": -1, "seed": 1}),
    ("qc.fill_data", {"cols": ["NO_SUCH_COLUMN"]}),
    ("qc.fill_data", {"cols": ["MLOG10P", "NO_SUCH_COLUMN"]}),  # nothing is filled either
    ("qc.set_build", {"build": "no_such_build"}),
    ("harmonize.check_ref", {}),
    ("harmonize.assign_rsid", {}),
    ("harmonize.check_ref", {"ref_path": "a.fa", "ref_name": "b"}),
]


def _ids():
    return [f"{(p.values if hasattr(p, 'values') else p)[0]}-{i}" for i, p in enumerate(INVALID)]


@pytest.mark.parametrize("oid, kwargs", INVALID, ids=_ids())
def test_invalid_parameters_raise_gwaslab_errors(oid, kwargs):
    s = _sumstats(edge_cases.make("clean"))
    state = _state(s)
    method = MANIFEST[oid]["qualname"].split(".")[-1]
    with pytest.raises(GwaslabError):
        getattr(s, method)(verbose=False, **kwargs)
    _assert_untouched(s, state)


def test_reading_history_is_not_replayed(tmp_path):
    from gwaslab.common.history import as_pipeline

    s = _sumstats(edge_cases.make("clean"))
    s.fix_chr(verbose=False)
    s.history()
    s.history()
    assert [step["op"] for step in as_pipeline(s.history())["steps"]] == ["qc.fix_chr"]


def test_drawn_seed_is_recorded_and_replays():
    import pandas as pd

    s = _sumstats(edge_cases.make("clean"))
    s.random_variants(n_variants=3, verbose=False)
    record = [r for r in steps_of(s.meta) if r["op"].endswith("random_variants")][-1]
    seed = record["params"].get("seed")
    assert isinstance(seed, int)
    again = _sumstats(edge_cases.make("clean"))
    again.random_variants(n_variants=3, seed=seed, verbose=False)
    pd.testing.assert_frame_equal(again.data, s.data)


def test_set_build_accepts_unknown_and_unchecked_species():
    s = _sumstats(edge_cases.make("clean"))
    s.set_build(build="unknown", verbose=False)
    assert s.meta["gwaslab"]["genome_build"] == "99"
