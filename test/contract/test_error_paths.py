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
from gwaslab_agent.common.errors import DependencyError, GwaslabError
from gwaslab_agent.common.history import steps_of
from gwaslab_agent.common.registry import MANIFEST_PATH, load_manifest

MANIFEST = {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}
CASE_ARGS = {op_id(c): kw for c, (_, kw) in CASES.items()}
EDGE_ARGS = {
    "ops.filter_flanking": {"variant_ids": ["1:10177:G:A"], "window_kb": 500},
    "ops.search": {"variant_ids": ["1:10177:G:A"]},
    "ops.filter_region": {"region": "1:1-1000000"},
}
NO_VERBOSE = {"qc.lookup_status"}


def _sumstats(df):
    from gwaslab_agent.sumstats.sumstats import Sumstats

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
        for entry_needs in entry["needs"]:
            cols = entry_needs.split("|")  # "MLOG10P|P": missing only when every alternative is gone
            if all(c in edge_cases.base_frame().columns for c in cols):
                out.append(pytest.param(oid, cols, kwargs, id=f"{oid}-{entry_needs}"))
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


def _any_column_cases():
    """Every op that runs offline on the clean frame, with each statistic column removed in turn."""
    out = []
    offline = ("tool:", "ref:", "network")
    for oid, entry in sorted(MANIFEST.items()):
        if entry["input"] != "sumstats" or oid.startswith(("io.", "reference.", "config.")):
            continue
        if any(r.startswith(offline) and r != "network:optional" for r in entry["requires"]):
            continue
        kwargs = EDGE_ARGS.get(oid, CASE_ARGS.get(oid, {}))
        if any(p.get("required") and p["name"] not in kwargs for p in entry["params"]):
            continue
        if any(p["name"] == "verbose" for p in entry["params"]):
            kwargs = {**kwargs, "verbose": False}
        out.append(pytest.param(oid, kwargs, id=oid))
    return out


@pytest.mark.parametrize("oid, kwargs", _any_column_cases())
def test_missing_column_is_never_a_bare_exception(oid, kwargs, tmp_path, monkeypatch):
    """A column the op reads but does not declare must still fail as a ``GwaslabError``: a ``KeyError``
    from below L4 means ``needs`` is wrong (ARCHITECTURE.md §5.4)."""
    monkeypatch.chdir(tmp_path)  # figures and tables an op writes by default
    method = MANIFEST[oid]["qualname"].split(".")[-1]
    for col in [c for c in edge_cases.base_frame().columns if c != "STATUS"]:
        s = _sumstats(edge_cases.make("clean").drop(columns=col))
        try:
            getattr(s, method)(**kwargs)
        except GwaslabError:
            pass
        except Exception as exc:  # noqa: BLE001 - the point of the test
            pytest.fail(f"{oid} without {col}: {type(exc).__name__}: {exc}")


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


USAGE = [
    ("qc.remove_dup", {"mode": "zz"}),
    ("qc.remove_dup", {"mode": ""}),
    ("qc.remove_dup", {"keep": None}),
    ("qc.remove_dup", {"keep": "middle"}),
    ("ops.get_density", {"window_kb": 0}),
    ("ops.get_density", {"window_kb": -5}),
    ("harmonize.liftover", {"from_build": "19", "to_build": "77"}),
]


@pytest.mark.parametrize("oid, kwargs", USAGE, ids=[f"{o}-{i}" for i, (o, _) in enumerate(USAGE)])
def test_invalid_arguments_are_usage_errors(oid, kwargs, monkeypatch):
    from gwaslab_agent.common.errors import UsageError
    import gwaslab_agent.harmonize.liftover as liftover

    def no_download(**_):
        raise AssertionError("an unknown target build must not fetch a chain file")

    monkeypatch.setattr(liftover, "get_chain", no_download)
    s = _sumstats(edge_cases.make("clean"))
    state = _state(s)
    method = MANIFEST[oid]["qualname"].split(".")[-1]
    with pytest.raises(UsageError):
        getattr(s, method)(verbose=False, **kwargs)
    _assert_untouched(s, state)


def test_io_errors_have_gwaslab_classes(tmp_path):
    import gwaslab_agent as gl
    from gwaslab_agent.common.errors import InputError, UsageError

    with pytest.raises(InputError, match="input file not found"):
        gl.load(str(tmp_path / "missing.tsv"), verbose=False)
    with pytest.raises(UsageError, match="unknown format 'nonsense'"):
        gl.get_format_dict("nonsense")
    s = _sumstats(edge_cases.make("clean"))
    with pytest.raises(UsageError, match="unknown output format"):
        s.save(fmt="nonsense", out=str(tmp_path / "x"), verbose=False)


@pytest.mark.parametrize("argv", [
    ["qc", "fix-chr", "--in", "{missing}", "--out", "{tmp}/o.gsf"],
    ["qc", "fix-chr", "--in", "{missing}", "--out", "{tmp}/o.gsf", "--dry-run"],
    ["run", "qc-standard", "--in", "{missing}", "--out-dir", "{tmp}/run"],
    ["run", "qc-standard", "--in", "{missing}", "--out-dir", "{tmp}/run", "--dry-run"],
], ids=["op", "op-dry-run", "pipeline", "pipeline-dry-run"])
def test_cli_missing_input_is_input_error_with_or_without_dry_run(argv, tmp_path, capsys):
    import json

    from gwaslab_agent_cli import v5

    args = [a.format(missing=tmp_path / "missing.tsv", tmp=tmp_path) for a in argv]
    capsys.readouterr()
    code = v5.main([*args, "--quiet"])
    lines = [line for line in capsys.readouterr().out.splitlines() if line.strip()]
    assert len(lines) == 1, lines  # exactly one JSON object on stdout (§4.5)
    result = json.loads(lines[0])
    assert (code, result["error"]["type"]) == (3, "InputError")


def test_reading_history_is_not_replayed(tmp_path):
    from gwaslab_agent.common.history import as_pipeline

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
