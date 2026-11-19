"""dtype is part of an op's result (ARCHITECTURE.md §5.7 "Tolerances per column and dtype").

- On canonical input no op changes the dtype of a column it keeps, and every registered
  column stays in its accepted dtype classes (``schema.headers.is_valid_dtype``).
- Fixing ops leave the columns they fix canonical, from any input.
- float32 statistics stay float32 through every op except the canonicalizing ones
  (``check_sanity`` and ``basic_check`` convert checked columns to the canonical dtype, as
  documented), which must produce exactly the canonical dtype.
- Integer columns with missing values stay nullable integers.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from _support import edge_cases
from _support.op_cases import CASES, build_inputs, op_id
from gwaslab.common.registry import MANIFEST_PATH, load_manifest
from gwaslab.schema.headers import canonical_dtype, get, is_valid_dtype

MANIFEST = {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}
CANONICALIZING = {"qc.check_sanity", "qc.basic_check"}
STATS = ("BETA", "SE", "Z", "P", "MLOG10P", "EAF")

# The edge-case frames have different variant IDs from test/raw; ID-based ops need their own.
EDGE_ARGS = {
    "ops.filter_flanking": {"variant_ids": ["1:10177:G:A"], "window_kb": 500},
    "ops.search": {"variant_ids": ["1:10177:G:A"]},
    "ops.filter_region": {"region": "1:1-1000000"},
    "ops.get_ess": None,  # needs N_CASE / N_CONTROL, absent from the edge frames
}


def _call(sumstats, case: str, kwargs: dict):
    method = MANIFEST[op_id(case)]["qualname"].split(".")[-1]
    result = getattr(sumstats, method)(verbose=False, **kwargs)
    return result if result is not None and hasattr(result, "data") else sumstats


def _edge_cases():
    out = []
    for case, (_, kwargs) in sorted(CASES.items()):
        kwargs = EDGE_ARGS.get(op_id(case), kwargs)
        if kwargs is not None:
            out.append(pytest.param(case, kwargs, id=case))
    return out


@pytest.fixture(scope="module")
def gsfs(tmp_path_factory) -> dict[str, Path]:
    return build_inputs(tmp_path_factory.mktemp("dtype"))


@pytest.mark.parametrize("case", sorted(CASES))
def test_canonical_input_keeps_dtypes(case, gsfs):
    from gwaslab.sumstats.sumstats import load_gsf

    s = load_gsf(str(gsfs["checked"]), verbose=False)
    before = {c: str(s.data[c].dtype) for c in s.data.columns}
    out = _call(s, case, CASES[case][1]).data
    changed = {c: (before[c], str(out[c].dtype)) for c in out.columns if c in before and before[c] != str(out[c].dtype)}
    assert changed == {}
    invalid = {c: str(out[c].dtype) for c in out.columns if get(c) and not is_valid_dtype(c, out[c].dtype)}
    assert invalid == {}


@pytest.mark.parametrize("case, fixed", [
    ("qc.basic_check", None),  # None: every registered column
    ("qc.fix_chr", ["CHR"]),
    ("qc.fix_pos", ["POS"]),
    ("qc.check_sanity", ["N", "N_CASE", "N_CONTROL", "EAF", "BETA", "SE", "P", "MLOG10P", "Z", "CHISQ"]),
])
def test_fixing_ops_make_their_columns_canonical(case, fixed, gsfs):
    from gwaslab.sumstats.sumstats import load_gsf

    s = load_gsf(str(gsfs["raw"]), verbose=False)  # dirty input: CHR string, POS object, N float
    out = _call(s, case, {}).data
    cols = [c for c in (fixed or out.columns) if c in out.columns and get(c)]
    invalid = {c: str(out[c].dtype) for c in cols if not is_valid_dtype(c, out[c].dtype)}
    assert invalid == {}


@pytest.mark.parametrize("case, kwargs", _edge_cases())
def test_float32_statistics(case, kwargs):
    from gwaslab.sumstats.sumstats import Sumstats

    s = Sumstats(edge_cases.make("float32_stats"), fmt="gwaslab", verbose=False)
    out = _call(s, case, kwargs).data
    want = {c: (canonical_dtype(c) if op_id(case) in CANONICALIZING else "float32") for c in STATS if c in out}
    assert {c: str(out[c].dtype) for c in want} == want


@pytest.mark.parametrize("case, kwargs", _edge_cases())
def test_integers_with_missing_values_stay_nullable(case, kwargs):
    from gwaslab.sumstats.sumstats import Sumstats

    s = Sumstats(edge_cases.make("nan_N"), fmt="gwaslab", verbose=False)
    out = _call(s, case, kwargs).data
    for c in ("N", "CHR", "POS"):
        if c in out:
            assert str(out[c].dtype) == "Int64", (c, out[c].dtype)
