"""Per-op time and peak memory on 1M variants (ARCHITECTURE.md §5.7 "Performance", nightly).

Each op of ``_support/op_cases.CASES`` runs once in a fresh interpreter on a seeded synthetic
input (``_support/synthetic.py``, 1,000,000 rows) and must stay within
``budgets.json``: wall time of the op call, and the memory it adds, peak RSS of the process
minus RSS after loading the input (copies and temporaries the op makes).
Marked ``perf``: skipped unless ``GWASLAB_AGENT_PERF=1``. ``GWASLAB_AGENT_BUDGET_FACTOR`` scales the
time budgets on a slower machine.

    GWASLAB_AGENT_PERF=1 pytest test/perf                       # check
    GWASLAB_AGENT_PERF=1 python test/perf/test_op_budgets.py --write   # measure and rewrite budgets

Budgets are the measured value × 3 for time (at least 1 s) and × 1.5 + 100 MB for added
memory, recorded with the machine they were measured on.
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "test"))
from _support.op_cases import CASES, op_id  # noqa: E402

BUDGETS = HERE / "budgets.json"
N_ROWS = 1_000_000
SEED = 7
FACTOR = float(os.environ.get("GWASLAB_AGENT_BUDGET_FACTOR", "1"))
# ID-based cases need IDs of the synthetic input; the rest keep their contract-test arguments
PERF_ARGS = {
    "ops.filter_flanking": {"window_kb": 500},  # variant_ids filled from the input
    "ops.search": {},
    "ops.filter_region": {"region": "1:1-50000000"},
    "ops.random_variants": {"n_variants": 10_000, "seed": 11},
}
pytestmark = pytest.mark.perf


def _manifest() -> dict:
    from gwaslab_agent.common.registry import MANIFEST_PATH, load_manifest

    return {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}


def build_inputs(directory: Path) -> tuple[dict[str, Path], list[str]]:
    """``raw``: the synthetic frame as loaded; ``checked``: after basic_check. Plus 3 IDs."""
    from _support import synthetic
    from gwaslab_agent.sumstats.sumstats import Sumstats

    df = synthetic.sumstats(N_ROWS, SEED)
    raw = Sumstats(df, fmt="gwaslab", verbose=False)
    raw.save(fmt="gsf", out=str(directory / "raw.gsf"), verbose=False)
    raw.basic_check(verbose=False)
    raw.save(fmt="gsf", out=str(directory / "checked.gsf"), verbose=False)
    ids = raw.data["SNPID"].iloc[[10, N_ROWS // 2, N_ROWS - 10]].astype(str).tolist()
    return {"raw": directory / "raw.gsf", "checked": directory / "checked.gsf"}, ids


def _kwargs(case: str, ids: list[str]) -> dict:
    kwargs = dict(PERF_ARGS.get(op_id(case), CASES[case][1]))
    if op_id(case) in ("ops.filter_flanking", "ops.search"):
        kwargs["variant_ids"] = ids
    return kwargs


def measure(case: str, gsfs: dict[str, Path], ids: list[str], manifest: dict) -> dict:
    method = manifest[op_id(case)]["qualname"].split(".")[-1]
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
    proc = subprocess.run([sys.executable, str(HERE / "_run_op.py"), str(gsfs[CASES[case][0]]), method,
                           json.dumps(_kwargs(case, ids))], capture_output=True, text=True, env=env,
                          cwd=ROOT, timeout=900)
    assert proc.returncode == 0, proc.stderr[-2000:]
    return json.loads(proc.stdout.strip().splitlines()[-1])


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return build_inputs(tmp_path_factory.mktemp("perf"))


@pytest.mark.parametrize("case", sorted(CASES))
def test_op_within_budget(case, inputs):
    budgets = json.loads(BUDGETS.read_text())["cases"]
    if case not in budgets:
        pytest.fail(f"no budget for {case}: run test/perf/test_op_budgets.py --write")
    got = measure(case, *inputs, _manifest())
    want = budgets[case]
    assert got["seconds"] <= want["seconds"] * FACTOR, (got, want)
    assert got["peak_mb"] - got["loaded_mb"] <= want["added_mb"], (got, want)


def write() -> None:
    import tempfile

    manifest = _manifest()
    with tempfile.TemporaryDirectory() as tmp:
        gsfs, ids = build_inputs(Path(tmp))
        cases = {}
        for case in sorted(CASES):
            got = measure(case, gsfs, ids, manifest)
            cases[case] = {"seconds": round(max(1.0, 3 * got["seconds"]), 2),
                           "added_mb": round(1.5 * (got["peak_mb"] - got["loaded_mb"]) + 100),
                           "measured": {k: round(v, 2) for k, v in got.items()}}
            print(case, cases[case]["measured"], flush=True)
    BUDGETS.write_text(json.dumps({
        "rows": N_ROWS, "seed": SEED,
        "machine": f"{platform.system()} {platform.machine()}, Python {platform.python_version()}",
        "cases": cases}, indent=1) + "\n")
    print(f"wrote {BUDGETS}")


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))
    if sys.argv[1:] == ["--write"]:
        write()
