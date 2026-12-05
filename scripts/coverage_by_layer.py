"""Line coverage per layer and package (ARCHITECTURE.md §2, §5.7 "Test strength").

    python scripts/coverage_by_layer.py                     # use pytest's default selection
    python scripts/coverage_by_layer.py --check -- -m "not network and not manual_io"  # CI
    python scripts/coverage_by_layer.py -- -m "not manual_io"  # include slow tests
    python scripts/coverage_by_layer.py --json coverage.json       # report an existing run
    python scripts/coverage_by_layer.py --check                    # fail below a floor
    python scripts/coverage_by_layer.py --raise-floors             # lift floors to the run

L0–L2 have a line-coverage floor per layer in ``test/coverage_floors.json`` (§5.7 "Test
strength"). ``--check`` exits 1 when a layer falls below its floor; ``--raise-floors`` sets
each floor to the run's coverage rounded down, minus a 1-point margin for machines that skip
tool-dependent tests, and never lowers one. Floors are measured with the CI selection.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FLOORS = ROOT / "test" / "coverage_floors.json"
FLOORED = ("L0", "L1", "L2")
MARGIN = 1.0

# Longest prefix wins; paths are relative to src/.
PACKAGES: list[tuple[str, str]] = [
    ("gwaslab_agent/algorithm/", "L0"),
    ("gwaslab_agent/common/", "L0"),
    ("gwaslab_agent/schema/", "L0"),
    ("gwaslab_agent/io/", "L1"),
    ("gwaslab_agent/reference/", "L1"),
    ("gwaslab_agent/qc/", "L2"),
    ("gwaslab_agent/harmonize/", "L2"),
    ("gwaslab_agent/ops/", "L2"),
    ("gwaslab_agent/io/sumstats/", "L1"),  # ARCHITECTURE.md §3 "L1 io/sumstats/"
    ("gwaslab_agent/extension/", "L3"),
    ("gwaslab_agent/analysis/", "L3"),
    ("gwaslab_agent/viz/", "L3"),
    ("gwaslab_agent/sumstats/", "L4"),
    ("gwaslab_agent/phenotype/", "L4"),
    ("gwaslab_agent/api/", "L4"),
    ("gwaslab_agent/pipeline/", "L4"),
    ("gwaslab_agent/__init__.py", "L5"),
    ("gwaslab_agent_cli/", "L5"),
]


def classify(rel: str) -> tuple[str, str]:
    best = ("", "other")
    for prefix, layer in PACKAGES:
        if rel.startswith(prefix) and len(prefix) > len(best[0]):
            best = (prefix, layer)
    return best[1], best[0].rstrip("/").removeprefix("gwaslab_agent/") or rel


def run_pytest(extra: list[str], out: Path) -> int:
    cmd = [sys.executable, "-m", "pytest", "test", "-n", "8", "-q", "-p", "no:cacheprovider",
           "--cov=gwaslab_agent", "--cov=gwaslab_agent_cli", f"--cov-report=json:{out}", "--cov-report=",
           *extra]
    print(" ".join(cmd), file=sys.stderr)
    return subprocess.run(cmd, cwd=ROOT).returncode


def report(cov_json: Path) -> dict[str, float]:
    data = json.loads(cov_json.read_text())
    per_pkg: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for fname, info in data["files"].items():
        p = Path(fname)
        try:
            rel = p.resolve().relative_to(ROOT / "src").as_posix()
        except ValueError:
            parts = p.as_posix().split("/")
            idx = max((i for i, s in enumerate(parts) if s in ("gwaslab_agent", "gwaslab_agent_cli")), default=None)
            if idx is None:
                continue
            rel = "/".join(parts[idx:])
        s = info["summary"]
        key = classify(rel)
        per_pkg[key][0] += s["num_statements"]
        per_pkg[key][1] += s["covered_lines"]
    per_layer: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for (layer, _), (n, c) in per_pkg.items():
        per_layer[layer][0] += n
        per_layer[layer][1] += c
    print(f"{'layer':6} {'package':22} {'stmts':>7} {'covered':>8} {'%':>6}")
    for layer in sorted(per_layer):
        for (lay, pkg), (n, c) in sorted(per_pkg.items()):
            if lay == layer:
                print(f"{lay:6} {pkg:22} {n:7d} {c:8d} {100 * c / max(n, 1):6.1f}")
        n, c = per_layer[layer]
        print(f"{layer:6} {'= layer total':22} {n:7d} {c:8d} {100 * c / max(n, 1):6.1f}\n")
    return {layer: 100 * c / max(n, 1) for layer, (n, c) in per_layer.items()}


def check(pct: dict[str, float]) -> int:
    floors = json.loads(FLOORS.read_text())
    low = {k: (round(pct.get(k, 0.0), 1), v) for k, v in floors.items() if pct.get(k, 0.0) < v}
    for k, (got, floor) in low.items():
        print(f"{k}: {got}% is below the floor {floor}%", file=sys.stderr)
    return 1 if low else 0


def raise_floors(pct: dict[str, float]) -> None:
    floors = json.loads(FLOORS.read_text()) if FLOORS.exists() else {}
    for k in FLOORED:
        floors[k] = max(floors.get(k, 0.0), float(int(pct.get(k, 0.0)) - MARGIN))
    FLOORS.write_text(json.dumps(floors, indent=1) + "\n")
    print(f"floors: {floors}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", type=Path, help="existing coverage JSON report")
    ap.add_argument("--check", action="store_true", help="exit 1 when an L0–L2 layer is below its floor")
    ap.add_argument("--raise-floors", action="store_true", help="lift the floors to this run (never lowers)")
    ap.add_argument("pytest_args", nargs="*", help="extra pytest arguments (after --)")
    args = ap.parse_args()

    def finish(pct: dict[str, float], code: int) -> int:
        if args.raise_floors:
            raise_floors(pct)
        if args.check:
            floor_result = check(pct)
            code = code or floor_result
        return code

    if args.json:
        return finish(report(args.json), 0)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "coverage.json"
        code = run_pytest(args.pytest_args, out)
        if not out.exists():
            return code or 1
        return finish(report(out), code)


if __name__ == "__main__":
    raise SystemExit(main())
