"""Line coverage per layer and package (ARCHITECTURE.md §2, §5.7 "Test strength").

    python scripts/coverage_by_layer.py                     # run the fast tier with coverage
    python scripts/coverage_by_layer.py -- -m "slow or not slow"   # extra pytest arguments
    python scripts/coverage_by_layer.py --json coverage.json       # report an existing run

Report only for now; floors for L0–L2 come with V5_PLAN step T6.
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

# Longest prefix wins; paths are relative to src/.
PACKAGES: list[tuple[str, str]] = [
    ("gwaslab/algorithm/", "L0"),
    ("gwaslab/common/", "L0"),
    ("gwaslab/schema/", "L0"),
    ("gwaslab/io/formats/", "L1"),
    ("gwaslab/reference/", "L1"),
    ("gwaslab/qc/", "L2"),
    ("gwaslab/harmonize/", "L2"),
    ("gwaslab/ops/", "L2"),
    ("gwaslab/io/sumstats/", "L2"),
    ("gwaslab/extension/", "L3"),
    ("gwaslab/analysis/", "L3"),
    ("gwaslab/viz/", "L3"),
    ("gwaslab/sumstats/", "L4"),
    ("gwaslab/api/", "L4"),
    ("gwaslab/pipeline/", "L4"),
    ("gwaslab/__init__.py", "L5"),
    ("gwaslab_cli/", "L5"),
]


def classify(rel: str) -> tuple[str, str]:
    best = ("", "other")
    for prefix, layer in PACKAGES:
        if rel.startswith(prefix) and len(prefix) > len(best[0]):
            best = (prefix, layer)
    return best[1], best[0].rstrip("/").removeprefix("gwaslab/") or rel


def run_pytest(extra: list[str], out: Path) -> int:
    cmd = [sys.executable, "-m", "pytest", "test", "-n", "8", "-q", "-p", "no:cacheprovider",
           "--cov=gwaslab", "--cov=gwaslab_cli", f"--cov-report=json:{out}", "--cov-report=",
           *extra]
    print(" ".join(cmd), file=sys.stderr)
    return subprocess.run(cmd, cwd=ROOT).returncode


def report(cov_json: Path) -> None:
    data = json.loads(cov_json.read_text())
    per_pkg: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for fname, info in data["files"].items():
        p = Path(fname)
        try:
            rel = p.resolve().relative_to(ROOT / "src").as_posix()
        except ValueError:
            parts = p.as_posix().split("/")
            idx = max((i for i, s in enumerate(parts) if s in ("gwaslab", "gwaslab_cli")), default=None)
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", type=Path, help="existing coverage JSON report")
    ap.add_argument("pytest_args", nargs="*", help="extra pytest arguments (after --)")
    args = ap.parse_args()
    if args.json:
        report(args.json)
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "coverage.json"
        code = run_pytest(args.pytest_args, out)
        if not out.exists():
            return code or 1
        report(out)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
