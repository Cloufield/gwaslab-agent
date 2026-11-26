"""Run the offline examples selected by the documentation test catalog."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "docs/reference/test-catalog.json"
EVIDENCE = ROOT / "docs/tests/evidence.json"


def main() -> int:
    cases = json.loads(CATALOG.read_text(encoding="utf-8"))["tests"]
    selected = [case["id"] for case in cases]
    if not selected:
        raise SystemExit("No docs_case tests found. Run gwaslab-agent dev docs first.")
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True)
    status = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True, check=True)
    EVIDENCE.unlink(missing_ok=True)
    env = {**os.environ, "GWASLAB_AGENT_TEST_DOCS_COMMIT": commit.stdout.strip(),
           "GWASLAB_AGENT_TEST_DOCS_WORKTREE": "1" if status.stdout else "0"}
    return subprocess.run(
        [sys.executable, "-m", "pytest", "-o", "addopts=", "-m", "docs_case and not network",
         "-p", "no:cacheprovider", "--docs-evidence", str(EVIDENCE), *selected],
        cwd=ROOT, env=env,
    ).returncode


if __name__ == "__main__":
    raise SystemExit(main())
