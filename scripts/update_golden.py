"""Write golden outputs for the given tests (ARCHITECTURE.md §5.7 "Golden outputs").

    python scripts/update_golden.py test/pipeline/test_runner_builtin_golden.py::test_qc_standard
    python scripts/update_golden.py test/algorithm -k gc_lambda

Runs the tests serially with ``GWASLAB_AGENT_UPDATE_GOLDEN=1``; ``assert_matches_golden`` then
writes ``test/golden/<name>/`` instead of comparing. Review ``git diff test/golden`` and commit
it with the change that caused it. Plain test runs never write goldens.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__, file=sys.stderr)
        print("error: name the tests to update (node ids, paths or -k)", file=sys.stderr)
        return 2
    env = {**os.environ, "GWASLAB_AGENT_UPDATE_GOLDEN": "1"}
    code = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-n", "0",
                           "-m", "slow or not slow", *argv], cwd=ROOT, env=env).returncode
    subprocess.run(["git", "status", "--short", "test/golden"], cwd=ROOT)
    return code


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
