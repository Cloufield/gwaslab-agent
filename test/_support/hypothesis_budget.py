"""Hypothesis example counts: each property test's full count in CI, a small cap for local runs.

``HYPOTHESIS_PROFILE=full`` (set in .github/workflows/tests.yml) runs every property test with
its own ``max_examples``; otherwise each runs at most ``QUICK_EXAMPLES`` so a local quick run
stays fast. Use ``examples(n)`` wherever a test would write ``max_examples=n``.
"""
from __future__ import annotations

import os

QUICK_EXAMPLES = 25


def full() -> bool:
    return os.environ.get("HYPOTHESIS_PROFILE", "").strip().lower() == "full"


def examples(n: int) -> int:
    """``n`` under the full profile, else ``min(n, QUICK_EXAMPLES)``."""
    return n if full() else min(n, QUICK_EXAMPLES)
