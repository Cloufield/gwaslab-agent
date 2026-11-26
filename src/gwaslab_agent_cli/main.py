"""``gwaslab`` entry point: every command goes to the v5 dispatcher (ARCHITECTURE.md §4.3)."""

from __future__ import annotations

import sys
from typing import Optional


def main(argv: Optional[list[str]] = None) -> None:
    """Run ``gwaslab`` with ``argv`` (default ``sys.argv[1:]``) and exit with the §4.5 code."""
    from gwaslab_agent_cli import v5

    raise SystemExit(v5.main(sys.argv[1:] if argv is None else list(argv)))


if __name__ == "__main__":
    main()
