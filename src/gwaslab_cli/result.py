"""The stdout JSON result and exit codes of the v5 CLI (ARCHITECTURE.md §4.5)."""

from __future__ import annotations

import json
import sys
from typing import Any


def emit(result: dict[str, Any]) -> None:
    """Write exactly one JSON object to stdout."""
    sys.stdout.write(json.dumps(result, default=str) + "\n")
    sys.stdout.flush()


def error_result(op_id: str | None, exc: BaseException) -> tuple[dict[str, Any], int]:
    """Build the error result and exit code for an exception."""
    to_dict = getattr(exc, "to_dict", None)
    if callable(to_dict):
        error = to_dict()
        code = getattr(exc, "exit_code", 1)
    else:
        error = {"type": type(exc).__name__, "message": str(exc)}
        code = 1
    return {"op": op_id, "status": "error", "error": error}, code
