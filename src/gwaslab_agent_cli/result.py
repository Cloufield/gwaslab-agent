"""The stdout JSON result and exit codes of the v5 CLI (ARCHITECTURE.md §4.5)."""

from __future__ import annotations

import json
import math
import sys
from typing import Any


def emit(result: dict[str, Any]) -> None:
    """Write exactly one strict JSON object to stdout (no ``NaN``/``Infinity`` tokens)."""
    sys.stdout.write(json.dumps(_finite(result), default=str, allow_nan=False) + "\n")
    sys.stdout.flush()


def _finite(value: Any) -> Any:
    """``value`` with non-finite floats replaced by ``None`` (ops' values already are; this guards the rest)."""
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {k: _finite(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_finite(v) for v in value]
    return value


def error_result(op_id: str | None, exc: BaseException) -> tuple[dict[str, Any], int]:
    """Build the error result and exit code for an exception."""
    to_dict = getattr(exc, "to_dict", None)
    if callable(to_dict):
        error = to_dict()
        code = getattr(exc, "exit_code", 1)
    elif _missing_tool(exc):
        tool = _missing_tool(exc)
        error = {
            "type": "DependencyError",
            "message": f"external tool not found: {tool} ({exc})",
            "hint": {"op": op_id, "command": f"install {tool} and put it on PATH"},
        }
        code = 4
    else:
        error = {"type": type(exc).__name__, "message": str(exc)}
        code = 1
    result: dict[str, Any] = {"op": op_id, "status": "error", "error": error}
    partial = getattr(exc, "run_partial", None)  # a failed `gwaslab-agent run`: pipeline, steps so far, failed step
    if isinstance(partial, dict):
        result = {"op": op_id, "pipeline": partial.get("pipeline"), "status": "error", "error": error,
                  "steps": partial.get("steps", []), "failed_step": partial.get("failed_step")}
    return result, code


def _missing_tool(exc: BaseException) -> str | None:
    """Name of the executable when ``exc`` means a command-line tool is missing."""
    import shutil
    import subprocess

    if isinstance(exc, FileNotFoundError) and exc.filename and _raised_in_subprocess(exc):
        name = str(exc.filename)
        if "/" not in name and shutil.which(name) is None:
            return name
    if isinstance(exc, subprocess.CalledProcessError) and exc.returncode == 127:
        cmd = exc.cmd if isinstance(exc.cmd, str) else " ".join(map(str, exc.cmd))
        return cmd.split()[0] if cmd.strip() else "unknown"
    return None


def _raised_in_subprocess(exc: BaseException) -> bool:
    tb = exc.__traceback__
    while tb is not None:
        if tb.tb_frame.f_code.co_filename.endswith("subprocess.py"):
            return True
        tb = tb.tb_next
    return False
