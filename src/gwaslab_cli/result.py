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
    return {"op": op_id, "status": "error", "error": error}, code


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
