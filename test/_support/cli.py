"""Environment for subprocesses that test the checkout's CLI."""

import os
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "src"


def checkout_cli_env() -> dict[str, str]:
    env = os.environ.copy()
    path = env.get("PYTHONPATH")
    env["PYTHONPATH"] = os.pathsep.join((str(SRC), path)) if path else str(SRC)
    return env
