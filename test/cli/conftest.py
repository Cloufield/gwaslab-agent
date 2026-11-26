"""Shared fixtures for CLI tests."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

from _support.cli import checkout_cli_env

# Ensure `src/` is importable when tests run without an editable install.
REPO_ROOT = Path(__file__).resolve().parents[2]
_SRC = REPO_ROOT / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

EXAMPLES_CLI = REPO_ROOT / "examples" / "10_cli"


@pytest.fixture(scope="session")
def gwaslab_bin(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Directory containing a `gwaslab` executable that runs the in-repo CLI."""
    bindir = tmp_path_factory.mktemp("gwaslab_bin")
    wrapper = bindir / "gwaslab-agent"
    wrapper.write_text(
        f'#!/usr/bin/env bash\nexec "{sys.executable}" -m gwaslab_agent_cli.main "$@"\n',
        encoding="utf-8",
    )
    wrapper.chmod(0o755)
    return bindir


@pytest.fixture
def gwaslab_env(gwaslab_bin: Path) -> dict[str, str]:
    """Environment: `gwaslab` on PATH, headless matplotlib, in-repo packages on PYTHONPATH."""
    env = checkout_cli_env()
    env["PATH"] = str(gwaslab_bin) + os.pathsep + env.get("PATH", "")
    env.setdefault("MPLBACKEND", "Agg")
    return env


@pytest.fixture
def example_cli_workdir(tmp_path: Path) -> Path:
    """Mirror the examples' input paths and give them a local output directory."""
    work = tmp_path / "examples" / "10_cli"
    work.mkdir(parents=True)
    for pattern in ("*.sh", "*.py"):
        for script in EXAMPLES_CLI.glob(pattern):
            (work / script.name).symlink_to(script)
    test_dir = tmp_path / "test"
    (test_dir / "output").mkdir(parents=True)
    for name in ("raw", "ref"):
        (test_dir / name).symlink_to(REPO_ROOT / "test" / name, target_is_directory=True)
    return work
