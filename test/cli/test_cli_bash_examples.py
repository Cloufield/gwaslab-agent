"""Check shell examples and run complete workflows on demand."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXAMPLES_CLI_DIR = REPO_ROOT / "examples" / "10_cli"
EXAMPLE_DIRS = [EXAMPLES_CLI_DIR, REPO_ROOT / "examples" / "11_report"]

# Mirrors examples shipped with the repo (no network).
BASH_EXAMPLES_OFFLINE = [
    "01_basic_qc.sh",
    pytest.param("02_harmonize.sh", marks=pytest.mark.tool("bcftools")),  # --ref-infer / --ref-rsid-vcf
    "03_liftover.sh",
    "04_format_conversion.sh",
    "05_plot.sh",
    pytest.param("07_pipeline.sh", marks=pytest.mark.tool("bcftools")),  # ref_rsid_vcf
    "09_variant_filters.sh",
    "10_fill.sh",
]

# Needs GWAS Catalog / external services.
BASH_EXAMPLES_NETWORK = [
    "06_extract.sh",
    "08_utility.sh",
]


def _name(entry) -> str:
    return entry.values[0] if hasattr(entry, "values") else entry


def _run(script: str, workdir: Path, env: dict[str, str]) -> None:
    proc = subprocess.run(
        ["bash", str(workdir / script)], cwd=str(workdir), env={**env, "OUT_REF": "../../test/output"},
        capture_output=True, text=True, timeout=900,
    )
    assert proc.returncode == 0, f"{script} failed\n--- stdout ---\n{proc.stdout}\n--- stderr ---\n{proc.stderr}"


def test_cli_example_scripts_present() -> None:
    """Every example script exists, and every script under examples/10_cli is listed here."""
    listed = {_name(e) for e in BASH_EXAMPLES_OFFLINE + BASH_EXAMPLES_NETWORK}
    shipped = {p.name for p in EXAMPLES_CLI_DIR.glob("[0-9]*.sh")}
    assert listed == shipped


@pytest.mark.parametrize("path", [p for d in EXAMPLE_DIRS for p in sorted(d.glob("*.sh"))], ids=lambda p: p.name)
def test_examples_use_v5_grammar(path: Path) -> None:
    """No v4 flag invocations (`gwaslab-agent --input ...`) or removed modules (ARCHITECTURE.md §4.7)."""
    text = path.read_text(encoding="utf-8")
    assert not re.search(r"^[ \t]*gwaslab-agent[ \t]+(\\\n\s*)?-", text, re.MULTILINE), path
    assert "gwaslab_agent_cli.cli" not in text
    syntax = subprocess.run(["bash", "-n", str(path)], capture_output=True, text=True, timeout=30)
    assert syntax.returncode == 0, syntax.stderr


@pytest.mark.parametrize("script", BASH_EXAMPLES_OFFLINE)
@pytest.mark.manual_io
def test_bash_example_offline(script: str, example_cli_workdir: Path, gwaslab_env: dict[str, str]) -> None:
    """Offline examples complete with exit code 0."""
    _run(script, example_cli_workdir, gwaslab_env)


@pytest.mark.manual_io
def test_bash_example_extract_offline_part(example_cli_workdir: Path, gwaslab_env: dict[str, str]) -> None:
    """06_extract.sh without its GWAS Catalog steps."""
    _run("06_extract.sh", example_cli_workdir, {**gwaslab_env, "OFFLINE": "1"})


@pytest.mark.network
@pytest.mark.manual_io
@pytest.mark.parametrize("script", BASH_EXAMPLES_NETWORK)
def test_bash_example_network(script: str, example_cli_workdir: Path, gwaslab_env: dict[str, str]) -> None:
    _run(script, example_cli_workdir, gwaslab_env)


def test_gwaslab_module_invocation(gwaslab_env: dict[str, str]) -> None:
    """`gwaslab-agent version` through the PATH wrapper prints one JSON object."""
    proc = subprocess.run(["gwaslab-agent", "version"], capture_output=True, text=True, timeout=60, env=gwaslab_env)
    assert proc.returncode == 0, proc.stderr
    assert '"op": "version"' in proc.stdout
