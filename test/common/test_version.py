"""gwaslab_info reads the version from its only source, pyproject.toml (common/version.py)."""
import importlib.metadata
import tomllib
from pathlib import Path

from gwaslab_agent.common import version as version_mod

PYPROJECT = Path(__file__).resolve().parents[2] / "pyproject.toml"


def _pyproject_version() -> str:
    return tomllib.loads(PYPROJECT.read_text(encoding="utf-8"))["project"]["version"]


def test_installed_version_matches_pyproject():
    version_mod._package_version.cache_clear()
    assert version_mod.gwaslab_info() == {"version": _pyproject_version()}


def test_source_checkout_without_metadata_reads_pyproject(monkeypatch):
    def missing(name):
        raise importlib.metadata.PackageNotFoundError(name)

    monkeypatch.setattr(version_mod, "version", missing)
    version_mod._package_version.cache_clear()
    try:
        assert version_mod.gwaslab_info()["version"] == _pyproject_version()
    finally:
        version_mod._package_version.cache_clear()
