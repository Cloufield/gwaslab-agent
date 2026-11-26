"""Packaging extras (ARCHITECTURE.md §7.2): a missing optional package is a DependencyError naming the extra."""
import pytest

from gwaslab_agent.common.errors import DependencyError
from gwaslab_agent.common.extras import EXTRAS, extra_of
from gwaslab_agent.common.registry import MANIFEST_PATH, check_requires, load_manifest, op


def test_extra_of_maps_import_names():
    assert extra_of("matplotlib.pyplot") == "viz"
    assert extra_of("pysam") == "ref"
    assert extra_of("allel") == "ref"
    assert extra_of("pandas") is None
    assert extra_of(None) is None


def test_op_translates_missing_optional_package():
    @op(group="ops", input="none", output="value")
    def needs_pysam():
        """Read a VCF."""
        raise ModuleNotFoundError("No module named 'pysam'", name="pysam")

    with pytest.raises(DependencyError, match=r"gwaslab-agent\[ref\]") as info:
        needs_pysam()
    assert info.value.exit_code == 4


def test_op_keeps_other_import_errors():
    @op(group="ops", input="none", output="value")
    def broken():
        """Import something unknown."""
        raise ModuleNotFoundError("No module named 'not_a_gwaslab_extra'", name="not_a_gwaslab_extra")

    with pytest.raises(ModuleNotFoundError):
        broken()


def test_check_requires_names_extra(monkeypatch):
    import importlib.util

    monkeypatch.setattr(importlib.util, "find_spec", lambda name: None)
    with pytest.raises(DependencyError, match=r"pip install 'gwaslab-agent\[viz\]'"):
        check_requires(["extra:matplotlib"])


def test_manifest_extras_are_known():
    """Every ``extra:`` requirement in the manifest maps to a packaging extra; figures need viz."""
    for entry in load_manifest(MANIFEST_PATH)["ops"]:
        extras = [r[6:] for r in entry["requires"] if r.startswith("extra:")]
        assert all(e in EXTRAS for e in extras), entry["id"]
        if entry["output"] == "figure":
            assert "matplotlib" in extras, entry["id"]


def test_pyproject_extras_cover_mapping():
    import tomllib
    from pathlib import Path

    pyproject = tomllib.loads((Path(__file__).parents[2] / "pyproject.toml").read_text())
    optional = pyproject["project"]["optional-dependencies"]
    names = {extra: {d.split(";")[0].split("[")[0].split("<")[0].split(">")[0].split("=")[0].strip().lower()
                     for d in deps} for extra, deps in optional.items()}
    for module, (dist, extra) in EXTRAS.items():
        assert dist.lower() in names[extra], (module, extra)
        assert dist.lower() in names["all"], (module, "all")
    core = {d.split("<")[0].split(">")[0].split("=")[0].strip().lower() for d in pyproject["project"]["dependencies"]}
    assert not core & {dist.lower() for dist, _ in EXTRAS.values()}
