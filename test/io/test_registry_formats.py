"""Detect formats within the requested business data family."""

import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.registry import resolve_format


def test_bed_suffix_is_resolved_by_data_family(tmp_path):
    path = tmp_path / "panel.bed"
    assert resolve_format(path, "genotypes") == "bed"
    assert resolve_format(path, "intervals") == "bed"
    with pytest.raises(InputError, match="Specify format="):
        resolve_format(path, "table")


def test_plink_prefix_requires_format_if_both_are_available(tmp_path):
    for suffix in (".bed", ".pgen"):
        (tmp_path / f"panel{suffix}").touch()
    with pytest.raises(InputError, match="bed, pgen"):
        resolve_format(tmp_path / "panel", "genotypes")
    assert resolve_format(tmp_path / "panel", "genotypes", "pgen") == "pgen"
