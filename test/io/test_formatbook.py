"""Formatbook reading falls back to the bundled book without downloading."""

from gwaslab.common.settings import options
from gwaslab.io.formatbook import get_format_dict


def test_bundled_when_configured_missing(tmp_path):
    options.paths["formatbook"] = str(tmp_path / "not-downloaded.json")
    _, mapping = get_format_dict("gwaslab")
    assert mapping["SNPID"] == "SNPID"
