"""Formatbook reads use the configured local book, else the bundled one."""

import json

import gwaslab_agent as gl
from gwaslab_agent.common.settings import options
from gwaslab_agent.io.formatbook import get_format_dict
from gwaslab_agent.reference import download


def test_bundled_when_configured_missing(tmp_path, monkeypatch):
    monkeypatch.setitem(options.paths, "formatbook", str(tmp_path / "not-downloaded.json"))
    _, mapping = get_format_dict("gwaslab")
    assert mapping["SNPID"] == "SNPID"


def test_configured_book_replaces_the_bundled_one(tmp_path, monkeypatch):
    destination = tmp_path / "custom.json"
    entry = {"meta_data": {"format_name": "example"}, "format_dict": {"marker": "SNPID"}}
    destination.write_text(json.dumps({"example": entry}), encoding="utf-8")
    monkeypatch.setitem(options.paths, "formatbook", str(destination))

    assert get_format_dict("example") == (entry["meta_data"], entry["format_dict"])


def test_formatbook_is_not_updated_at_run_time():
    assert not hasattr(gl, "update_formatbook")
    assert not hasattr(download, "update_formatbook")
