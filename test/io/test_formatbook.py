"""Formatbook reads and explicit updates use the configured local path."""

import json
from pathlib import Path

import gwaslab_agent as gl
from gwaslab_agent.common.settings import options
from gwaslab_agent.io.formatbook import get_format_dict
from gwaslab_agent.reference import download


def test_bundled_when_configured_missing(tmp_path, monkeypatch):
    monkeypatch.setitem(options.paths, "formatbook", str(tmp_path / "not-downloaded.json"))
    _, mapping = get_format_dict("gwaslab")
    assert mapping["SNPID"] == "SNPID"


def test_update_formatbook_downloads_v5_to_configured_path(tmp_path, monkeypatch):
    destination = tmp_path / "downloaded.json"
    monkeypatch.setitem(options.paths, "formatbook", str(destination))
    entry = {"meta_data": {"format_name": "example"}, "format_dict": {"marker": "SNPID"}}

    def download_v5(url, output_path):
        assert url == "https://raw.githubusercontent.com/Cloufield/FormatBook/v5/formatbook.json"
        assert output_path == str(destination)
        Path(output_path).write_text(json.dumps({"example": entry}), encoding="utf-8")

    monkeypatch.setattr(download, "stream_download", download_v5)
    gl.update_formatbook()

    assert get_format_dict("example") == (entry["meta_data"], entry["format_dict"])
