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


def test_every_auto_preset_reads_a_position_column(tmp_path):
    path = tmp_path / "study.tsv"
    path.write_text("rsid\tchromosome\tposition\tA0\tA1\tbeta\tse\tp\nrs1\t1\t100\tA\tG\t0.1\t0.02\t0.001\n",
                    encoding="utf-8")
    for fmt in ("auto", "auto_0", "auto_ref"):
        study = gl.load(str(path), fmt=fmt, verbose=False)
        assert study.data["POS"].tolist() == [100], fmt
    assert gl.load(str(path), fmt="auto_0", verbose=False).data[["EA", "NEA"]].astype(str).values.tolist() == [["A", "G"]]
