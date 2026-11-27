"""get_recombination_rate against small local maps (offline)."""
from __future__ import annotations

import gzip

import pytest

from gwaslab_agent.common.settings import options
from gwaslab_agent.reference import common_data


@pytest.fixture
def recomb_dir(tmp_path, monkeypatch):
    monkeypatch.setitem(options.paths, "data_directory", str(tmp_path) + "/")
    monkeypatch.setattr(common_data, "_RECOMBINATION_RATE_CACHE", {})
    monkeypatch.setattr(common_data, "get_path", lambda name, **kw: False)  # no recorded download
    base = tmp_path / "recombination" / "hg19"
    base.mkdir(parents=True)
    return base


def _write_map(path, rows):
    with gzip.open(path, "wt") as f:
        f.write("Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n")
        for pos, rate in rows:
            f.write(f"chr\t{pos}\t{rate}\t0\n")


def test_recombination_reads_local_map_and_x_by_name(recomb_dir, monkeypatch):
    _write_map(recomb_dir / "genetic_map_GRCh37_chr1.txt.gz", [(100, 0.5), (200, 1.5)])
    _write_map(recomb_dir / "genetic_map_GRCh37_chrX.txt.gz", [(10, 2.0)])
    monkeypatch.setattr(common_data, "download_ref", lambda *a, **k: pytest.fail("no download expected"))
    out = common_data.get_recombination_rate(1, "19")
    assert out["Position(bp)"].tolist() == [100, 200]
    assert out["Rate(cM/Mb)"].tolist() == [0.5, 1.5]
    assert common_data.get_recombination_rate(23, "19")["Position(bp)"].tolist() == [10]


def test_recombination_downloads_once_into_build_folder(recomb_dir, monkeypatch):
    calls = []

    def fake_download(name, directory=None, **kw):
        calls.append((name, directory))
        _write_map(recomb_dir / "genetic_map_GRCh37_chr2.txt.gz", [(5, 0.1)])
        return directory

    monkeypatch.setattr(common_data, "download_ref", fake_download)
    assert common_data.get_recombination_rate(2, "19")["Position(bp)"].tolist() == [5]
    assert calls == [("recombination_hg19", str(recomb_dir) + "/")]


def test_recombination_unsupported_build_is_empty(recomb_dir):
    out = common_data.get_recombination_rate(1, "hg19")
    assert out.empty and list(out.columns) == ["Rate(cM/Mb)", "Position(bp)"]


def test_recombination_uses_the_recorded_download_directory(recomb_dir, tmp_path, monkeypatch):
    # download_ref("recombination_hg19", directory=custom) records custom/; the map is read from there
    custom = tmp_path / "custom"
    custom.mkdir()
    _write_map(custom / "genetic_map_GRCh37_chr3.txt.gz", [(7, 0.2)])
    monkeypatch.setattr(common_data, "get_path", lambda name, **kw: str(custom) if name == "recombination_hg19" else False)
    monkeypatch.setattr(common_data, "download_ref", lambda *a, **k: pytest.fail("no download expected"))
    assert common_data.get_recombination_rate(3, "19")["Position(bp)"].tolist() == [7]
