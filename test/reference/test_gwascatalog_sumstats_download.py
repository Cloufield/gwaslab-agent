"""Test GCST download discovery with the v2 study directory response."""

from pathlib import Path
from types import SimpleNamespace

import pytest

from gwaslab.common.download import NetworkError
from gwaslab.common.settings import options
from gwaslab.reference.gwascatalog import sumstats_download as download


ACCESSION = "GCST90018727"
METADATA_DIRECTORY = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/alternate/{ACCESSION}/"
RAW = f"{ACCESSION}_buildGRCh37.tsv.gz"
HARMONISED = f"{ACCESSION}.h.tsv.gz"


@pytest.mark.parametrize("harmonised, expected", [(True, HARMONISED), (False, RAW)])
def test_download_resolves_metadata_directory(monkeypatch, tmp_path, harmonised, expected):
    requested = []

    def get(url, **kwargs):
        if url.endswith(f"/rest/api/v2/studies/{ACCESSION}"):
            return SimpleNamespace(
                status_code=200, json=lambda: {"full_summary_stats": METADATA_DIRECTORY.rstrip("/")},
            )
        if url == METADATA_DIRECTORY:
            return SimpleNamespace(text=f'<a href="harmonised/">harmonised</a><a href="{RAW}">data</a>')
        if url == METADATA_DIRECTORY + "harmonised/":
            return SimpleNamespace(text=f'<a href="{HARMONISED}">data</a>')
        raise NetworkError(f"Simulated unavailable URL {url}")

    def stream(url, output_path, **kwargs):
        requested.append(url)
        Path(output_path).write_bytes(b"test statistics")

    monkeypatch.setattr(download, "http_get", get)
    monkeypatch.setattr(download, "stream_download", stream)
    monkeypatch.setitem(options.paths, "config", str(tmp_path / "config.json"))
    path = download.download_sumstats(ACCESSION, output_dir=tmp_path, harmonised=harmonised)
    assert Path(path).name == expected
    assert requested == [METADATA_DIRECTORY + ("harmonised/" if harmonised else "") + expected]


def test_download_never_streams_an_unavailable_metadata_directory(monkeypatch, tmp_path):
    def get(url, **kwargs):
        if url.endswith(f"/rest/api/v2/studies/{ACCESSION}"):
            return SimpleNamespace(
                status_code=200, json=lambda: {"full_summary_stats": METADATA_DIRECTORY.rstrip("/")},
            )
        raise NetworkError(f"Simulated unavailable URL {url}")

    def stream(*args, **kwargs):
        pytest.fail("A study directory was passed to stream_download")

    monkeypatch.setattr(download, "http_get", get)
    monkeypatch.setattr(download, "stream_download", stream)
    with pytest.raises(RuntimeError, match=f"Unable to locate downloadable summary statistics for {ACCESSION}"):
        download.download_sumstats(ACCESSION, output_dir=tmp_path)
    assert list(tmp_path.rglob("*.*")) == []
