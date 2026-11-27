"""Test GCST download discovery with the v2 study directory response."""

import hashlib
from pathlib import Path
from types import SimpleNamespace

import pytest

from gwaslab_agent.common.download import NetworkError
from gwaslab_agent.common.errors import DependencyError, InputError
from gwaslab_agent.common.settings import options
from gwaslab_agent.reference.gwascatalog import sumstats_download as download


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
    with pytest.raises(NetworkError, match=f"Unable to locate downloadable summary statistics for {ACCESSION}"):
        download.download_sumstats(ACCESSION, output_dir=tmp_path)
    assert list(tmp_path.rglob("*.*")) == []


class _Response(SimpleNamespace):
    def close(self):
        pass


def _no_study_metadata(status):
    """Every metadata endpoint answers 404; the direct download endpoints answer ``status``."""
    def get(url, **kwargs):
        if url.endswith(("/download", "/downloads")):
            return _Response(status_code=status, is_redirect=False, url=url, headers={})
        if url.startswith("https://ftp.ebi.ac.uk/"):
            raise NetworkError(f"HTTP 404 from {url}")
        return _Response(status_code=404)
    return get


@pytest.mark.parametrize("status, error, exit_code", [(404, InputError, 3), (503, NetworkError, 4)])
def test_missing_download_url_error_class(monkeypatch, tmp_path, status, error, exit_code):
    # No URL (Catalog answers 404) is bad input; a server failure (5xx) is a network DependencyError.
    monkeypatch.setattr(download, "http_get", _no_study_metadata(status))
    monkeypatch.setattr(download, "stream_download", lambda *a, **k: pytest.fail("nothing to download"))
    with pytest.raises(error, match=f"Unable to locate downloadable summary statistics for {ACCESSION}") as caught:
        download.download_sumstats(ACCESSION, output_dir=tmp_path)
    assert type(caught.value) is error
    assert caught.value.exit_code == exit_code
    assert issubclass(NetworkError, DependencyError)


def test_md5_mismatch_names_file_expected_and_actual_digest(tmp_path):
    data = tmp_path / "data.tsv.gz"
    data.write_bytes(b"corrupt")
    expected = hashlib.md5(b"intact").hexdigest()
    actual = hashlib.md5(b"corrupt").hexdigest()
    with pytest.raises(InputError) as caught:
        download._verify_catalog_md5(data, {"md5sum": expected}, HARMONISED, 4)
    assert str(caught.value) == (f"MD5 mismatch for downloaded file {HARMONISED}: expected {expected}, "
                                 f"actual {actual}; the download is corrupt or incomplete")


def test_md5_match_marks_metadata_verified_case_insensitively(tmp_path):
    data = tmp_path / "data.tsv.gz"
    data.write_bytes(b"intact")
    metadata = {"md5sum": hashlib.md5(b"intact").hexdigest().upper()}
    download._verify_catalog_md5(data, metadata, HARMONISED, 4)
    assert metadata["md5_verified"] is True


@pytest.mark.parametrize("accession, block", [
    ("GCST005528", "GCST005001-GCST006000"),        # six-digit: was GCST00005001-GCST00006000 (HTTP 404)
    ("GCST000001", "GCST000001-GCST001000"),
    ("GCST006000", "GCST005001-GCST006000"),        # the last accession of a block
    ("GCST90013445", "GCST90013001-GCST90014000"),
])
def test_ftp_directory_block_uses_the_accession_width(accession, block):
    """Paths as listed on ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/ (checked 2026-11-27)."""
    assert download._build_ftp_gcst_dir(accession) == (
        f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{block}/{accession}/")


def test_raw_csv_is_a_sumstats_file_and_several_candidates_are_named():
    from gwaslab_agent.common.log import Log

    entries = ["harmonised/", "GCST006231-meta.yaml", "MAP_AA.csv", "MAP_EA.csv", "md5sum.txt"]
    log = Log(verbose=False)
    assert download._pick_best_sumstats_entry(entries, "GCST006231", False, log=log) == "MAP_AA.csv"
    assert any("2 candidate files (MAP_AA.csv, MAP_EA.csv)" in r["message"] for r in log.records)
    assert download._pick_best_sumstats_entry(["GCST90178620_buildGRCh38.csv.gz"], "GCST90178620", False)


def test_unreadable_directory_names_its_files(monkeypatch, tmp_path):
    def get(url, **kwargs):
        if url.startswith("https://ftp.ebi.ac.uk/") and url.rstrip("/").endswith(ACCESSION):
            return SimpleNamespace(text='<a href="data.zip">d</a><a href="md5sum.txt">m</a>')
        return _no_study_metadata(404)(url, **kwargs)

    monkeypatch.setattr(download, "http_get", get)
    monkeypatch.setattr(download, "stream_download", lambda *a, **k: pytest.fail("nothing to download"))
    with pytest.raises(InputError, match=r"none of the files .*\(data\.zip, md5sum\.txt\)"):
        download.download_sumstats(ACCESSION, output_dir=tmp_path)
