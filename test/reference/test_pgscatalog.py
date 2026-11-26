"""Offline acceptance tests for the Catalog download and data-management workflow."""

import gzip
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier
from types import SimpleNamespace

import pytest
from requests import exceptions

import gwaslab_agent as gl
from gwaslab_agent.common.download import NetworkError, ebi_file_request
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common import settings
from gwaslab_agent.reference import pgscatalog
from gwaslab_agent.reference.download import update_record
from gwaslab_agent.reference.gwascatalog import sumstats_download as gwascatalog
from gwaslab_agent_cli.v5 import main

PGS = "PGS000001"
GCST = "GCST90002446"
PGS_ROOT = f"https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{PGS}/ScoringFiles/"
GWAS_ROOT = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{GCST}/"


def scoring_file(build=None, accession=PGS):
    header = ["###PGS CATALOG SCORING FILE", f"#pgs_id={accession}", "#genome_build=GRCh37"]
    columns = ["effect_allele", "effect_weight", "chr_name", "chr_position"]
    row = ["A", "0.5", "1", "100"]
    if build:
        header.append(f"#HmPOS_build={build}")
        columns.extend(("hm_chr", "hm_pos"))
        row.extend(("1", "100"))
    return gzip.compress(("\n".join(header + ["\t".join(columns), "\t".join(row)]) + "\n").encode())


@pytest.fixture
def local_registry(tmp_path, monkeypatch):
    monkeypatch.setitem(settings.options.paths, "config", str(tmp_path / "config.json"))
    monkeypatch.setitem(settings.options.paths, "data_directory", str(tmp_path / "data"))
    return tmp_path


@pytest.fixture
def pgs_server(monkeypatch):
    files = {PGS_ROOT + f"{PGS}.txt.gz": scoring_file()}
    builds = {}
    for build in ("GRCh37", "GRCh38"):
        url = PGS_ROOT + f"Harmonized/{PGS}_hmPOS_{build}.txt.gz"
        files[url] = scoring_file(build)
        builds[build] = {"positions": url}
    score = {"id": PGS, "ftp_scoring_file": PGS_ROOT + f"{PGS}.txt.gz", "ftp_harmonized_scoring_files": builds}
    requests = []

    def api(url, **kwargs):
        requests.append(url)
        assert url == f"https://www.pgscatalog.org/rest/score/{PGS}"
        return score

    def stream(url, output_path, **kwargs):
        requests.append(url)
        Path(output_path).write_bytes(files[url])

    monkeypatch.setattr(pgscatalog, "get_json", api)
    monkeypatch.setattr(pgscatalog, "stream_download", stream)
    return score, files, requests


@pytest.fixture
def gwas_server(monkeypatch):
    raw_name = f"{GCST}_buildGRCh37.tsv.gz"
    harmonised_name = f"{GCST}.h.tsv.gz"
    raw_url, harmonised_url = GWAS_ROOT + raw_name, GWAS_ROOT + "harmonised/" + harmonised_name
    payload = gzip.compress(b"chromosome\tbase_pair_location\n1\t100\n")
    checksum = hashlib.md5(payload).hexdigest()
    files = {
        raw_url: payload,
        harmonised_url: payload,
        GWAS_ROOT + "md5sum.txt": f"{checksum}  {raw_name}\n".encode(),
        GWAS_ROOT + "harmonised/md5sum.txt": f"{checksum}  {harmonised_name}\n".encode(),
        harmonised_url + "-meta.yaml": b"genome_assembly: GRCh38\n",
    }

    def resolve(accession, timeout, log, harmonised):
        assert accession == GCST
        return harmonised_url if harmonised else raw_url

    def get(url, **kwargs):
        names = [name.removeprefix(url) for name in files if name.startswith(url)]
        return SimpleNamespace(text="".join(f'<a href="{name}">data</a>' for name in names if "/" not in name))

    def stream(url, output_path, **kwargs):
        Path(output_path).write_bytes(files[url])

    monkeypatch.setattr(gwascatalog, "_find_sumstats_download_url", resolve)
    monkeypatch.setattr(gwascatalog, "http_get", get)
    monkeypatch.setattr(gwascatalog, "stream_download", stream)
    return files, raw_url, harmonised_url


def test_pgs_versions_cache_and_existing_reader(local_registry, pgs_server):
    paths = {build: gl.download_pgs(PGS.lower(), build=build) for build in (None, "GRCh37", "GRCh38")}
    assert len(set(paths.values())) == 3
    for build, path in paths.items():
        assert gl.io.read_score(path).metadata["harmonized_build"] == build
    _, _, requests = pgs_server
    requests.clear()
    assert gl.download_pgs(PGS, build="hg38") == paths["GRCh38"]
    assert not requests
    assert set(gl.check_downloaded_ref(kind="pgs", source="pgs_catalog")) == {PGS, f"{PGS}:GRCh37", f"{PGS}:GRCh38"}


def test_pgs_missing_build_and_failed_overwrite_preserve_old_data(local_registry, pgs_server, monkeypatch):
    score, files, _ = pgs_server
    path = Path(gl.download_pgs(PGS, build="GRCh37"))
    previous = path.read_bytes()
    registry = (local_registry / "config.json").read_bytes()
    url = score["ftp_harmonized_scoring_files"]["GRCh37"]["positions"]
    for bad_file in (scoring_file("GRCh38"), scoring_file("GRCh37", accession="PGS000002"), previous[:-5]):
        files[url] = bad_file
        with pytest.raises(InputError, match="Invalid PGS scoring file"):
            gl.download_pgs(PGS, build="GRCh37", overwrite=True)
        assert path.read_bytes() == previous
        assert (local_registry / "config.json").read_bytes() == registry
    files[url] = previous
    monkeypatch.setattr(settings, "_write_registry", lambda *args: pytest.fail("unchanged registry should not be rewritten"))
    assert gl.download_pgs(PGS, build="GRCh37", overwrite=True) == str(path)
    del score["ftp_harmonized_scoring_files"]["GRCh38"]
    with pytest.raises(InputError, match="no GRCh38"):
        gl.download_pgs(PGS, build="GRCh38")


def test_gwas_checksum_versions_and_no_clobber(local_registry, gwas_server):
    files, _, harmonised_url = gwas_server
    raw = gl.download_sumstats(GCST, harmonised=False)
    harmonised = gl.download_sumstats(GCST)
    entries = gl.check_downloaded_ref(kind="sumstats")
    assert all(entry["md5_verified"] for entry in entries.values())
    assert gl.get_path(GCST) == harmonised
    assert gl.get_path(f"{GCST}:raw") == raw
    assert Path(entries[f"{GCST}:harmonised"]["meta_yaml"]["local_path"]).is_file()
    assert entries[f"{GCST}:raw"]["md5_file"] != entries[f"{GCST}:harmonised"]["md5_file"]
    previous = Path(harmonised).read_bytes()
    files[harmonised_url] = b"corrupt data"
    with pytest.raises(InputError, match="MD5 mismatch for downloaded file .*: expected [0-9a-f]{32}, actual [0-9a-f]{32}"):
        gl.download_sumstats(GCST, overwrite=True)
    assert Path(harmonised).read_bytes() == previous
    assert gl.check_downloaded_ref(kind="sumstats") == entries
    assert gl.remove_local_record(f"{GCST}:harmonised", delete_file=True)
    assert not Path(harmonised).exists()
    assert not Path(entries[f"{GCST}:harmonised"]["meta_yaml"]["local_path"]).exists()
    assert gl.get_path(GCST) == raw


def test_gwas_reuses_legacy_and_preferred_raw_fallback(local_registry, gwas_server, monkeypatch):
    files, raw_url, _ = gwas_server
    path = local_registry / f"{GCST}.tsv.gz"
    path.write_bytes(files[raw_url])
    update_record("downloaded", GCST, value={"local_path": str(path), "harmonised_downloaded": False,
                                            "harmonised_requested": True})
    assert gl.get_path(GCST) == str(path)
    monkeypatch.setattr(gwascatalog, "_find_sumstats_download_url", lambda *a: pytest.fail("not a cache hit"))
    assert gl.download_sumstats(GCST) == str(path)
    assert list(gl.check_downloaded_ref(kind="sumstats")) == [f"{GCST}:raw"]


def test_custom_output_path_conflict_and_registry_failure(local_registry, pgs_server, monkeypatch):
    score, files, _ = pgs_server
    path = Path(gl.download_pgs(PGS, build="GRCh37", filename="custom.txt.gz"))
    previous = path.read_bytes()
    with pytest.raises(InputError, match="already registered"):
        gl.download_pgs(PGS, build="GRCh38", filename=path.name, overwrite=True)
    assert path.read_bytes() == previous
    output_dir = local_registry / "elsewhere"

    def unavailable(*args):
        raise OSError("registry unavailable")

    monkeypatch.setattr(settings, "_write_registry", unavailable)
    with pytest.raises(OSError, match="registry unavailable"):
        gl.download_pgs(PGS, output_dir=output_dir)
    assert not list(output_dir.rglob("*.gz"))
    score["name"] = "Updated score description"
    url = score["ftp_harmonized_scoring_files"]["GRCh37"]["positions"]
    files[url] = gzip.compress(gzip.decompress(previous).replace(b"0.5", b"1.0"))
    with pytest.raises(OSError, match="registry unavailable"):
        gl.download_pgs(PGS, build="GRCh37", filename=path.name, overwrite=True)
    assert path.read_bytes() == previous


@pytest.mark.parametrize("cause, should_fallback", [
    (exceptions.ConnectTimeout(), True), (exceptions.ConnectionError(), True),
    (exceptions.SSLError(), False), (None, False),
])
def test_ebi_protocol_retry(cause, should_fallback):
    calls = []

    def request(url, **kwargs):
        calls.append((url, kwargs))
        if url.startswith("https:"):
            raise NetworkError("connection failed") from cause
        return "response"

    url = PGS_ROOT + f"{PGS}.txt.gz"
    if should_fallback:
        assert ebi_file_request(request, url, log=Log(verbose=False)) == ("response", url.replace("https:", "http:"))
        assert calls[-1][1] == {"allow_redirects": False}
    else:
        with pytest.raises(NetworkError):
            ebi_file_request(request, url, log=Log(verbose=False))
        assert len(calls) == 1


def test_scan_conflicts_and_filter_cli(local_registry, capsys):
    imported = local_registry / "imported"
    for dirname in ("a", "b", ".download-stage"):
        directory = imported / dirname
        directory.mkdir(parents=True)
        (directory / f"{PGS}_hmPOS_GRCh38.txt.gz").write_bytes(scoring_file("GRCh38"))
    (imported / ".download-stage" / f"{PGS}.txt.gz").write_bytes(scoring_file())
    (imported / f"{PGS}_hmPOS_GRCh37.txt.gz").write_bytes(scoring_file("GRCh38"))
    gwas = imported / f"{GCST}.h.tsv.gz"
    payload = gzip.compress(b"chromosome\tbase_pair_location\n1\t100\n")
    gwas.write_bytes(payload)
    gwas.with_name(gwas.name + "-meta.yaml").write_text(
        f"genome_assembly: GRCh38\ndata_file_name: {gwas.name}\ndata_file_md5sum: {hashlib.md5(payload).hexdigest()}\n"
    )
    assert gl.scan_downloaded_files(directory=str(imported), recursive=True)
    capsys.readouterr()
    assert main(["list", "refs", "--kind", "pgs", "--source", "pgs_catalog"]) == 0
    rows = json.loads(capsys.readouterr().out)["value"]
    assert list(rows) == [f"{PGS}:GRCh38"]
    assert Path(rows[f"{PGS}:GRCh38"]["local_path"]).parent.name == "a"
    assert gl.get_path(GCST) == str(gwas)
    assert gl.check_downloaded_ref(kind="sumstats")[f"{GCST}:harmonised"]["md5_verified"]


def test_mixed_batch_cli_retains_per_accession_results(local_registry, pgs_server, gwas_server, capsys):
    assert main(["reference", "download-datasets", "--accessions", GCST, "invalid", PGS,
                 "--build", "GRCh38", "--no-harmonised", "--quiet"]) == 5
    result = json.loads(capsys.readouterr().out)
    assert result["status"] == "error"
    first, bad, last = result["value"]
    assert first["key"] == f"{GCST}:raw"
    assert bad["status"] == "error"
    assert last["key"] == f"{PGS}:GRCh38"
    assert all(Path(result["path"]).is_file() for result in (first, last))
    assert main(["reference", "download-pgs", "--accession", PGS, "--build", "GRCh38", "--quiet"]) == 0
    assert json.loads(capsys.readouterr().out)["value"] == last["path"]


def test_concurrent_registry_writes_keep_all_entries(local_registry):
    def register(index):
        file = local_registry / f"data-{index}.txt"
        file.touch()
        return gl.add_local_data(f"data-{index}", str(file))

    with ThreadPoolExecutor(max_workers=8) as pool:
        assert all(pool.map(register, range(24)))
    assert len(gl.check_downloaded_ref(kind="ref")) == 24


def test_parallel_downloads_of_the_same_version_reuse_the_published_file(local_registry, pgs_server, monkeypatch):
    ready = Barrier(2)
    stream = pgscatalog.stream_download

    def simultaneous_download(*args, **kwargs):
        stream(*args, **kwargs)
        ready.wait(timeout=10)

    monkeypatch.setattr(pgscatalog, "stream_download", simultaneous_download)
    with ThreadPoolExecutor(max_workers=2) as pool:
        paths = list(pool.map(lambda accession: gl.download_pgs(accession, build="GRCh38"), [PGS, PGS]))
    assert paths[0] == paths[1]
    assert gzip.decompress(Path(paths[0]).read_bytes()) == gzip.decompress(scoring_file("GRCh38"))
    assert list(gl.check_downloaded_ref(kind="pgs")) == [f"{PGS}:GRCh38"]
