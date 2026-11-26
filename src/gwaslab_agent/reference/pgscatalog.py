"""Download original and harmonized scoring files from the PGS Catalog."""

from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

from gwaslab_agent.common.download import ebi_file_request, get_json, stream_download
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.reference.catalog_data import (
    PGS_ID, cached_catalog_path, catalog_directory, check_download_options, inspect_pgs_file,
    pgs_key, publish_catalog_file,
)
from gwaslab_agent.schema.build import resolve_build


def download_pgs(
    accession: str,
    *,
    build: str | None = None,
    output_dir: str | None = None,
    filename: str | None = None,
    timeout: int = 60,
    chunk_size: int = 1024 * 1024,
    overwrite: bool = False,
    log: Log | None = None,
) -> tuple[str, str]:
    log = log if log is not None else Log()
    if not isinstance(accession, str) or not PGS_ID.fullmatch(accession.strip()):
        raise InputError(f"Invalid PGS accession {accession!r}; expected an ID such as PGS000001")
    accession = accession.strip().upper()
    check_download_options(filename, timeout, chunk_size)
    if filename is not None and not filename.lower().endswith(".gz"):
        raise InputError("PGS scoring filenames must end in .gz")
    if build is not None:
        assembly = resolve_build(build, "homo sapiens")
        if assembly is None or assembly.code not in ("19", "38"):
            raise InputError(f"PGS scoring build must be GRCh37 or GRCh38, got {build!r}")
        build = "GRCh37" if assembly.code == "19" else "GRCh38"

    key = pgs_key(accession, build)
    directory = catalog_directory(accession, output_dir, log)
    if not overwrite:
        cached = cached_catalog_path(key, directory if output_dir is not None else None, filename, log)
        if cached is not None:
            return cached, key

    score = get_json(f"https://www.pgscatalog.org/rest/score/{accession}", timeout=timeout, allow_redirects=False)
    if not isinstance(score, dict) or score.get("id") != accession:
        raise InputError(f"Unexpected PGS Catalog response for {accession}")
    if build is None:
        url = score.get("ftp_scoring_file")
    else:
        builds = score.get("ftp_harmonized_scoring_files") or {}
        urls = builds.get(build) if isinstance(builds, dict) else None
        url = urls.get("positions") if isinstance(urls, dict) else None
    if not isinstance(url, str):
        raise InputError(f"PGS Catalog has no {'original' if build is None else build} scoring file for {accession}")

    parsed = urlsplit(url)
    expected_name = accession + (f"_hmPOS_{build}" if build else "") + ".txt.gz"
    if (parsed.netloc.lower() != "ftp.ebi.ac.uk" or parsed.scheme not in ("https", "http", "ftp")
            or not parsed.path.startswith(f"/pub/databases/spot/pgs/scores/{accession}/ScoringFiles/")
            or Path(parsed.path).name != expected_name):
        raise InputError(f"PGS Catalog returned an unexpected scoring file link for {key}")

    directory.mkdir(parents=True, exist_ok=True)
    target = directory / (filename or expected_name)
    with TemporaryDirectory(prefix=".download-", dir=directory) as temp_dir:
        staged = {}
        used_url = None
        scoring_file = target
        if overwrite or not target.is_file():
            scoring_file = Path(temp_dir) / expected_name
            _, used_url = ebi_file_request(
                stream_download, url, log=log, output_path=str(scoring_file), timeout=timeout, chunk_size=chunk_size,
                progress_log=log, label=target.name,
            )
            staged[target] = scoring_file
        inspect_pgs_file(scoring_file, accession, build)
        record = {
            "local_path": str(target), "source": "pgs_catalog", "kind": "pgs", "pgs_id": accession,
            "variant": "harmonised" if build else "original", "build": build, "format": "pgscatalog",
            "description": score.get("name") or f"PGS Catalog scoring file for {accession}",
            "url": used_url or parsed._replace(scheme="https").geturl(),
        }
        if used_url is not None:
            record["transport"] = urlsplit(used_url).scheme
        return publish_catalog_file(key, record, staged, overwrite=overwrite), key
