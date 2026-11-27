"""Discover, validate and store GWAS Catalog summary statistics by study accession."""

import os
import re
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, List, Optional

from urllib.parse import urljoin, urlparse

from gwaslab_agent.common.log import Log
from gwaslab_agent.common.download import NetworkError, ebi_file_request, http_get, stream_download
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.reference.catalog_data import (
    GCST_ID, cached_catalog_path, catalog_directory, check_download_options, gwas_variant, publish_catalog_file,
    read_gwas_metadata, sumstats_format,
)


def _collect_urls(payload: Any) -> List[str]:
    """Recursively collect URL-like strings from nested JSON objects.
"""
    urls: List[str] = []
    if isinstance(payload, dict):
        for value in payload.values():
            urls.extend(_collect_urls(value))
    elif isinstance(payload, list):
        for value in payload:
            urls.extend(_collect_urls(value))
    elif isinstance(payload, str):
        if payload.startswith("http://") or payload.startswith("https://") or payload.startswith("ftp://"):
            urls.append(payload)
    return urls


def _normalize_download_url(url: str) -> str:
    """Convert FTP URLs to HTTPS URLs so they download over HTTP.
"""
    if url.startswith("ftp://ftp.ebi.ac.uk/"):
        return "https://ftp.ebi.ac.uk/" + url.split("ftp://ftp.ebi.ac.uk/", 1)[1]
    if url.startswith("http://ftp.ebi.ac.uk/"):
        return "https://ftp.ebi.ac.uk/" + url.split("http://ftp.ebi.ac.uk/", 1)[1]
    return url


def _build_ftp_gcst_dir(gcst_id: str) -> str:
    """Build GWAS Catalog FTP directory URL for a GCST accession.

    Blocks of 1000 accessions are padded to the accession's own width: GCST005528 is in
    GCST005001-GCST006000 and GCST90013445 in GCST90013001-GCST90014000.
"""
    gcst_numeric = gcst_id.replace("GCST", "")
    gcst_number = int(gcst_numeric)
    width = len(gcst_numeric)
    block_start = ((gcst_number - 1) // 1000) * 1000 + 1
    block_end = block_start + 999
    block_label = "GCST{start:0{w}d}-GCST{end:0{w}d}".format(
        start=block_start,
        end=block_end,
        w=width,
    )
    return (
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
        "{block}/{gcst}/".format(block=block_label, gcst=gcst_id)
    )


def _list_directory_entries(url: str, timeout: int, log: Log) -> List[str]:
    """List the named entries in an EMBL-EBI file directory."""
    response, _ = ebi_file_request(http_get, url, timeout=timeout, log=log)
    hrefs = re.findall(r'href="([^"]+)"', response.text)
    return [entry for entry in hrefs if entry.rstrip("/") not in ("", ".", "..")
            and not any(char in entry.rstrip("/") for char in "/\\:")]


def _is_likely_sumstats_file(name: str) -> bool:
    """Check whether filename looks like a downloadable sumstats file.
"""
    lowered = name.lower()
    if lowered.endswith("/") or lowered.startswith(("readme", "license")):
        return False
    if lowered.endswith(("-meta.yaml", ".md5", "md5sum.txt", ".sha256", ".tbi", ".log", ".f.tsv", ".f.tsv.gz")):
        return False
    return lowered.endswith((".tsv.gz", ".txt.gz", ".csv.gz", ".vcf.gz", ".tsv", ".txt", ".csv", ".vcf"))


def _pick_best_sumstats_entry(entries: List[str], gcst_id: str, prefer_harmonised: bool,
                              log: Optional[Log] = None) -> Optional[str]:
    """Pick the best sumstats filename from directory entries.

    Without a file named after the accession, the first candidate is taken; ``log`` is warned
    when there were several to choose from.
"""
    candidates = [entry for entry in entries if _is_likely_sumstats_file(entry)
                  and (prefer_harmonised or ".h." not in entry.lower())]
    if not candidates:
        return None

    gcst_lower = gcst_id.lower()
    lowered = [entry.lower() for entry in candidates]

    if prefer_harmonised:
        preferred_patterns = [
            "{}.h.tsv.gz".format(gcst_lower),
            "{}.h.txt.gz".format(gcst_lower),
            "{}.h.vcf.gz".format(gcst_lower),
            "{}.h.tsv".format(gcst_lower),
            "{}.h.txt".format(gcst_lower),
            "{}.h.vcf".format(gcst_lower),
        ]
        for pattern in preferred_patterns:
            for idx, name in enumerate(lowered):
                if name == pattern:
                    return candidates[idx]
        for idx, name in enumerate(lowered):
            if ".h." in name:
                return candidates[idx]
    else:
        preferred_patterns = [
            "{}.tsv.gz".format(gcst_lower),
            "{}.txt.gz".format(gcst_lower),
            "{}.csv.gz".format(gcst_lower),
            "{}.vcf.gz".format(gcst_lower),
            "{}.tsv".format(gcst_lower),
            "{}.txt".format(gcst_lower),
            "{}.csv".format(gcst_lower),
            "{}.vcf".format(gcst_lower),
        ]
        for pattern in preferred_patterns:
            for idx, name in enumerate(lowered):
                if name == pattern:
                    return candidates[idx]

    if len(candidates) > 1 and log is not None:
        log.warning(f"{gcst_id} has {len(candidates)} candidate files ({', '.join(candidates)}); "
                    f"downloading {candidates[0]}")
    return candidates[0]


def _compute_md5(path: str, chunk_size: int = 1024 * 1024) -> str:
    """Compute MD5 checksum for a local file.
"""
    md5 = hashlib.md5()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            md5.update(chunk)
    return md5.hexdigest()


def _parse_md5sum_for_file(md5_text: str, target_name: str) -> Optional[str]:
    for line in md5_text.splitlines():
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        checksum, name = parts
        filename = name.strip().lstrip("*").replace("\\", "/").rsplit("/", 1)[-1]
        if filename == target_name and re.fullmatch(r"[a-fA-F0-9]{32}", checksum):
            return checksum.lower()
    return None


def _fetch_sidecars(url: str, directory: Path, timeout: int, chunk_size: int, log: Log) -> tuple[dict, dict]:
    """Stage any available sidecars and return sidecar metadata, plus staged paths."""
    name = Path(urlparse(url).path).name
    remote = url.rsplit("/", 1)[0] + "/"
    locations = [remote]
    if urlparse(remote).path.rstrip("/").lower().endswith("/harmonised"):
        locations.append(remote.rstrip("/").rsplit("/", 1)[0] + "/")
    staged = {}
    metadata = {}
    for index, location in enumerate(locations):
        try:
            entries = _list_directory_entries(location, timeout, log)
        except NetworkError as exc:
            log.write(f" -Could not look up sidecars: {exc}")
            continue
        candidates = [("meta_yaml", name + "-meta.yaml"), ("meta_yaml", name + ".yaml"),
                      ("md5_file", name + ".md5"), ("md5_file", "md5sum.txt")]
        for kind, filename in candidates:
            if filename not in entries or kind in staged:
                continue
            # A checksum list is usable only when it names the selected data file.
            temp_path = directory / f"catalog-{index}-{filename}"
            try:
                _, used_url = ebi_file_request(
                    stream_download, urljoin(location, filename), log=log,
                    output_path=str(temp_path), timeout=timeout, chunk_size=chunk_size,
                )
                if kind == "md5_file":
                    contents = temp_path.read_text(encoding="utf-8")
                    checksum = _parse_md5sum_for_file(contents, name)
                    if filename == name + ".md5" and re.fullmatch(r"[a-fA-F0-9]{32}", contents.strip()):
                        checksum = contents.strip().lower()
                    if checksum is None:
                        # Keep the catalog's list for reference, and try the next directory for a match.
                        staged.setdefault("unmatched_md5_file", (temp_path, used_url))
                        continue
                    metadata["md5sum"] = checksum
                else:
                    for field, value in read_gwas_metadata(temp_path, name).items():
                        metadata.setdefault(field, value)
                staged[kind] = (temp_path, used_url)
            except (NetworkError, UnicodeError) as exc:
                log.warning(f" -Could not download optional sidecar {filename}: {exc}")
        if "meta_yaml" in staged and "md5_file" in staged:
            break
    unmatched = staged.pop("unmatched_md5_file", None)
    if unmatched is not None:
        staged.setdefault("md5_file", unmatched)
    return metadata, staged


def _discover_ftp_sumstats_url(
    gcst_id: str,
    timeout: int,
    log: Log,
    harmonised: bool = True,
    *,
    study_dir_url: Optional[str] = None,
    seen: Optional[List[str]] = None,
) -> Optional[str]:
    """Discover sumstats URL from FTP index, with optional harmonised preference.

    The study directory's entries are appended to ``seen`` when it is given.
"""
    study_dir_url = study_dir_url or _build_ftp_gcst_dir(gcst_id)
    study_dir_url = study_dir_url.rstrip("/") + "/"
    try:
        log.write(" -Trying FTP directory: {}".format(study_dir_url))
        root_entries = _list_directory_entries(study_dir_url, timeout, log)
        if seen is not None:
            seen.extend(root_entries)
    except NetworkError as exc:
        log.write(f" -Could not list GWAS Catalog directory {study_dir_url}: {exc}")
        return None

    # 1) Optionally prioritize harmonised directory.
    if harmonised:
        harmonised_path = None
        for entry in root_entries:
            if entry.rstrip("/").lower() == "harmonised":
                harmonised_path = entry
                break

        if harmonised_path is not None:
            harmonised_url = urljoin(study_dir_url, harmonised_path)
            try:
                harm_entries = _list_directory_entries(harmonised_url, timeout, log)
                picked = _pick_best_sumstats_entry(harm_entries, gcst_id=gcst_id, prefer_harmonised=True)
                if picked is not None:
                    return _normalize_download_url(urljoin(harmonised_url, picked))
            except NetworkError:
                pass

    # 2) Raw files in the study directory (or fallback when harmonised missing).
    picked = _pick_best_sumstats_entry(root_entries, gcst_id=gcst_id, prefer_harmonised=harmonised, log=log)
    if picked is not None:
        return _normalize_download_url(urljoin(study_dir_url, picked))

    return None


def _resolve_sumstats_url(url: str, gcst_id: str, timeout: int, log: Log, harmonised: bool) -> Optional[str]:
    """Resolve a file link or list a Catalog study directory to select a data file."""
    url = _normalize_download_url(url)
    parsed = urlparse(url)
    path = parsed.path.rstrip("/")
    filename = os.path.basename(path)
    if parsed.scheme not in ("http", "https") or gcst_id.lower() not in path.lower():
        return None
    if not harmonised and (".h." in filename.lower() or "harmonised" in path.lower().split("/")):
        return None
    if not parsed.path.endswith("/") and _is_likely_sumstats_file(filename):
        return url
    if filename.lower() in (gcst_id.lower(), "harmonised"):
        directory_url = parsed._replace(path=path + "/", params="", query="", fragment="").geturl()
        return _discover_ftp_sumstats_url(
            gcst_id, timeout, log, harmonised=harmonised, study_dir_url=directory_url,
        )
    return None


def _discover_sumstats_url(gcst_id: str, timeout: int, log: Log, *, harmonised: bool) -> Optional[str]:
    """Try several metadata endpoints and extract a downloadable sumstats URL.
"""
    metadata_endpoints = [
        f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{gcst_id}",
        f"https://www.ebi.ac.uk/gwas/summary-statistics/api/studies/{gcst_id}",
        f"https://www.ebi.ac.uk/gwas/rest/api/studies/{gcst_id}",
    ]

    headers = {"Accept": "application/json"}

    for endpoint in metadata_endpoints:
        try:
            log.write(" -Trying metadata endpoint: {}".format(endpoint))
            response = http_get(endpoint, headers=headers, timeout=timeout, check=False, allow_redirects=False)
            if response.status_code != 200:
                continue

            data = response.json()
            for url in _collect_urls(data):
                selected = _resolve_sumstats_url(url, gcst_id, timeout, log, harmonised)
                if selected is not None:
                    return selected
        except NetworkError:
            continue
        except ValueError:
            continue

    return None


def _find_sumstats_download_url(gcst_id: str, timeout: int, log: Log, harmonised: bool) -> str:
    seen: List[str] = []
    selected = _discover_ftp_sumstats_url(gcst_id, timeout, log, harmonised, seen=seen)
    if selected is None:
        selected = _discover_sumstats_url(gcst_id, timeout, log, harmonised=harmonised)
    if selected is not None:
        return selected

    last_error = None
    for suffix in ("download", "downloads"):
        endpoint = f"https://www.ebi.ac.uk/gwas/summary-statistics/api/studies/{gcst_id}/{suffix}"
        try:
            log.write(f" -Trying direct download endpoint: {endpoint}")
            response = http_get(endpoint, stream=True, timeout=timeout, check=False, allow_redirects=False)
            try:
                if 400 <= response.status_code < 500:
                    continue  # the Catalog has no such file: not a network failure
                if response.status_code >= 500:
                    raise NetworkError(f"HTTP {response.status_code} from {endpoint}")
                url = urljoin(endpoint, response.headers["Location"]) if response.is_redirect else response.url
            finally:
                response.close()
        except NetworkError as exc:
            last_error = exc
            continue
        selected = _resolve_sumstats_url(url, gcst_id, timeout, log, harmonised)
        if selected is not None:
            return selected

    message = f"Unable to locate downloadable summary statistics for {gcst_id}"
    if last_error is not None:
        # the Catalog could not be reached or failed: a network problem (DependencyError)
        raise NetworkError(f"{message}: {last_error}") from last_error
    files = [entry for entry in seen if not entry.endswith("/")]
    if files:
        raise InputError(f"{message}: none of the files in its GWAS Catalog directory ({', '.join(files)}) "
                         "is a summary statistics file GWASLab can read")
    raise InputError(f"{message}: the GWAS Catalog lists no summary statistics file for this study")


def _verify_catalog_md5(data_path, metadata, inferred_name, chunk_size):
    """Raise InputError when the downloaded file does not match the Catalog MD5 checksum."""
    expected = metadata.get("md5sum")
    if expected is not None:
        observed = _compute_md5(str(data_path), chunk_size=chunk_size)
        if observed.lower() != expected.lower():
            raise InputError(f"MD5 mismatch for downloaded file {inferred_name}: expected {expected}, "
                             f"actual {observed}; the download is corrupt or incomplete")
        metadata["md5_verified"] = True


def download_sumstats_record(
    gcst_id: str,
    output_dir: Optional[str] = None,
    directory: Optional[str] = None,
    filename: Optional[str] = None,
    harmonised: bool = True,
    timeout: int = 60,
    chunk_size: int = 1024 * 1024,
    overwrite: bool = False,
    log: Optional[Log] = None,
) -> tuple[str, str]:
    """Download GWAS Catalog summary statistics for a given GCST accession.

Parameters
----------
gcst_id : str
    GWAS Catalog study accession (e.g. "GCST90002446").
output_dir : str, optional
    Directory to store downloaded file. If None, uses the GWASLab default
    data directory from ``options.paths["data_directory"]``. Files are then
    stored under ``<output_dir>/<GCST_ID>/``.
directory : str, optional
    Alias for ``output_dir``.
filename : str, optional
    Output filename. If None, uses the Catalog filename.
harmonised : bool, optional
    If True, prioritize harmonised files. If harmonised files are not
    available, fall back to raw files. If False, select raw files directly
    (default: True).
timeout : int, optional
    HTTP request timeout in seconds (default: 60).
chunk_size : int, optional
    Download chunk size in bytes (default: 1MB).
overwrite : bool, optional
    Whether to overwrite existing output file (default: False).
log : Log, optional
    Logger object. If None, a new logger is created.
Returns
-------
tuple of str
    Absolute path of downloaded file and its registry key.

Raises
------
    InputError
        If GCST ID format is invalid.
    InputError
        If the Catalog lists no downloadable file for the study, or the downloaded
        file does not match its MD5 checksum.
    NetworkError
        If the Catalog cannot be reached or a download request fails
        (a ``DependencyError``, exit code 4).
"""
    logger = log if log is not None else Log()
    if not isinstance(gcst_id, str) or not GCST_ID.fullmatch(gcst_id.strip()):
        raise InputError(f"Invalid GCST ID: {gcst_id!r}. Expected format like GCST90002446.")
    gcst_id = gcst_id.strip().upper()
    check_download_options(filename, timeout, chunk_size)
    output_dir = output_dir if output_dir is not None else directory
    study_directory = catalog_directory(gcst_id, output_dir, logger)
    cache_directory = study_directory if output_dir is not None else None

    requested_key = f"{gcst_id}:{'harmonised' if harmonised else 'raw'}"
    if not overwrite:
        cached = cached_catalog_path(requested_key, cache_directory, filename, logger)
        if cached is not None:
            return cached, requested_key
        if harmonised:
            raw_key = f"{gcst_id}:raw"
            cached = cached_catalog_path(raw_key, cache_directory, filename, logger, previously_preferred=True)
            if cached is not None:
                return cached, raw_key

    logger.write(f" -Searching GWAS Catalog summary statistics for {gcst_id}")
    selected_url = _find_sumstats_download_url(gcst_id, timeout, logger, harmonised)
    parsed_url = urlparse(selected_url)
    inferred_name = Path(parsed_url.path).name
    variant = gwas_variant(inferred_name, harmonised_directory="harmonised" in parsed_url.path.lower().split("/"))
    key = f"{gcst_id}:{variant}"
    if not overwrite and key != requested_key:
        cached = cached_catalog_path(key, cache_directory, filename, logger)
        if cached is not None:
            return cached, key

    study_directory.mkdir(parents=True, exist_ok=True)
    output_path = study_directory / (filename or inferred_name)
    with TemporaryDirectory(prefix=".download-", dir=study_directory) as temp_dir:
        temp = Path(temp_dir)
        staged = {}
        data_path = output_path
        used_url = None
        if overwrite or not output_path.is_file():
            data_path = temp / "sumstats-data"
            _, used_url = ebi_file_request(
                stream_download, selected_url, log=logger, output_path=str(data_path),
                timeout=timeout, chunk_size=chunk_size, progress_log=logger, label=output_path.name,
            )
            staged[output_path] = data_path
        if not data_path.stat().st_size:
            raise InputError(f"Empty GWAS summary statistics file for {gcst_id}")

        metadata, sidecars = _fetch_sidecars(selected_url, temp, timeout, chunk_size, logger)
        _verify_catalog_md5(data_path, metadata, inferred_name, chunk_size)
        record = {
            "local_path": str(output_path), "description": f"GWAS Catalog summary statistics for {gcst_id}",
            "suggested_use": "Use as external GWAS summary statistics for downstream analyses.",
            "source": "gwas_catalog", "kind": "sumstats", "url": used_url or selected_url,
            "format": sumstats_format(inferred_name), "gcst_id": gcst_id, "variant": variant,
            "harmonised_requested": harmonised, "harmonised_downloaded": variant == "harmonised", **metadata,
        }
        if used_url is not None:
            record["transport"] = urlparse(used_url).scheme
        for field, (source, url) in sidecars.items():
            suffix = "-meta.yaml" if field == "meta_yaml" else ".md5sum.txt"
            destination = output_path.with_name(output_path.name + suffix)
            staged[destination] = source
            record[field] = {"local_path": str(destination), "url": url}
        return publish_catalog_file(key, record, staged, overwrite=overwrite), key


def download_sumstats(
    gcst_id: str, output_dir: Optional[str] = None, directory: Optional[str] = None,
    filename: Optional[str] = None, harmonised: bool = True, timeout: int = 60,
    chunk_size: int = 1024 * 1024, overwrite: bool = False, log: Optional[Log] = None,
) -> str:
    """Download GWAS Catalog summary statistics and return their absolute local path."""
    return download_sumstats_record(
        gcst_id, output_dir, directory, filename, harmonised, timeout, chunk_size, overwrite, log,
    )[0]
