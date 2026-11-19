"""L0 common: the one door to HTTP (ARCHITECTURE.md §3 Ownership, rule 3), plus file integrity checks.

Every request goes through :func:`http_get` (or :func:`get_json`, :func:`stream_download`);
no other module imports ``requests`` or ``urllib.request``. Any failure to reach a server, a
timeout, or (with ``check``) an HTTP error status raises :class:`NetworkError`, a
:class:`~gwaslab.common.errors.DependencyError` (CLI exit code 4).
"""

from __future__ import annotations

import hashlib
import os
from typing import TYPE_CHECKING, Any, Mapping, Optional

from gwaslab.common.errors import DependencyError
from gwaslab.common.log import Log

if TYPE_CHECKING:
    import requests

#: Seconds before a request without its own timeout gives up.
DEFAULT_TIMEOUT = 60


class NetworkError(DependencyError):
    """A server could not be reached, timed out, or answered with an error status."""


def http_session(headers: Optional[Mapping[str, str]] = None) -> "requests.Session":
    """A session that reuses connections, for clients that send many requests to one server."""
    import requests

    session = requests.Session()
    if headers:
        session.headers.update(headers)
    return session


def http_get(
    url: str,
    *,
    params: Optional[Mapping[str, Any]] = None,
    headers: Optional[Mapping[str, str]] = None,
    timeout: float = DEFAULT_TIMEOUT,
    stream: bool = False,
    session: Optional["requests.Session"] = None,
    check: bool = True,
) -> "requests.Response":
    """GET ``url`` and return the response.

    Parameters
    ----------
    url : str
        Address to request; redirects are followed.
    params, headers : mapping, optional
        Query parameters and request headers.
    timeout : float
        Seconds to wait for the server.
    stream : bool
        Do not read the body yet (for large downloads).
    session : requests.Session, optional
        From :func:`http_session`; the module-level ``requests.get`` otherwise.
    check : bool
        Raise :class:`NetworkError` for an HTTP error status (4xx, 5xx); when false the
        caller reads ``status_code`` itself.

    Raises
    ------
    NetworkError
        The request failed, or ``check`` is set and the status is an error.
    """
    import requests

    get = session.get if session is not None else requests.get
    try:
        response = get(url, params=params, headers=headers, timeout=timeout, stream=stream, allow_redirects=True)
    except requests.exceptions.RequestException as exc:
        raise NetworkError(f"request failed: {url} ({exc})",
                           hint_command="check the network connection and try again") from exc
    if check and response.status_code >= 400:
        response.close()
        raise NetworkError(f"HTTP {response.status_code} from {response.url}")
    return response


def get_json(url: str, **kwargs: Any) -> Any:
    """GET ``url`` and decode its JSON body (keyword arguments as :func:`http_get`).

    Raises
    ------
    NetworkError
        The request failed, or the body is not JSON.
    """
    response = http_get(url, **kwargs)
    try:
        return response.json()
    except ValueError as exc:
        raise NetworkError(f"response from {response.url} is not JSON") from exc


def ensure_directory(dir_path: str) -> str:
    """Create directory if missing and return the path.
"""
    os.makedirs(dir_path, exist_ok=True)
    return dir_path


def stream_download(
    url: str,
    output_path: str,
    timeout: float = DEFAULT_TIMEOUT,
    chunk_size: int = 1024 * 1024,
    overwrite: bool = True,
    session: Optional["requests.Session"] = None,
) -> str:
    """Download ``url`` to ``output_path`` through a ``.part`` file renamed when complete.

    Returns the output path. An existing file is kept when ``overwrite`` is false.

    Raises
    ------
    NetworkError
        The download failed; no partial file is left at ``output_path``.
    """
    import requests

    if not overwrite and os.path.exists(output_path):
        return output_path
    tmp_path = output_path + ".part"
    try:
        with http_get(url, timeout=timeout, stream=True, session=session) as response:
            with open(tmp_path, "wb") as handle:
                for chunk in response.iter_content(chunk_size=chunk_size):
                    if chunk:
                        handle.write(chunk)
    except BaseException as exc:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        if isinstance(exc, requests.exceptions.RequestException):  # connection broke while reading
            raise NetworkError(f"download interrupted: {url} ({exc})") from exc
        raise
    os.replace(tmp_path, output_path)
    return output_path


def verify_md5(local_path: str, expected_md5: str, log: Optional[Log] = None) -> bool:
    """Return True when file MD5 matches expected_md5.
"""
    md5_hash = hashlib.md5()
    with open(local_path, "rb") as handle:
        for byte_block in iter(lambda: handle.read(4096 * 1000), b""):
            md5_hash.update(byte_block)
    digest = md5_hash.hexdigest()
    if log is not None:
        log.write(f" -File path: {local_path}")
        log.write(f" -MD5 check: {digest}")
    if digest == expected_md5:
        if log is not None:
            log.write(" -MD5 verified.")
        return True
    if log is not None:
        log.warning("-MD5 VERIFICATION FAILED!")
    return False


def unpack(local_path: str, extract_dir: Optional[str] = None, log: Optional[Log] = None) -> Optional[str]:
    """Unpack a downloaded file next to it; return the path to use instead, or None.

    ``*.fa.gz`` / ``*.fasta.gz`` are decompressed (the FASTA path). ``*.tar.gz``, ``*.tgz`` and
    ``*.tar.bz2`` are extracted (members outside the directory are refused) and the path is
    ``<directory>/<extract_dir>/``, the prefix of chromosome-split files such as LD scores
    (``extract_dir`` defaults to the archive name without its extensions).
    """
    import gzip
    import shutil
    import tarfile

    log = log or Log(verbose=False)
    if local_path.endswith(("fa.gz", "fasta.gz")):
        log.write(" -gunzip :", local_path)
        try:
            with gzip.open(local_path, "rb") as f_in, open(local_path[:-3], "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
            return local_path[:-3]
        except (OSError, EOFError):
            return None
    for ext in (".tar.gz", ".tgz", ".tar.bz2"):
        if local_path.endswith(ext):
            directory = os.path.dirname(local_path)
            log.write(" -Extracting :", local_path)
            with tarfile.open(local_path) as tar:
                tar.extractall(directory, filter="data")  # "data" refuses absolute paths and ../
            return os.path.join(directory, extract_dir or os.path.basename(local_path)[:-len(ext)], "")
    return None
