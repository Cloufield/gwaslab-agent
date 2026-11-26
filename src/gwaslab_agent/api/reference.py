"""L4 api: reference data registry and formatbook ops."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Dict, List, Optional, Union

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from gwaslab_agent.common.log import Log


def _log_kw(log: Optional["Log"]) -> Dict[str, Any]:
    """Pass ``log`` only when given, so the implementation keeps its own default."""
    return {} if log is None else {"log": log}


@op(group="reference", input="none", output="value", requires=["network"], topic="reference")
def download_ref(
    name: str,
    directory: Optional[str] = None,
    local_filename: Optional[str] = None,
    overwrite: bool = False,
    log: Optional["Log"] = None,
) -> Optional[str]:
    """Download a reference file by its registry name and record it locally.

Parameters
----------
name : str
    Registry name of the reference file (``gwaslab-agent reference check-available-ref``).
directory : str, optional
    Download directory; the configured default directory when None.
local_filename : str, optional
    File name to save as; the name from the registry when None.
overwrite : bool
    Download again when the file already exists.

Returns
-------
str or None
    Local path of the downloaded file.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.reference.download import download_ref as _download_ref

    _log = log if log is not None else Log()
    return _download_ref(name, directory=directory, local_filename=local_filename, overwrite=overwrite, log=_log)


@op(group="reference", input="none", output="value", topic="reference")
def check_available_ref(log: Optional["Log"] = None, show_all: bool = False, verbose: bool = True) -> Dict[str, Any]:
    """List the reference files that can be downloaded.

Parameters
----------
show_all : bool
    Also show entries hidden by default.
verbose : bool
    Write the list to the log.

Returns
-------
dict
    Registry name -> reference record.
"""
    from gwaslab_agent.reference.download import check_available_ref as _check_available_ref

    from gwaslab_agent.common.log import Log

    return _check_available_ref(log=log if log is not None else Log(verbose=verbose), show_all=show_all)


@op(group="reference", input="none", output="value", topic="reference")
def check_downloaded_ref(
    log: Optional["Log"] = None, verbose: bool = True, *, kind: Optional[str] = None,
    source: Optional[str] = None,
) -> Dict[str, Any]:
    """List the reference files already downloaded or added locally.

Parameters
----------
verbose : bool
    Write the list to the log.
kind : str, optional
    Filter by ``ref``, ``sumstats``, or ``pgs``.
source : str, optional
    Filter by registry source, such as ``gwas_catalog`` or ``pgs_catalog``.

Returns
-------
dict
    Registry name -> local record (path, md5sum, ...).
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.reference.download import check_downloaded_ref as _check_downloaded_ref

    return _check_downloaded_ref(kind=kind, source=source, log=log if log is not None else Log(verbose=verbose))


@op(group="reference", input="none", output="value", requires=["network"], topic="reference")
def update_available_ref(log: Optional["Log"] = None) -> None:
    """Download the latest list of available reference files.

Parameters
----------
log : Log, optional
    Python-only log object.
"""
    from gwaslab_agent.reference.download import update_available_ref as _update_available_ref

    return _update_available_ref(**_log_kw(log))


@op(group="reference", input="none", output="value", requires=["network"], topic="reference")
def update_formatbook(log: Optional["Log"] = None) -> None:
    """Download the latest formatbook of sumstats formats.

Parameters
----------
log : Log, optional
    Python-only log object.
"""
    from gwaslab_agent.reference.download import update_formatbook as _update_formatbook

    return _update_formatbook(**_log_kw(log))


@op(group="reference", input="none", output="value", topic="reference")
def list_formats(log: Optional["Log"] = None) -> List[str]:
    """List the sumstats format names in the formatbook.

Parameters
----------
log : Log, optional
    Python-only log object.

Returns
-------
list of str
    Format names usable as ``fmt``.
"""
    from gwaslab_agent.reference.download import list_formats as _list_formats

    return _list_formats(**_log_kw(log))


@op(group="reference", input="none", output="value", topic="reference")
def check_format(path: str, log: Optional["Log"] = None) -> Dict[str, str]:
    """Show the header mapping between a formatbook format and GWASLab columns.

Parameters
----------
path : str
    Format name in the formatbook (historical parameter name; it is not a file path).

Returns
-------
dict
    Format header -> GWASLab header.
"""
    from gwaslab_agent.reference.download import check_format as _check_format

    return _check_format(path, **_log_kw(log))


@op(group="reference", input="none", output="value", topic="reference")
def get_path(
    name: str,
    log: Optional["Log"] = None,
    verbose: bool = True,
    raise_on_missing: bool = False,
) -> Union[str, bool]:
    """Return the local path of a downloaded or registered reference file.

Parameters
----------
name : str
    Registry name of the reference file.
verbose : bool
    Write progress to the log.
raise_on_missing : bool
    Raise instead of returning False when the file is not available.

Returns
-------
str or bool
    Local path, or False when missing and ``raise_on_missing`` is False.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.reference.download import get_path as _get_path

    _log = log if log is not None else Log(verbose=verbose)
    return _get_path(name, log=_log, raise_on_missing=raise_on_missing)


@op(group="reference", input="none", output="value", topic="reference")
def add_local_data(
    keyword: str,
    local_path: str,
    format: Optional[str] = None,
    description: Optional[str] = None,
    md5sum: Optional[str] = None,
    suggested_use: Optional[str] = None,
    tbi: Optional[str] = None,
    csi: Optional[str] = None,
    log: Optional["Log"] = None,
) -> bool:
    """Register a local file in the reference registry without downloading.

Parameters
----------
keyword : str
    Registry name to use for the file.
local_path : str
    Path of the local file.
format : str, optional
    File format (for example ``vcf``, ``fasta``).
description : str, optional
    Free-text description.
md5sum : str, optional
    Expected MD5 checksum.
suggested_use : str, optional
    Intended use (for example ``harmonization``).
tbi : str, optional
    Path of the tabix ``.tbi`` index.
csi : str, optional
    Path of the ``.csi`` index.

Returns
-------
bool
    True when the record was written.
"""
    from gwaslab_agent.reference.download import add_local_data as _add_local_data

    return _add_local_data(
        keyword, local_path, format=format, description=description, md5sum=md5sum,
        suggested_use=suggested_use, tbi=tbi, csi=csi, **_log_kw(log),
    )


@op(group="reference", input="none", output="value", topic="reference")
def remove_local_record(keyword: str, delete_file: bool = False, log: Optional["Log"] = None) -> bool:
    """Remove a reference registry record, optionally deleting the file.

Parameters
----------
keyword : str
    Registry name of the record.
delete_file : bool
    Also delete the data and sidecar files when no other record uses them.

Returns
-------
bool
    True when a record was removed.
"""
    from gwaslab_agent.reference.download import remove_local_record as _remove_local_record

    return _remove_local_record(keyword, delete_file=delete_file, **_log_kw(log))


@op(group="reference", input="none", output="value", topic="reference")
def scan_downloaded_files(
    log: Optional["Log"] = None,
    verbose: bool = True,
    directory: Optional[str] = None,
    recursive: bool = False,
) -> Any:
    """Register identifiable local reference, GWAS Catalog and PGS Catalog files.

Parameters
----------
verbose : bool
    Write progress to the log.
directory : str, optional
    Directory to scan; the configured data directory when None.
recursive : bool
    Also scan subdirectories.

Returns
-------
bool
    Whether the directory could be scanned.
"""
    from gwaslab_agent.reference.download import scan_downloaded_files as _scan_downloaded_files

    from gwaslab_agent.common.log import Log

    return _scan_downloaded_files(log=log if log is not None else Log(verbose=verbose), directory=directory,
                                  recursive=recursive)


@op(group="reference", input="none", output="value", requires=["network"], topic="reference")
def download_sumstats(
    accession: str,
    output_dir: Optional[str] = None,
    directory: Optional[str] = None,
    filename: Optional[str] = None,
    harmonised: bool = True,
    timeout: int = 60,
    chunk_size: int = 1048576,
    overwrite: bool = False,
    verbose: bool = True,
    log: Optional["Log"] = None,
) -> str:
    """Download GWAS Catalog summary statistics for a GCST accession.

Parameters
----------
accession : str
    GWAS Catalog study accession (``GCST...``).
output_dir : str, optional
    Output directory; files are stored under ``<output_dir>/<accession>/``.
directory : str, optional
    Alias of ``output_dir``.
filename : str, optional
    File name to save as; the catalog file name when None.
harmonised : bool
    Prefer the harmonised file when available. False selects the submitted file only.
timeout : int
    Network timeout in seconds.
chunk_size : int
    Download chunk size in bytes.
overwrite : bool
    Download again when the file already exists.
verbose : bool
    Write progress to the log.

Returns
-------
str
    Local path of the downloaded file.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.reference.gwascatalog.sumstats_download import download_sumstats as _download_sumstats

    return _download_sumstats(
        accession, output_dir=output_dir, directory=directory, filename=filename, harmonised=harmonised,
        timeout=timeout, chunk_size=chunk_size, overwrite=overwrite,
        log=log if log is not None else Log(verbose=verbose),
    )


@op(group="reference", input="none", output="value", requires=["network"], topic="reference")
def download_pgs(
    accession: str,
    *,
    build: Optional[str] = None,
    output_dir: Optional[str] = None,
    filename: Optional[str] = None,
    timeout: int = 60,
    chunk_size: int = 1048576,
    overwrite: bool = False,
    verbose: bool = True,
    log: Optional["Log"] = None,
) -> str:
    """Download and register a PGS Catalog scoring file by accession.

Parameters
----------
accession : str
    PGS Catalog score accession (``PGS...``).
build : str, optional
    Request harmonized positions in GRCh37 or GRCh38. Omit for the original file.
output_dir : str, optional
    Base directory for ``<output_dir>/<accession>/``. Defaults to the configured data directory.
filename : str, optional
    Local gzip filename. Defaults to the Catalog filename.
timeout : int
    Network timeout in seconds.
chunk_size : int
    Download chunk size in bytes.
overwrite : bool
    Download again when a local file already exists.
verbose : bool
    Write progress to the log.

Returns
-------
str
    Absolute path to the registered scoring file.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.reference.pgscatalog import download_pgs as _download_pgs

    return _download_pgs(
        accession, build=build, output_dir=output_dir, filename=filename, timeout=timeout,
        chunk_size=chunk_size, overwrite=overwrite, log=log if log is not None else Log(verbose=verbose),
    )[0]


@op(group="reference", input="none", output="value", requires=["network"], topic="reference")
def download_datasets(
    accessions: list[str],
    *,
    build: Optional[str] = None,
    harmonised: bool = True,
    output_dir: Optional[str] = None,
    timeout: int = 60,
    chunk_size: int = 1048576,
    overwrite: bool = False,
    verbose: bool = True,
    log: Optional["Log"] = None,
) -> list[dict]:
    """Download and register GWAS and PGS Catalog datasets in accession order.

Parameters
----------
accessions : list[str]
    GCST study IDs and PGS score IDs. The two kinds can be mixed.
build : str, optional
    PGS files only. Request GRCh37 or GRCh38 harmonized positions; omit for originals.
harmonised : bool
    GWAS files only. Prefer harmonised data; False selects submitted files only.
output_dir : str, optional
    Base directory for accession subdirectories. Defaults to the configured data directory.
timeout : int
    Network timeout in seconds.
chunk_size : int
    Download chunk size in bytes.
overwrite : bool
    Download again when a local file already exists.
verbose : bool
    Write progress to the log.

Returns
-------
list of dict
    One record per input accession with status and either path and key or error details.
"""
    from gwaslab_agent.common.errors import GwaslabError, InputError
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.reference.catalog_data import GCST_ID, PGS_ID, check_download_options
    from gwaslab_agent.reference.gwascatalog.sumstats_download import download_sumstats_record
    from gwaslab_agent.reference.pgscatalog import download_pgs as _download_pgs

    if not isinstance(accessions, (list, tuple)) or not accessions:
        raise InputError("accessions must be a nonempty list of Catalog IDs")
    check_download_options(None, timeout, chunk_size)
    log = log if log is not None else Log(verbose=verbose)
    options = dict(output_dir=output_dir, timeout=timeout, chunk_size=chunk_size, overwrite=overwrite, log=log)
    results = []
    for value in accessions:
        accession = value.strip().upper() if isinstance(value, str) else value
        try:
            if isinstance(accession, str) and GCST_ID.fullmatch(accession):
                path, key = download_sumstats_record(accession, harmonised=harmonised, **options)
            elif isinstance(accession, str) and PGS_ID.fullmatch(accession):
                path, key = _download_pgs(accession, build=build, **options)
            else:
                raise InputError(f"Invalid Catalog accession: {value!r}")
        except (GwaslabError, OSError, ValueError, RuntimeError) as exc:
            results.append({"accession": accession, "status": "error",
                            "error": {"type": type(exc).__name__, "message": str(exc)}})
        else:
            results.append({"accession": accession, "status": "ok", "path": path, "key": key})
    return results
