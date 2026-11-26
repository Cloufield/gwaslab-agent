from typing import Optional, Dict, Any, Union, List, Tuple
import os
from os import path
import json
from gwaslab_agent.common.download import stream_download, unpack, verify_md5
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.settings import options
from gwaslab_agent.common.settings import update_description
import re
from pathlib import Path
from contextlib import ExitStack
from tempfile import TemporaryDirectory

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.settings import registry_transaction
from gwaslab_agent.reference.catalog_data import (
    GCST_ID, KINDS, PGS_ID, catalog_lookup_keys, find_catalog_entry, identify_catalog_file, record_paths,
)

def infer_registry_kind(keyword: str, meta: Optional[Dict[str, Any]] = None) -> str:
    """Classify a registry entry as reference data, sumstats or a PGS scoring file.
"""
    if isinstance(meta, dict):
        kind = meta.get("kind")
        if kind in KINDS:
            return kind
        if meta.get("source") == "gwas_catalog":
            return "sumstats"
        if meta.get("source") == "pgs_catalog":
            return "pgs"
    accession = (keyword or "").split(":", 1)[0]
    if GCST_ID.fullmatch(accession):
        return "sumstats"
    if PGS_ID.fullmatch(accession):
        return "pgs"
    return "ref"


def backfill_registry_kinds(cfg: Dict[str, Any]) -> bool:
    """Ensure every downloaded entry has a ``kind`` field. Returns True if modified.
"""
    changed = False
    for key, meta in cfg.get("downloaded", {}).items():
        if not isinstance(meta, dict):
            continue
        source = {"GWAS Catalog": "gwas_catalog", "PGS Catalog": "pgs_catalog"}.get(meta.get("source"))
        if source is not None:
            meta["source"] = source
            changed = True
        if not meta.get("kind"):
            meta["kind"] = infer_registry_kind(key, meta)
            changed = True
    return changed


def filter_downloaded_registry(
    entries: Dict[str, Any],
    *,
    source: Optional[str] = None,
    kind: Optional[str] = None,
) -> Dict[str, Any]:
    """Filter registry entries by ``source`` and/or ``kind`` metadata.
"""
    if kind is not None and kind not in KINDS:
        raise InputError(f"Invalid data kind {kind!r}; expected one of {', '.join(KINDS)}")
    filtered: Dict[str, Any] = {}
    for key, meta in entries.items():
        if not isinstance(meta, dict):
            continue
        entry_kind = meta.get("kind") or infer_registry_kind(key, meta)
        if kind is not None and entry_kind != kind:
            continue
        if source is not None and meta.get("source") != source:
            continue
        filtered[key] = meta
    return filtered

def initiate_config(log: Optional[Log] = None) -> None:
    """Ensure the downloaded data registry exists."""
    with registry_transaction() as config:
        config.setdefault("downloaded", {})


def update_config(log: Optional[Log] = None, show_all: bool = False) -> Dict[str, Any]:
    """Ensure the registry exists, prune missing local files and backfill kinds.

    A registry file that is not valid JSON is moved aside to ``<config>.invalid`` (kept for
    the user to inspect) with a warning, and an empty registry is started.
    """
    try:
        with registry_transaction():
            pass
    except ValueError:
        config_path = Path(options.paths["config"]).expanduser()
        backup = config_path.with_name(config_path.name + ".invalid")
        os.replace(config_path, backup)
        (log or Log()).warning(f"Registry {config_path} is not valid JSON; moved it to {backup}")
    with registry_transaction() as config:
        entries = config.setdefault("downloaded", {})
        for key, record in list(entries.items()):
            if not isinstance(record, dict) or not record.get("local_path") or not path.exists(record["local_path"]):
                del entries[key]
        backfill_registry_kinds(config)
        if log is not None:
            log.write(" - Local file keywords: ", " ".join(entries))
    return entries


def set_default_directory(dir_path: str, persist: bool = True) -> None:
    '''Set the default directory for reference data downloads.

Parameters
----------
dir_path : str
    Directory path to use for storing downloaded reference data.
persist : bool, optional
    When True (default), save the choice to ~/.gwaslab_agent/settings.json.
'''
    dir_path = path.expanduser(dir_path)
    if not dir_path.endswith(os.sep) and not dir_path.endswith("/"):
        dir_path = dir_path + "/"
    options.set_option("data_directory", dir_path, persist=persist)
    os.makedirs(dir_path, exist_ok=True)

def get_default_directory() -> str:
    '''Get the configured default directory for reference data storage.

Returns
-------
str
    Path to the default data directory from configuration
'''
    return options.paths["data_directory"]

##################################################################################
def check_available_ref(log: Optional[Log] = None, 
                        show_all: bool = False) -> Dict[str, Any]:
    '''Load and return the list of available reference files from configuration for downloading.

Returns
-------
dict
    Dictionary mapping reference names to URLs
'''
    if log is None:
        log = Log()
    log.write(" -Checking available reference files...")
    ref_path = options.paths["reference"]
    if not path.exists(ref_path):
        # if reference.json not exists
        update_available_ref()
    dicts = json.load(open(ref_path))
    if dicts is not None:
        key_list = []
        filtered_dicts = {}
        for key, value in dicts.items():
            key_list.append(key)
            filtered_value = {}
            for value_key, value_value in value.items():
                if value_key in ["description","suggested_use"]:
                    filtered_value[value_key] = value_value
            filtered_dicts[key] = filtered_value

        log.write(" - Available keywords: "," ".join(key_list))
        return filtered_dicts if not show_all else dicts
    else:
        log.write(" -No available reference files.")
    return {}

def update_available_ref(log: Optional[Log] = None) -> None:
    '''Download and update the reference file dictionary from GitHub.
'''
    if log is None:
        log = Log()
    url = 'https://raw.github.com/Cloufield/gwaslab/main/src/gwaslab_agent/data/reference.json'
    log.write("Updating available_ref list from:",url)
    stream_download(url, options.paths["reference"])
    log.write("Available_ref list has been updated!")

##################################################################################

def check_downloaded_ref(
    log: Optional[Log] = None, *, kind: Optional[str] = None, source: Optional[str] = None,
) -> Dict[str, Any]:
    """Return locally present data records, optionally filtered by kind and source."""
    entries = update_config(log)
    return filter_downloaded_registry(entries, kind=kind, source=source)


def _find_local_record(entries, name, *, include_missing=False):
    for key in catalog_lookup_keys(name):
        record = entries.get(key)
        if isinstance(record, dict) and (include_missing or (
            record.get("local_path") and path.exists(record["local_path"])
        )):
            return key, record
        found = find_catalog_entry(entries, key)
        if found is not None:
            return found
    return None


def get_path(
    name: str,
    log: Optional[Log] = None,
    raise_on_missing: bool = False,
) -> Union[str, bool]:
    """Return an existing registry path, or False when missing."""
    log = log if log is not None else Log()
    try:
        with registry_transaction() as config:
            entries = config.setdefault("downloaded", {})
            found = _find_local_record(entries, name)
            if found is not None:
                return found[1]["local_path"]
            registered = _find_local_record(entries, name, include_missing=True)
            if registered is not None and registered[1].get("local_path"):
                log.write(f"File not found on disk: {registered[1]['local_path']}")
                return False
    except (OSError, ValueError) as exc:
        log.write(f"Failed to read config: {exc}")
        if raise_on_missing:
            raise
    log.write(f"No local file found for '{name}'. Please download or add_local_data first.")
    if raise_on_missing:
        raise KeyError(name)
    return False


def download_ref(
    name: str,
    directory: Optional[str] = None,
    local_filename: Optional[str] = None,
    overwrite: bool = False,
    log: Optional[Log] = None
) -> Optional[str]:
    '''Download a reference file based on its identifier from reference.json.

Parameters
----------
name : str
    Reference file identifier
Returns
-------
str or None
    Local path of the file the registry records: the decompressed FASTA or the extracted
    folder for archives, otherwise the downloaded file. None if the download failed (a
    file that fails the MD5 check is moved to ``<file>.md5_failed``).
'''
    if log is None:
        log = Log()
    from_dropbox=0
    with log.muted():
        dicts = check_available_ref(log, show_all=True)
    
    if name in dicts.keys():
        # get url for name
        url = dicts[name]["url"]
        
        log.write(" -Downloading ",name," ...")

        # get file local path
        if directory is None:
            directory = options.paths["data_directory"]
            if not path.exists(directory):
                os.makedirs(directory)
        
        # a catalog entry may name its own file (two builds of dbSNP share the URL basename 00-All.vcf.gz)
        local_filename, from_dropbox = url_to_local_file_name(
            local_filename or dicts[name].get("local_filename"), url, from_dropbox)

        local_path = os.path.join(directory, local_filename)
        log.write(" -Downloading to:",local_path)
        
        # if existing in default path
        if search_local(local_path) == True:
            log.write(" -File {} exists.".format(local_path))
            if overwrite == True:
                log.write(" -Overwriting the existing file.")
                download_file(url, local_path, log=log)
        else:
            download_file(url, local_path, log=log)
        
        # update record in config json
        expected_md5 = dicts[name].get("md5sum") or dicts[name].get("md5")
        if expected_md5:
            file_status = check_file_integrity(local_path=local_path, md5sum=expected_md5, log=log)
            if file_status == 0:
                # move the bad file aside so a later scan or check_and_download does not trust it
                if path.exists(local_path):
                    os.replace(local_path, local_path + ".md5_failed")
                log.warning(f"Md5sum verification of {name} failed; moved the file to {local_path}.md5_failed")
                return None
        update_record("downloaded", name, "local_path", value=local_path)
        
        # the index sub-record (also for VCFs not named *.vcf.gz, e.g. dbSNP GCF_*.gz)
        if isinstance(dicts[name].get("tbi"), dict) and dicts[name]["tbi"].get("url"):
                tbi_url = dicts[name]["tbi"]["url"]
                try:
                    log.write(" -Downloading to:",local_path+".tbi")
                    tbi_path = local_path + ".tbi"
                    if search_local(tbi_path) == True:
                        log.write(" -File {} exists.".format(tbi_path))
                        if overwrite == True:
                            log.write(" -Overwriting the existing file.")
                            download_file(tbi_url, tbi_path, log=log)
                    else:
                        download_file(tbi_url, tbi_path, log=log)

                    update_record("downloaded", name, "tbi", "local_path", value=tbi_path)
                except OSError:  # network/disk errors (requests errors are OSError): the index is optional
                    pass
        
        # FASTA: decompressed; archives (LD scores): extracted, the record points at the folder
        unpacked = unpack(local_path, dicts[name].get("extract_dir"), log=log)
        if unpacked:
            update_record("downloaded", name, "local_path", value=unpacked)
        update_description(name, {**dicts[name], "source": "catalog", "kind": "ref"})
        log.write("Downloaded ", name, " successfully!")
        return unpacked or local_path
    else:
        log.write(name, " is not available. Please use check_available_ref() to check available reference files.")
        return None

#### helper #############################################################################################

def check_file_integrity(local_path: str, md5sum: str, log: Log) -> int:
    '''Calculate and verify the MD5 checksum of a file.

    Returns 1 if MD5 matches, 0 if verification fails.
'''
    return 1 if verify_md5(local_path, md5sum, log=log) else 0

def remove_file(name: str, log: Optional[Log] = None) -> None:
    '''Remove a reference file and its registry record (alias for remove_local_record).
'''
    if log is None:
        log = Log()
    remove_local_record(name, delete_file=True, log=log)

#### helper #############################################################################################
def update_record(*keys: str, value: Any, log: Optional[Log] = None) -> None:
    """Set a nested registry value, creating any missing intermediate mappings."""
    if log is not None:
        log.write(" - Updating record in config file...")
    with registry_transaction(recover_invalid=True) as node:
        for key in keys[:-1]:
            if not isinstance(node.get(key), dict):
                node[key] = {}
            node = node[key]
        node[keys[-1]] = value


def add_local_data(
    keyword: str,
    local_path: str,
    format: Optional[str] = None,
    description: Optional[str] = None,
    md5sum: Optional[str] = None,
    suggested_use: Optional[str] = None,
    tbi: Optional[str] = None,
    csi: Optional[str] = None,
    log: Optional[Log] = None
) -> bool:
    """Add or update local data file to configuration without downloading.
    
Parameters
----------
keyword : str
    Reference identifier for the local data
local_path : str
    Absolute path to the local data file
format : str
    Data format identifier (e.g., 'vcf', 'bcf', 'plink', 'gtf', 'fasta','tsv')
description : str
    Human-readable description of the data
md5sum : str
    MD5 checksum for file integrity verification
suggested_use : str
    Description of typical use cases for this data
tbi : str, optional
    Path to corresponding .tbi index file (if applicable)
csi : str, optional
    Path to corresponding .csi index file (if applicable)
log : gwaslab_agent.g_Log.Log, optional
    Logger instance for recording operations
Returns
-------
bool
    True if successfully added, False otherwise
"""
    # Verify file exists
    if log is None:
        log = Log()
    if not os.path.exists(local_path):
        log.write(f"Error: Local file {local_path} does not exist.")
        return False
    
    # Prepare metadata structure
    meta = {
        "local_path": os.path.abspath(local_path),
        "description": description,
        "suggested_use": suggested_use,
        "md5sum": md5sum,
        "format": format,
        "source": "local",
        "kind": "ref",
    }
    
    # Add TBI index if provided
    if tbi and os.path.exists(tbi):
        meta["tbi"] = {"local_path": tbi}
    if csi and os.path.exists(csi):
        meta["csi"] = {"local_path": csi}

    # Update configuration with metadata
    update_description(keyword, meta, log=log)
    log.write(f"Successfully registered local data '{keyword}' in configuration")
    return True

def remove_local_record(
    keyword: str,
    delete_file: bool = False,
    log: Optional[Log] = None,
) -> bool:
    """Remove a record and optionally delete its unshared data and sidecar files."""
    log = log if log is not None else Log()
    rollback = ExitStack()
    try:
        with ExitStack() as temporary:
            with registry_transaction(rollback=rollback) as config:
                entries = config.setdefault("downloaded", {})
                found = _find_local_record(entries, keyword) or _find_local_record(entries, keyword, include_missing=True)
                if found is None:
                    log.write(f"Error: No record found for '{keyword}' in configuration.")
                    return False
                key, record = found
                if delete_file:
                    shared = {file.resolve() for other, entry in entries.items()
                              if other != key and isinstance(entry, dict) for file in record_paths(entry)}
                    for file in dict.fromkeys(record_paths(record)):
                        if file.resolve() in shared or not (file.is_file() or file.is_symlink()):
                            continue
                        backup_dir = Path(temporary.enter_context(TemporaryDirectory(prefix=".download-", dir=file.parent)))
                        backup = backup_dir / file.name
                        os.replace(file, backup)
                        rollback.callback(os.replace, backup, file)
                del entries[key]
    except (OSError, TypeError, ValueError) as exc:
        log.write(f"Error: Failed to update local data: {exc}")
        return False

    log.write(f"Successfully removed record '{key}' from configuration")
    return True


def _iter_scan_files(data_dir: str, recursive: bool) -> List[Tuple[str, str]]:
    """Return (basename, absolute_path) pairs under data_dir.
"""
    pairs: List[Tuple[str, str]] = []
    if not recursive:
        for name in os.listdir(data_dir):
            fp = os.path.join(data_dir, name)
            if os.path.isfile(fp):
                pairs.append((name, fp))
        return pairs
    for root, dirs, files in os.walk(data_dir):
        dirs[:] = [name for name in dirs if not name.startswith(".download-")]
        for name in files:
            fp = os.path.join(root, name)
            pairs.append((name, fp))
    return pairs


def scan_downloaded_files(
    log=None,
    directory: Optional[str] = None,
    recursive: bool = False,
):
    """Scan data directory for files not in config and match with available references.
"""
    if log is None:
        log = Log()
    log.write("Starting to scan data directory for unregistered files...")

    if directory is None:
        data_dir = os.path.abspath(os.path.expanduser(options.paths["data_directory"]))
    else:
        data_dir = os.path.abspath(os.path.expanduser(directory))

    log.write(f" -Scanning directory: {data_dir}")
    if recursive:
        log.write(" -Recursive scan enabled")

    if not os.path.isdir(data_dir):
        log.write(f" -Directory does not exist: {data_dir}")
        return False

    try:
        file_pairs = _iter_scan_files(data_dir, recursive=recursive)
    except OSError as e:
        log.write(f" -Error reading directory: {str(e)}")
        return False

    downloaded = check_downloaded_ref(log) or {}

    registered_basenames = set()
    registered_paths = set()
    for _key, meta in downloaded.items():
        if isinstance(meta, dict) and meta.get("local_path"):
            registered_basenames.add(os.path.basename(meta["local_path"]))
            registered_paths.add(Path(meta["local_path"]).resolve())
        if isinstance(meta, dict) and isinstance(meta.get("tbi"), dict):
            tbi_path = meta["tbi"].get("local_path")
            if tbi_path:
                registered_basenames.add(os.path.basename(tbi_path))

    with log.muted():
        available = check_available_ref(log, show_all=True)

    for filename, local_path in sorted(file_pairs):
        candidate_path = Path(local_path).resolve()
        if candidate_path in registered_paths:
            continue
        try:
            catalog_file = identify_catalog_file(candidate_path)
            if catalog_file is not None:
                key, record = catalog_file
                with registry_transaction() as config:
                    entries = config.setdefault("downloaded", {})
                    used_paths = {file.resolve() for entry in entries.values() if isinstance(entry, dict)
                                  for file in record_paths(entry)}
                    if find_catalog_entry(entries, key) is not None or candidate_path in used_paths:
                        log.write(f"  -Skipping {local_path}: its path or key {key} is already registered")
                        continue
                    if not candidate_path.is_file():
                        continue
                    entries[key] = {**record, "local_path": str(candidate_path)}
                log.write(f"  -Registered {key} with path: {candidate_path}")
                continue
        except (InputError, OSError, ValueError) as exc:
            log.warning(f"  -Skipping {local_path}: {exc}")
            continue
        if filename in registered_basenames:
            continue

        matched_ref = None
        matched_info = None
        for ref_name, ref_info in available.items():
            url_filename = ref_info.get("local_filename") or os.path.basename(ref_info["url"])
            if filename == url_filename:
                matched_ref = ref_name
                matched_info = ref_info
                log.write(f"  -Matched with reference: {ref_name}")
                break

        if not matched_ref or matched_info is None:
            continue

        try:
            update_description(
                matched_ref,
                {
                    **matched_info,
                    "local_path": local_path,
                    "source": "catalog",
                    "kind": "ref",
                },
                log=log,
            )
            log.write(
                f"  -Registered {matched_ref} with path: {local_path}",
            )
        except (OSError, TypeError, ValueError) as e:
            log.write(f"  -Error updating config for {filename}: {str(e)}")

    log.write("Completed scanning data directory")
    return True

def download_file(url: str, file_path: Optional[str] = None, overwrite: bool = True,
                  *, log: Optional[Log] = None) -> Optional[str]:
    '''Low-level file download utility with streaming support.

    Returns the path where the file was saved.
'''
    if file_path is not None:
        stream_download(url, file_path, timeout=20, overwrite=overwrite, progress_log=log)
        return file_path
    return None

def url_to_local_file_name(
    local_filename: Optional[str],
    url: str,
    from_dropbox: int
) -> Tuple[str, int]:
    '''Convert URL to valid local filename, handling Dropbox special cases.

Parameters
----------
local_filename : str, optional
    Optional custom filename
url : str
    Source URL
from_dropbox : int
    Dropbox indicator flag
Returns
-------
tuple
    (processed filename, dropbox flag)
'''
    if local_filename is None:
        # if local name not provided, grab it from url
        local_filename = url.split('/')[-1]
        
    if re.search(r'[?&]dl=1(&|$)', local_filename):
        # a Dropbox share link: drop the query (?rlkey=..&st=..&dl=1 in any order)
        from_dropbox = 1
        local_filename = local_filename.split("?", 1)[0]
    return local_filename, from_dropbox

##########################################################################################################

def check_and_download(name: str, log: Optional[Log] = None) -> str:
    '''Ensure a reference file exists by downloading if necessary.

    Returns the local path. Raises RuntimeError when download fails.
'''
    if log is None:
        log = Log()
    with log.muted():
        data_path = get_path(name, log=log)
    if data_path is not False and path.exists(data_path):
        return data_path

    dir_path = get_default_directory()
    if not path.exists(dir_path):
        os.makedirs(dir_path)
    downloaded_path = download_ref(name, directory=dir_path, log=log)
    if downloaded_path is None:
        raise RuntimeError(f"Failed to download reference '{name}'.")
    return downloaded_path

def search_local(file_path: str) -> bool:
    return path.exists(file_path)

##### format book ###################################################################################################

def update_formatbook(log: Optional[Log] = None) -> None:
    '''Download and update the formatbook dictionary from GitHub.
'''
    if log is None:
        log = Log()
    url = 'https://raw.githubusercontent.com/Cloufield/FormatBook/v5/formatbook.json'
    log.write("Updating formatbook from:",url)
    data_path = options.paths["formatbook"]
    log.write("Overwrite formatbook to : ",data_path)
    stream_download(url, data_path)
    book=json.load(open(data_path))
    available_formats = list(book.keys())
    available_formats.sort()
    log.write("Available formats:",",".join(available_formats))
    log.write("Formatbook has been updated!")

def list_formats_with_descriptions(log: Optional[Log] = None, *, silent: bool = False) -> List[Tuple[str, str]]:
    """Return sorted (format keyword, description) entries from the formatbook.

    Description is taken from ``meta_data.format_name`` when present.

Parameters
----------
silent : bool, default False
    If True, do not write the "Available formats" line to the log (for CLI tables).
"""
    if log is None:
        log = Log()
    data_path = options.paths["formatbook"]
    with open(data_path, encoding="utf-8") as f:
        book = json.load(f)
    rows: List[Tuple[str, str]] = []
    for key in sorted(book.keys()):
        meta = book[key].get("meta_data") or {}
        raw = meta.get("format_name", "")
        if raw is None:
            desc = ""
        elif isinstance(raw, str):
            desc = raw
        else:
            desc = str(raw)
        rows.append((key, desc))
    if not silent:
        log.write("Available formats:", ",".join(k for k, _ in rows))
    return rows


def list_formats(log: Optional[Log] = None) -> List[str]:
    '''Display all available formats in the formatbook for GWASLab.
'''
    if log is None:
        log = Log()
    return [k for k, _ in list_formats_with_descriptions(log)]

def check_format(fmt: str, log: Optional[Log] = None) -> Dict[str, str]:
    '''Check the header conversion dictionary between a given format and GWASLab format.

Parameters
----------
fmt : str
    Format name to check
log : Log, optional
    Logger instance
Returns
-------
Dict[str, str]
    Dictionary mapping format headers to GWASLab headers
'''
    if log is None:
        log = Log()
    data_path = options.paths["formatbook"]
    book=json.load(open(data_path))
    log.write("Available formats:",end="")
    for i in book[fmt].keys():
        log.write(i,end="")
    log.write("") 
    for i in book[fmt].values():
        log.write(i,end="")
    return book[fmt]
