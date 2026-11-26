"""Local storage shared by the GWAS Catalog and PGS Catalog downloaders."""

from __future__ import annotations

import gzip
import os
import re
import shutil
import zlib
from contextlib import ExitStack
from pathlib import Path

import yaml

from gwaslab_agent.common.download import verify_md5
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.settings import options, registry_transaction

GCST_ID = re.compile(r"GCST[0-9]+", re.IGNORECASE | re.ASCII)
PGS_ID = re.compile(r"PGS[0-9]{6}", re.IGNORECASE | re.ASCII)
KINDS = ("ref", "sumstats", "pgs")
_PGS_FILE = re.compile(r"(PGS[0-9]{6})(?:_hmPOS_(GRCh37|GRCh38))?\.txt\.gz", re.IGNORECASE)
_GWAS_FILE = re.compile(r"(GCST[0-9]+)(?=[._-]).*\.(?:tsv|txt|vcf)(?:\.gz)?", re.IGNORECASE)


def gwas_variant(name: str, *, harmonised_directory: bool = False) -> str:
    return "harmonised" if harmonised_directory or ".h." in name.lower() else "raw"


def sumstats_format(name: str) -> str:
    suffixes = Path(name).suffixes
    count = 2 if name.lower().endswith(".gz") else 1
    return "".join(suffixes[-count:]).lower().lstrip(".") or "unknown"


def read_gwas_metadata(path: Path, data_name: str) -> dict:
    """Extract assembly and any checksum explicitly associated with the data file."""
    try:
        data = yaml.load(path.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    except (ValueError, yaml.YAMLError):
        return {}
    if not isinstance(data, dict):
        return {}
    metadata = {}
    assembly = data.get("genome_assembly")
    if isinstance(assembly, str):
        metadata["build"] = assembly
    checksum = data.get("data_file_md5sum")
    if data.get("data_file_name") == data_name and isinstance(checksum, str) and re.fullmatch(r"[a-fA-F0-9]{32}", checksum):
        metadata["md5sum"] = checksum.lower()
    return metadata


def pgs_key(accession: str, build: str | None) -> str:
    return f"{accession}:{build}" if build else accession


def catalog_lookup_keys(name: str) -> tuple[str, ...]:
    accession, separator, version = name.partition(":")
    if GCST_ID.fullmatch(accession):
        accession = accession.upper()
        if not separator:
            return (f"{accession}:harmonised", f"{accession}:raw", accession)
        return (f"{accession}:{version.lower()}",)
    if PGS_ID.fullmatch(accession):
        if not separator:
            return (accession.upper(),)
        if version.lower() in ("grch37", "grch38"):
            return (f"{accession.upper()}:GRCh{version[-2:]}",)
    return (name,)


def find_catalog_entry(entries: dict, key: str) -> tuple[str, dict] | None:
    """Find an existing version, with support for the old bare GCST records."""
    record = entries.get(key)
    if isinstance(record, dict) and record.get("local_path") and Path(record["local_path"]).is_file():
        return key, record
    accession, _, variant = key.partition(":")
    if not variant or not GCST_ID.fullmatch(accession):
        return None
    legacy = entries.get(accession)
    if not isinstance(legacy, dict) or not legacy.get("local_path"):
        return None
    local = Path(legacy["local_path"])
    if "harmonised_downloaded" in legacy:
        legacy_variant = "harmonised" if legacy["harmonised_downloaded"] else "raw"
    else:
        original_name = legacy.get("url", "").rsplit("/", 1)[-1] or local.name
        if not _GWAS_FILE.fullmatch(original_name):
            return None
        legacy_variant = gwas_variant(original_name, harmonised_directory=local.parent.name.lower() == "harmonised")
    if legacy_variant == variant and local.is_file():
        return accession, legacy
    return None


def catalog_directory(accession: str, output_dir, log) -> Path:
    base = Path(options.paths["data_directory"] if output_dir is None else output_dir).expanduser().resolve()
    target = base / accession
    if target.exists() and not target.is_dir():
        target = base / f"{accession}_files"
        log.warning(f" -Using fallback data directory: {target}")
    return target


def check_download_options(filename, timeout, chunk_size) -> None:
    if filename is not None and (not filename or filename in (".", "..") or re.search(r"[/\\\x00]", filename)):
        raise InputError("filename must be a single file name")
    if timeout <= 0 or chunk_size <= 0:
        raise InputError("timeout and chunk_size must be positive")


def cached_catalog_path(
    key: str, directory: Path | None, filename: str | None, log, *, previously_preferred: bool = False,
) -> str | None:
    with registry_transaction() as config:
        entries = config.setdefault("downloaded", {})
        found = find_catalog_entry(entries, key)
        if found is None:
            return None
        stored_key, record = found
        if PGS_ID.fullmatch(key.split(":", 1)[0]) and record.get("kind") != "pgs":
            return None
        if previously_preferred and not record.get("harmonised_requested"):
            return None
        local = Path(record["local_path"]).resolve()
        if directory is not None and local.parent != directory:
            return None
        if filename is not None and local.name != filename:
            return None
        if stored_key != key:
            entries[key] = entries.pop(stored_key)
        log.write(f" -Using registered file: {local}")
        return str(local)


def record_paths(entry: dict):
    """Yield the primary path and the supported local sidecar paths."""
    if entry.get("local_path"):
        yield Path(entry["local_path"])
    for field in ("tbi", "csi", "meta_yaml", "md5_file"):
        sidecar = entry.get(field)
        if isinstance(sidecar, dict) and sidecar.get("local_path"):
            yield Path(sidecar["local_path"])


def publish_catalog_file(key: str, record: dict, staged: dict[Path, Path], *, overwrite: bool) -> str:
    """Publish verified files and their registry entry, restoring files if registration fails."""
    target = Path(record["local_path"])
    rollback = ExitStack()
    with registry_transaction(rollback=rollback) as config:
        entries = config.setdefault("downloaded", {})
        found = find_catalog_entry(entries, key)
        previous_key, previous = found if found is not None else (key, {})
        proposed_paths = {path.resolve() for path in record_paths(record)}
        for other, entry in entries.items():
            if other in (key, previous_key) or not isinstance(entry, dict):
                continue
            if any(path.resolve() in proposed_paths for path in record_paths(entry)):
                raise InputError(f"{target} is already registered to {other}")
        if (not overwrite and previous.get("local_path") and previous.get("kind") == record["kind"]
                and Path(previous["local_path"]).resolve() == target.resolve()):
            if previous_key != key:
                entries[key] = entries.pop(previous_key)
            return str(target)
        for destination, source in staged.items():
            if not overwrite and destination == target and destination.exists():
                raise InputError(f"File appeared during download: {target}. Retry to verify the existing file.")
            if destination.exists():
                backup = source.with_name(source.name + ".previous")
                try:
                    os.link(destination, backup)
                except OSError:
                    shutil.copy2(destination, backup)
                rollback.callback(os.replace, backup, destination)
            else:
                rollback.callback(destination.unlink, missing_ok=True)
            os.replace(source, destination)
        if not target.is_file():
            raise InputError(f"Downloaded file is missing: {target}")
        if previous_key != key:
            del entries[previous_key]
        entries[key] = record
    return str(target)


def inspect_pgs_file(path: Path, accession: str, build: str | None) -> None:
    """Verify the identifying header and read through the gzip trailer."""
    try:
        with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
            if not stream.readline().startswith("###PGS CATALOG SCORING FILE"):
                raise ValueError("missing PGS Catalog header")
            metadata = {}
            for line in stream:
                if not line.startswith("#"):
                    if line.strip():
                        break
                    continue
                key, separator, value = line.lstrip("#").partition("=")
                if separator:
                    metadata[key.strip().lower()] = value.strip()
            else:
                raise ValueError("missing scoring columns")
            columns = set(line.strip().split("\t"))
            required = {"effect_allele", "effect_weight"}
            if build is not None:
                required.update(("hm_chr", "hm_pos"))
            if not required.issubset(columns):
                raise ValueError("missing scoring columns")
            if metadata.get("pgs_id", metadata.get("pgs id")) != accession:
                raise ValueError(f"expected score {accession}")
            if metadata.get("hmpos_build") != build:
                raise ValueError(f"expected {'original file' if build is None else build}")
            if not stream.read(1):
                raise ValueError("scoring file has no variant rows")
            while stream.read(1024 * 1024):
                pass
    except (OSError, EOFError, ValueError, zlib.error) as exc:
        raise InputError(f"Invalid PGS scoring file {path.name}: {exc}") from exc


def identify_catalog_file(path: Path) -> tuple[str, dict] | None:
    """Recognize standard Catalog files using their names and available local metadata."""
    pgs = _PGS_FILE.fullmatch(path.name)
    if pgs:
        accession = pgs[1].upper()
        build = f"GRCh{pgs[2][-2:]}" if pgs[2] else None
        inspect_pgs_file(path, accession, build)
        return pgs_key(accession, build), {
            "source": "pgs_catalog", "kind": "pgs", "pgs_id": accession, "build": build,
            "format": "pgscatalog", "variant": "harmonised" if build else "original",
        }
    gwas = _GWAS_FILE.fullmatch(path.name)
    if gwas and not path.name.lower().endswith((".f.tsv", ".f.tsv.gz")):
        if not path.is_file() or not path.stat().st_size:
            raise InputError("GWAS summary statistics file is missing or empty")
        accession = gwas[1].upper()
        variant = gwas_variant(path.name, harmonised_directory=path.parent.name.lower() == "harmonised")
        record = {"source": "gwas_catalog", "kind": "sumstats", "gcst_id": accession, "variant": variant,
                  "harmonised_downloaded": variant == "harmonised", "format": sumstats_format(path.name)}
        metadata_path = path.with_name(path.name + "-meta.yaml")
        if metadata_path.is_file():
            record["meta_yaml"] = {"local_path": str(metadata_path)}
            record.update(read_gwas_metadata(metadata_path, path.name))
            if "md5sum" in record:
                if not verify_md5(str(path), record["md5sum"]):
                    raise InputError("GWAS summary statistics failed MD5 verification")
                record["md5_verified"] = True
        checksum_path = path.with_name(path.name + ".md5sum.txt")
        if checksum_path.is_file():
            record["md5_file"] = {"local_path": str(checksum_path)}
        return f"{accession}:{variant}", record
    return None
