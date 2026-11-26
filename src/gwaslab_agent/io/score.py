"""Read polygenic scoring files with their coordinate and weight declarations."""

from csv import Error as CsvError, reader
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.compress import open_text
from gwaslab_agent.io.registry import resolve_format
from gwaslab_agent.schema.build import resolve_build
from gwaslab_agent.schema.chromosomes import contig_number
from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource

_HUMAN = "homo sapiens"
_MISSING = ("", ".", "NA", "N/A", "NR", "NaN")
_DOSAGE_WEIGHTS = ("dosage_0_weight", "dosage_1_weight", "dosage_2_weight")
_LEGACY_KEYS = {
    "pgs name": "pgs_name", "reported trait": "trait_reported", "original genome build": "genome_build",
    "number of variants": "variants_number", "pgs id": "pgs_id", "pgp id": "pgp_id",
}


class ScoreData(NamedTuple):
    """Ordered score rows and their original and effective coordinate metadata."""

    data: pd.DataFrame
    metadata: dict


def read_score(path, *, format=None, build=None) -> ScoreData:
    """Read a local PGS Catalog scoring file without converting its weights."""
    path = Path(path).expanduser()
    if not path.is_file():
        raise InputError(f"Scoring file not found: {path}")
    try:
        resolve_format(path, "score", format)
        with open_text(path, encoding="utf-8-sig", newline="") as stream:
            header, fields = _score_header(stream)
            data = pd.DataFrame.from_records(_score_rows(stream, len(fields)), columns=fields)
    except (OSError, EOFError, UnicodeError, CsvError, InputError) as exc:
        raise InputError(f"Cannot read PGS Catalog scoring file {path}: {exc}") from exc

    metadata = _score_metadata(path, header, data, build)
    return ScoreData(_standardize_score(data, metadata), metadata)


def _score_header(stream):
    header = {}
    for line in stream:
        if line.startswith("#"):
            key, separator, value = line.lstrip("#").strip().partition("=")
            if separator:
                key = key.strip()
                if key in header and header[key] != value.strip():
                    raise InputError(f"Conflicting values for header field {key!r}")
                header[key] = value.strip()
        elif line.strip():
            fields = next(reader([line], delimiter="\t", strict=True))
            if len(set(fields)) != len(fields):
                raise InputError("Duplicate scoring columns")
            missing = {"effect_allele", "effect_weight"}.difference(fields)
            if missing:
                raise InputError(f"Missing scoring columns: {', '.join(sorted(missing))}")
            return header, fields
    raise InputError("Missing tab-delimited scoring header")


def _score_rows(stream, width):
    for row_number, row in enumerate(reader(stream, delimiter="\t", strict=True), start=1):
        if not row:
            continue
        if len(row) != width:
            raise InputError(f"Scoring row {row_number} has {len(row)} fields, expected {width}")
        yield row


def _score_metadata(path, header, data, build):
    fields = {_LEGACY_KEYS.get(key.lower(), key.lower()): value for key, value in header.items()}
    harmonized = "hmpos_build" in fields or "hm_chr" in data or "hm_pos" in data
    if harmonized and not {"hm_chr", "hm_pos"}.issubset(data.columns):
        raise InputError("PGS Catalog hmPOS files require both hm_chr and hm_pos columns")
    original = fields.get("genome_build")
    hm_build = fields.get("hmpos_build")
    declared = hm_build if harmonized else original
    if build is not None and resolve_build(build, _HUMAN) is None:
        raise InputError(f"Unsupported PGS build: {build!r}")
    genomic = GenomicMetadata.resolve(
        MetadataSource(str(path), _HUMAN, declared), MetadataSource("caller", build=build),
    )
    weight_type = fields.get("weight_type")
    if not weight_type and "weight_type" in data:
        types = _score_column(data, "weight_type").dropna().unique()
        if len(types) > 1:
            raise InputError("Conflicting weight_type values in scoring rows")
        weight_type = types[0] if len(types) else None
    return {
        "format_version": fields.get("format_version", "1.0"),
        "pgs_id": fields.get("pgs_id"),
        "variants_number": fields.get("variants_number"),
        "weight_type": weight_type,
        "original_build": original,
        "harmonized_build": hm_build,
        "harmonized": harmonized,
        "genomic": genomic,
        "header": header,
    }


def _score_column(data, name):
    if name not in data:
        return pd.Series(pd.NA, index=data.index, dtype="string")
    return data[name].astype("string").str.strip().replace(_MISSING, pd.NA)


def _standardize_score(data, metadata):
    if data.empty:
        raise InputError("PGS Catalog scoring file has no variant rows")
    harmonized = metadata["harmonized"]
    contigs = _score_column(data, "hm_chr" if harmonized else "chr_name")
    positions = _score_column(data, "hm_pos" if harmonized else "chr_position")
    if not positions.dropna().str.fullmatch(r"[0-9]+").all():
        raise InputError("PGS Catalog positions must be positive integers")
    try:
        position = positions.astype("Int64")
    except (ValueError, OverflowError) as exc:
        raise InputError("PGS Catalog positions are out of range") from exc
    if position.le(0).any():
        raise InputError("PGS Catalog positions must be positive integers")

    ea = _score_column(data, "effect_allele")
    nea = _score_column(data, "other_allele").fillna(_score_column(data, "reference_allele"))
    rsid = _score_column(data, "rsID")
    if harmonized:
        nea = nea.fillna(_score_column(data, "hm_inferOtherAllele"))
        rsid = _score_column(data, "hm_rsID").fillna(rsid)
    if ea.isna().any():
        raise InputError("Missing effect_allele in PGS Catalog scoring rows")
    raw_weight = _score_column(data, "effect_weight")
    try:
        weights = raw_weight.astype("Float64")
    except (ValueError, OverflowError) as exc:
        raise InputError("Invalid effect_weight in PGS Catalog scoring rows") from exc
    dosage_weights = pd.concat([_score_column(data, name) for name in _DOSAGE_WEIGHTS], axis=1)
    if (~np.isfinite(weights.dropna())).any() or (weights.isna() & ~dosage_weights.notna().any(axis=1)).any():
        raise InputError("Missing or non-finite effect_weight in PGS Catalog scoring rows")

    build = metadata["genomic"].build
    mapping = {label: contig_number(label, _HUMAN, build.code if build else None) for label in contigs.dropna().unique()}
    canonical = pd.DataFrame({
        "CONTIG": contigs, "CHR": contigs.map(mapping).astype("Int64"), "POS": position,
        "RSID": rsid, "EA": ea, "NEA": nea, "WEIGHT": weights,
    })
    return canonical.join(data, rsuffix="_SOURCE")
