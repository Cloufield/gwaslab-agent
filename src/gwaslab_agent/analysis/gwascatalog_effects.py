"""Parse reported Catalog effects and align only with study-specific evidence."""

from __future__ import annotations

import math
import re
from pathlib import Path

import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.table import read_table
from gwaslab_agent.schema.chromosomes import get_chr_to_number

_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
_BETA = re.compile(rf"(?P<magnitude>{_NUMBER})(?:\s+(?P<unit>.+?)\s+(?P<direction>increase|decrease))?", re.I)
_MISSING = {"", "-", "?", "nr", "na", "n/a", "nan", "none", "<na>", "not reported"}
_BASES = frozenset("ACGT")
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_CHROMOSOMES = get_chr_to_number(max_chr=25)

EFFECT_FIELDS = (
    "BETA", "BETA_TEXT", "BETA_UNIT", "OR", "OR_TEXT", "OR_PER_COPY_NUM",
    "CI_LOWER", "CI_UPPER", "CI_TEXT", "BETA_95L", "BETA_95U", "OR_95L", "OR_95U", "RAF", "RAF_TEXT",
)
ALIGNED_FIELDS = (
    "GC_Beta_GL_EA", "GC_OR_GL_EA", "GC_Beta_95L_GL_EA", "GC_Beta_95U_GL_EA",
    "GC_OR_95L_GL_EA", "GC_OR_95U_GL_EA", "GC_Alignment_Status", "GC_Alignment_Source",
)
EVIDENCE_FIELDS = (
    "association_id", "accession_id", "rs_id", "chromosome", "position", "catalog_ea", "catalog_nea",
    "input_ea", "input_nea", "strand_relation", "effect_model", "source",
)
_ALLELE_FIELDS = ("catalog_ea", "catalog_nea", "input_ea", "input_nea")
_EFFECT_NUMBERS = ("BETA", "OR", "BETA_95L", "BETA_95U", "OR_95L", "OR_95U", "RAF")


def _number(value):
    text = str(value).strip()
    if re.fullmatch(_NUMBER, text):
        result = float(text)
        if math.isfinite(result):
            return result
    return None


def _reported(value):
    return str(value).strip().casefold() not in _MISSING


def _beta(value):
    match = _BETA.fullmatch(str(value).strip())
    if match is None:
        return None, None
    magnitude, unit, direction = match.group("magnitude", "unit", "direction")
    beta = _number(magnitude)
    if beta is None or direction is None:
        return beta, unit
    if direction.lower() == "increase":
        return (beta if beta >= 0 else None), unit
    return (-abs(beta) if not magnitude.startswith("+") or beta == 0 else None), unit


def parse_catalog_effects(associations: pd.DataFrame) -> pd.DataFrame:
    """Keep original effect fields and classify only compatible confidence bounds."""
    records = []
    for row in associations.to_dict("records"):
        beta_text, or_text = row.get("beta"), row.get("or_value")
        per_copy = row.get("or_per_copy_num")
        beta, unit = _beta(beta_text)
        odds = [_number(value) for value in (or_text, per_copy)]
        odds = [value for value in odds if value is not None]
        odds_ratio = odds[0] if odds and odds[0] > 0 and all(value == odds[0] for value in odds) else None

        lower, upper = _number(row.get("ci_lower")), _number(row.get("ci_upper"))
        interval = lower is not None and upper is not None
        beta_interval = interval and beta is not None and lower <= beta <= upper and not any(
            _reported(value) for value in (or_text, per_copy)
        )
        or_interval = interval and odds_ratio is not None and 0 < lower <= odds_ratio <= upper and not _reported(beta_text)

        raf_text = row.get("risk_frequency")
        raf = _number(raf_text)
        records.append((
            beta, beta_text, unit, odds_ratio, or_text, per_copy,
            row.get("ci_lower"), row.get("ci_upper"), row.get("range"),
            lower if beta_interval else None, upper if beta_interval else None,
            lower if or_interval else None, upper if or_interval else None,
            raf if raf is not None and 0 <= raf <= 1 else None, raf_text,
        ))
    result = pd.DataFrame(records, columns=EFFECT_FIELDS, index=associations.index)
    return result.astype(dict.fromkeys(_EFFECT_NUMBERS, "float64"))


def _chromosome(value):
    return _CHROMOSOMES.get(str(value).strip().upper().removeprefix("CHR"))


def _integer(value):
    if re.fullmatch(r"[1-9][0-9]*", str(value)):
        return int(value)
    return None


def read_alignment_evidence(path: Path | None, build: str) -> dict:
    """Load the caller's verified GRCh38 study allele and model assertions."""
    if path is None:
        return {}
    if build != "38":
        raise InputError("Catalog alignment evidence requires GRCh38 input")
    try:
        table = read_table(path, format="tsv", dtype="string", keep_default_na=False)
    except (OSError, ValueError) as exc:
        raise InputError(f"Cannot read Catalog alignment evidence {path}: {exc}") from exc
    if set(table) != set(EVIDENCE_FIELDS) or not isinstance(table.index, pd.RangeIndex):
        raise InputError(f"Catalog alignment evidence requires these TSV columns: {', '.join(EVIDENCE_FIELDS)}")

    records = {}
    for line, row in enumerate(table.to_dict("records"), 2):
        row = {field: value.strip() for field, value in row.items()}
        for field in _ALLELE_FIELDS:
            row[field] = row[field].upper()
        association_id = _integer(row["association_id"])
        row["chromosome"] = _chromosome(row["chromosome"])
        row["position"] = _integer(row["position"])
        if (not association_id or not row["chromosome"] or not row["position"]
                or not re.fullmatch(r"GCST[0-9]+", row["accession_id"])
                or not re.fullmatch(r"rs[0-9]+", row["rs_id"])
                or any(row[field] not in _BASES for field in _ALLELE_FIELDS)
                or row["catalog_ea"] == row["catalog_nea"] or row["input_ea"] == row["input_nea"]
                or row["strand_relation"] not in ("same", "reverse")
                or not row["effect_model"] or not row["source"]):
            raise InputError(f"Invalid Catalog alignment evidence at TSV line {line}")
        key = (association_id, row["input_ea"], row["input_nea"])
        if key in records:
            raise InputError(f"Duplicate Catalog alignment evidence at TSV line {line} for association {association_id}")
        records[key] = row
    return records


def _catalog_snp(row):
    """Return the only reported SNP and effect allele when the two API fields agree."""
    structured = row.get("snp_allele")
    encoded = row.get("snp_effect_allele")
    explicit = None
    if isinstance(structured, list) and structured:
        if len(structured) != 1 or not isinstance(structured[0], dict):
            return None
        explicit = (structured[0].get("rs_id"), structured[0].get("effect_allele"))
    if isinstance(encoded, list) and encoded:
        if len(encoded) != 1 or not isinstance(encoded[0], str):
            return None
        rs_id, separator, allele = encoded[0].partition("-")
        if not separator or (explicit is not None and explicit != (rs_id, allele)):
            return None
        explicit = (rs_id, allele)
    return explicit


def reported_effect_alleles(associations: pd.DataFrame) -> pd.Series:
    """Label a reported allele only if it belongs to the queried single variant."""
    alleles = []
    for row in associations.to_dict("records"):
        reported = _catalog_snp(row)
        is_complex = any(pd.api.types.is_bool(row.get(flag)) and row[flag]
                         for flag in ("multi_snp_haplotype", "snp_interaction"))
        alleles.append(reported[1] if reported and reported[0] == row["rsID"] and not is_complex else None)
    return pd.Series(alleles, index=associations.index, dtype="string")


def _alignment(catalog, variant, evidence):
    ea, nea = (str(variant.get(field, "")).strip().upper() for field in ("EA", "NEA"))
    record = evidence.get((_integer(catalog.get("association_id")), ea, nea))
    if record is None:
        return None, "no_evidence", None
    source = record["source"]
    if record["effect_model"] != "additive_per_allele":
        return None, "unsupported_model", source
    if any(not pd.api.types.is_bool(catalog.get(flag)) or catalog[flag]
           for flag in ("multi_snp_haplotype", "snp_interaction")):
        return None, "unsupported_association", source

    locations = catalog.get("locations")
    location = locations[0] if isinstance(locations, list) and len(locations) == 1 else None
    match = re.fullmatch(r"([^:]+):([1-9][0-9]*)", location or "") if isinstance(location, str) else None
    expected = (record["chromosome"], record["position"])
    if (catalog.get("accession_id") != record["accession_id"]
            or variant.get("rsID") != record["rs_id"]
            or (_chromosome(variant.get("CHR")), _integer(variant.get("POS"))) != expected
            or match is None or (_chromosome(match[1]), int(match[2])) != expected
            or _catalog_snp(catalog) != (record["rs_id"], record["catalog_ea"])):
        return None, "evidence_mismatch", source

    catalog_ea, catalog_nea = record["catalog_ea"], record["catalog_nea"]
    if record["strand_relation"] == "reverse":
        catalog_ea, catalog_nea = catalog_ea.translate(_COMPLEMENT), catalog_nea.translate(_COMPLEMENT)
    if (catalog_ea, catalog_nea) == (ea, nea):
        return False, "same_effect_allele", source
    if (catalog_ea, catalog_nea) == (nea, ea):
        return True, "swapped_effect_allele", source
    return None, "evidence_mismatch", source


def _reciprocal(value):
    if pd.notna(value):
        ratio = 1 / float(value)
        if math.isfinite(ratio):
            return ratio
    return None


def align_catalog_effects(variants, catalog_rows, associations, effects, evidence):
    """Derive effects in input-EA orientation using only matching evidence rows."""
    records = []
    for variant, row_id in zip(variants.to_dict("records"), catalog_rows, strict=True):
        if pd.isna(row_id) or not evidence:
            records.append((None,) * 6 + ("no_evidence", None))
            continue

        swap, status, source = _alignment(associations.loc[row_id], variant, evidence)
        if swap is None:
            records.append((None,) * 6 + (status, source))
            continue

        effect = effects.loc[row_id]
        beta, odds = effect["BETA"], effect["OR"]
        lower, upper = effect["BETA_95L"], effect["BETA_95U"]
        or_lower, or_upper = effect["OR_95L"], effect["OR_95U"]
        if swap:
            beta = -beta if pd.notna(beta) else None
            lower, upper = (None if pd.isna(value) else -value for value in (upper, lower))
            odds = _reciprocal(odds)
            or_lower, or_upper = _reciprocal(or_upper), _reciprocal(or_lower)
            if or_lower is None or or_upper is None:
                or_lower = or_upper = None
        records.append((beta, odds, lower, upper, or_lower, or_upper, status, source))
    result = pd.DataFrame(records, columns=ALIGNED_FIELDS, index=variants.index)
    return result.astype(dict.fromkeys(ALIGNED_FIELDS[:6], "float64"))
