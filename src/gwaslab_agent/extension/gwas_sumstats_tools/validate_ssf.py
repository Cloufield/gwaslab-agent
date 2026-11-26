"""Validate GWAS-SSF v1.1.0 files with GWAS Catalog's submission prechecks."""

import csv
import gzip
import re
from decimal import Decimal, InvalidOperation
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.schema.ssf import (
    SSF_EFFECT_FIELDS,
    SSF_PVALUE_FIELDS,
    SSF_VARIANT_ID_PATTERN,
    ssf_field_order,
)

_MAX_ERRORS = 10
_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_AUTOSOMES = set(range(1, 23))
_VALID_CHROMOSOMES = frozenset(str(chromosome) for chromosome in range(1, 26))
_OPTIONAL_PATTERNS = {
    "rsid": r"rs[0-9]+",
    "variant_id": SSF_VARIANT_ID_PATTERN,
    "ref_allele": r"EA|OA",
}
_OPTIONAL_NUMERIC = {
    "ci_upper": (-np.inf, np.inf),
    "ci_lower": (-np.inf, np.inf),
    "info": (0, 1),
    "n": (0, np.inf),
}


def validate_ssf_file(
    filename: Path,
    log: Log | None = None,
    minimum_rows: int = 100_000,
    pval_zero: bool = False,
    sample_size: int = 100_000,
    chunksize: int = 1_000_000,
) -> tuple[bool, str, list[str] | None]:
    """Check the header and every data row of a plain or gzipped GWAS-SSF file.

    Return the validity, a summary, and up to ten diagnostics with physical line
    numbers. `sample_size` sets the initial batch size. `chunksize` sets the
    subsequent batch size. A literal zero P value is allowed only by request.
    """
    filename = Path(filename)
    log = log if log is not None else Log()
    errors: list[tuple[int, str]] = []
    line_number = 1
    if not filename.name.endswith((".tsv", ".tsv.gz")):
        message = "Invalid file extension: expected .tsv or .tsv.gz"
        return False, message, [message]
    if minimum_rows < 0 or sample_size < 0 or chunksize < 1:
        message = "minimum_rows and sample_size must be nonnegative, and chunksize must be positive"
        return False, message, [message]

    open_file = gzip.open if filename.name.endswith(".gz") else open
    try:
        with open_file(filename, "rt", encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, delimiter="\t", strict=True)
            header = next(reader, [])
            message = _header_error(header)
            if message:
                return False, message, [f"Line 1: {message}"]

            effect_field, p_value_field = header[4], header[7]
            checked_fields = set(header[:8]) | _OPTIONAL_PATTERNS.keys() | _OPTIONAL_NUMERIC.keys()
            columns = [(i, name) for i, name in enumerate(header) if name in checked_fields]
            checked_header = [name for _, name in columns]
            data: dict[str, list[str]] = {name: [] for name in checked_header}
            data_lines: list[int] = []
            chromosomes: set[int] = set()
            total_rows = 0
            batch_size = min(sample_size or chunksize, chunksize)
            log.write("Checking GWAS-SSF header and data rows")

            while True:
                line_number = reader.line_num + 1
                row = next(reader, None)
                if row is not None:
                    total_rows += 1
                    if len(row) == len(header):
                        data_lines.append(line_number)
                        for index, name in columns:
                            data[name].append(row[index])
                    else:
                        errors.append((line_number, f"expected {len(header)} fields, found {len(row)}"))

                if len(data_lines) == batch_size or row is None or len(errors) >= _MAX_ERRORS:
                    if data_lines:
                        frame = pd.DataFrame(data, index=data_lines)
                        chromosomes.update(int(chromosome) for chromosome in frame["chromosome"].unique()
                                           if chromosome in _VALID_CHROMOSOMES)
                        errors.extend(_validate_dataframe(
                            frame, checked_header, effect_field, p_value_field, pval_zero, log
                        ))
                        del frame
                        for values in data.values():
                            values.clear()
                        data_lines.clear()
                        batch_size = chunksize
                    if row is None or len(errors) >= _MAX_ERRORS:
                        break
    except (OSError, EOFError, UnicodeError, csv.Error) as exc:
        return False, "Could not read GWAS-SSF data", [f"Line {line_number}: {exc}"]

    if errors:
        preview = [f"Line {line}: {reason}" for line, reason in sorted(errors)[:_MAX_ERRORS]]
        return False, "GWAS-SSF data validation failed", preview
    if total_rows < minimum_rows:
        message = f"The file has fewer than the minimum rows required: {total_rows} < {minimum_rows}"
        return False, message, [message]
    missing = sorted(_AUTOSOMES - chromosomes)
    if missing and chromosomes != {23}:
        message = f"Chromosome column missing autosomes: {missing}"
        return False, message, [message]
    return True, f"{total_rows} rows validated", None


def _header_error(header: list[str]) -> str | None:
    if any(not name.strip() for name in header) or len(set(header)) != len(header):
        return "Missing or duplicate column name"
    if len(header) < 8:
        return "Missing required columns: expected at least eight columns"
    if header[4] not in SSF_EFFECT_FIELDS or header[7] not in SSF_PVALUE_FIELDS:
        return "Invalid column order: column 5 must be an effect field and column 8 a significance field"
    required = ssf_field_order(header[4], header[7])
    if tuple(header[:8]) != required:
        return f"Invalid column order: expected {', '.join(required)}"
    return None


def _valid_significance(token: str, logarithmic: bool, pval_zero: bool) -> bool:
    if _NUMBER.fullmatch(token) is None:
        return False
    try:
        value = Decimal(token)
    except InvalidOperation:
        return False
    if logarithmic:
        return value >= 0
    return (0 <= value if pval_zero else 0 < value) and value <= 1


def _valid_number(series: pd.Series, minimum: float = -np.inf, maximum: float = np.inf) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce")
    return (np.isfinite(values) & values.between(minimum, maximum)).fillna(False)


def _validate_dataframe(
    df: pd.DataFrame,
    header: list[str],
    effect_field: str,
    p_value_field: str,
    pval_zero: bool,
    log: Log,
) -> list[tuple[int, str]]:
    """Return a bounded preview of invalid cells in a batch."""
    fields = {
        "chromosome": categorical_safe_str(df["chromosome"]).isin(_VALID_CHROMOSOMES),
        "base_pair_location": categorical_safe_str(df["base_pair_location"]).str.fullmatch(
            r"[0-9]*[1-9][0-9]*", na=False
        ),
        "effect_allele": categorical_safe_str(df["effect_allele"]).str.fullmatch(r"[ACGT]+", na=False),
        "other_allele": categorical_safe_str(df["other_allele"]).str.fullmatch(r"[ACGT]+", na=False),
        effect_field: _valid_number(df[effect_field], 0 if effect_field in {"odds_ratio", "hazard_ratio"} else -np.inf),
        "standard_error": (df["standard_error"].eq("#NA").fillna(False)
                           if effect_field == "z-score" else _valid_number(df["standard_error"])),
        "effect_allele_frequency": _valid_number(df["effect_allele_frequency"], 0, 1),
    }
    logarithmic = p_value_field == "neg_log_10_p_value"
    tokens = categorical_safe_str(df[p_value_field]).fillna("")
    fields[p_value_field] = tokens.map(lambda token: _valid_significance(token, logarithmic, pval_zero))

    for name, pattern in _OPTIONAL_PATTERNS.items():
        if name in header:
            values = categorical_safe_str(df[name]).fillna("#NA")
            fields[name] = values.eq("#NA") | values.str.fullmatch(pattern, na=False)
    for name, (minimum, maximum) in _OPTIONAL_NUMERIC.items():
        if name in header:
            values = df[name]
            fields[name] = values.isna() | values.eq("#NA") | _valid_number(values, minimum, maximum)

    return sorted(
        (line, f"invalid {field}")
        for field, valid in fields.items()
        for line in valid.index[~valid][:_MAX_ERRORS]
    )[:_MAX_ERRORS]
