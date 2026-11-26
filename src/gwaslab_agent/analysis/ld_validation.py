"""Validate ordered, effect-allele coded inputs shared by LD-based fitters."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import issparse

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.matrix import read_matrix, write_matrix
from gwaslab_agent.io.formats.tabular import read_delimited, write_delimited

_VARIANTS = ["SNPID", "EA", "NEA"]
_DECLARATIONS = ("LD_STATISTIC", "LD_ALLELE_CODING", "SNPID_LIST")


@dataclass(frozen=True)
class LocusLD:
    """The original paths and checked, consistently ordered inputs."""

    sumstats: pd.DataFrame
    matrix: np.ndarray
    sumstats_path: Path
    matrix_path: Path

    def stage_for_r(self, directory: Path, stem: str) -> tuple[str, str]:
        """Write exactly the checked data in the formats used by R fitters."""
        stats_path = directory / f"{stem}.sumstats.tsv"
        ld_path = directory / f"{stem}.ld.tsv"
        write_delimited(self.sumstats, stats_path, index=False)
        write_matrix(ld_path, self.matrix)
        return str(stats_path), str(ld_path)


def validate_correlation(matrix, size: int, *, statistic: str = "r", fillldna: bool = False,
                         log=None, context: str = "LD matrix") -> np.ndarray:
    """Check the matrix and optionally fill paired missing off-diagonal entries."""
    if not size or matrix.shape != (size, size):
        raise InputError(f"LD matrix has shape {matrix.shape}, expected ({size}, {size}) with at least one SNP")
    missing = np.isnan(matrix)
    if fillldna and missing.any():
        if missing.diagonal().any():
            raise InputError("LD matrix has a missing diagonal entry")
        if not np.array_equal(missing, missing.T):
            raise InputError("LD matrix has a one-sided missing correlation")
        matrix = np.where(missing, 0, matrix)
    tolerance = 1e-5
    if (not np.isfinite(matrix).all() or np.max(matrix) > 1 + tolerance
            or np.min(matrix) < (-1 if statistic == "r" else 0) - tolerance):
        raise InputError(f"LD matrix contains non-finite or out-of-range {statistic} values")
    if not np.allclose(matrix, matrix.T, atol=tolerance, rtol=0):
        raise InputError("LD matrix is not symmetric")
    if not np.allclose(matrix.diagonal(), 1, atol=tolerance, rtol=0):
        raise InputError("LD matrix must have a unit diagonal")
    if log is not None and missing.any():
        log.warning(f"{context}: filled {int(missing.sum()) // 2} missing off-diagonal LD pair(s) with 0")
    return matrix


def read_ld_filelist(filelist: str | Path) -> pd.DataFrame:
    """Read the file-list schema, including its two historical locus column names."""
    try:
        table = read_delimited(filelist, dtype="string", keep_default_na=False)
    except (ValueError, OSError) as exc:
        raise InputError(f"Could not read LD file list {filelist}: {exc}") from exc
    locus_key = "LOCUS" if "LOCUS" in table else "SNPID"
    if missing := {locus_key, "LD_R_MATRIX", "LOCUS_SUMSTATS"}.difference(table.columns):
        raise InputError(f"File list is missing columns: {', '.join(sorted(missing))}")
    if table[locus_key].str.strip().eq("").any():
        raise InputError("File list contains an empty locus ID")
    if "LOCUS" not in table:
        table["LOCUS"] = table["SNPID"]
    if "SNPID" not in table:
        table["SNPID"] = table["LOCUS"]
    return table


def _input_path(value, filelist, *, allow_legacy_paths):
    if not value:
        raise InputError("Empty input path")
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    relative = Path(filelist).absolute().parent / path
    if allow_legacy_paths and not relative.is_file() and path.is_file():
        return path.absolute()
    return relative


def _read_sumstats(path):
    aliases = {"SNP": "SNPID", "Beta": "BETA", "Se": "SE"}
    stats = read_delimited(path, keep_default_na=False,
                           dtype=dict.fromkeys(("SNP", "SNPID", "EA", "NEA"), "string"))
    stats = stats.rename(columns={old: new for old, new in aliases.items() if new not in stats})
    if missing := set(_VARIANTS).difference(stats.columns):
        raise InputError(f"Summary statistics are missing columns: {', '.join(sorted(missing))}")
    ids = stats[_VARIANTS]
    if stats.empty or ids.isna().any().any() or ids.apply(lambda col: col.str.strip().eq("")).any().any():
        raise InputError("Summary statistics need nonempty variant IDs and alleles")
    if stats["SNPID"].duplicated().any():
        raise InputError("Summary statistics contain duplicate variant IDs")
    if stats["EA"].eq(stats["NEA"]).any():
        raise InputError("Effect and non-effect alleles must differ")
    return stats


def _check_order(stats, row, filelist, *, legacy, log, context):
    statistic, coding, order_file = (row.get(key, "").strip() for key in _DECLARATIONS)
    if statistic and statistic.lower() != "r":
        raise InputError(f"Fine-mapping requires signed r, got LD_STATISTIC={statistic}")
    if coding and coding.lower() != "ea":
        raise InputError(f"Fine-mapping requires LD coded to EA, got LD_ALLELE_CODING={coding}")
    missing = [key for key, value in zip(_DECLARATIONS, (statistic, coding, order_file)) if not value]
    if missing and legacy == "reject":
        raise InputError("LD_STATISTIC=r, LD_ALLELE_CODING=ea and SNPID_LIST are required. "
                         "Regenerate the file list or explicitly pass assume_aligned_ld=True for verified legacy LD")
    if order_file:
        path = _input_path(order_file, filelist, allow_legacy_paths=legacy != "reject")
        order = read_delimited(path, header=None, dtype="string", keep_default_na=False)
        if order.shape[1] != 1 or order.iloc[:, 0].tolist() != stats["SNPID"].tolist():
            raise InputError("LD variant order in SNPID_LIST disagrees with the summary statistics")
    if missing and legacy == "warn":
        log.warning(f"{context}: legacy LD input lacks {', '.join(missing)}. "
                    "Verify its signed correlations, allele coding and SNP order or regenerate the file list")


def read_locus_ld(row, filelist, *, fillldna=False, legacy="warn", log) -> LocusLD:
    """Read, align by recorded order and validate one study before fitting."""
    locus, study = row["LOCUS"], row.get("STUDY", "") or row.get("SUBSTUDY", "1")
    context = f"Locus {locus}, study {study}"
    try:
        stats_path = _input_path(row["LOCUS_SUMSTATS"], filelist, allow_legacy_paths=legacy != "reject")
        matrix_path = _input_path(row["LD_R_MATRIX"], filelist, allow_legacy_paths=legacy != "reject")
        stats = _read_sumstats(stats_path)
        _check_order(stats, row, filelist, legacy=legacy, log=log, context=context)
        matrix = read_matrix(matrix_path, delimiter="\t")
        if issparse(matrix):
            matrix = matrix.toarray()
        matrix = validate_correlation(matrix, len(stats), fillldna=fillldna, log=log, context=context)
    except (InputError, ValueError, OSError) as exc:
        raise InputError(f"{context}: {exc}") from exc
    return LocusLD(stats, matrix, stats_path, matrix_path)


def order_ld_studies(locus, rows, study_names, *, allow_study_labels=False):
    """Order one locus by input study, without guessing from row position."""
    expected = np.arange(1, len(study_names) + 1)
    if "SUBSTUDY" in rows:
        indices = pd.to_numeric(rows["SUBSTUDY"], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    elif allow_study_labels and "STUDY" in rows:
        labels = {name: i for i, name in enumerate(study_names, 1)}
        indices = rows["STUDY"].map(labels).to_numpy(dtype=float, na_value=np.nan)
    else:
        raise InputError(f"Locus {locus}: The file list requires SUBSTUDY numbering in input study order")
    if not np.array_equal(np.sort(indices), expected):
        raise InputError(f"Locus {locus}: Expected one row per input study, numbered 1 to {len(study_names)}")
    ordered = rows.iloc[np.argsort(indices)].reset_index(drop=True)
    if "STUDY" not in ordered:
        ordered["STUDY"] = study_names
    else:
        labels = ordered["STUDY"]
        if labels.isna().any() or labels.str.strip().eq("").any() or labels.duplicated().any():
            raise InputError(f"Locus {locus}: Expected distinct, nonempty STUDY labels within a locus")
        for index, (label, expected_label) in enumerate(zip(labels, study_names), 1):
            if label != expected_label:
                raise InputError(f"Locus {locus}: SUBSTUDY {index} has STUDY {label!r}, expected {expected_label!r}")
    return ordered


def check_shared_variants(first, other):
    """Check that multiple studies share an ordered, consistently coded variant axis."""
    if first["SNPID"].tolist() != other["SNPID"].tolist():
        raise InputError("Variant IDs or order differ from the first study")
    if not first[["EA", "NEA"]].equals(other[["EA", "NEA"]]):
        raise InputError("Effect or non-effect alleles differ from the first study")
    for key in ("CHR", "POS"):
        if key in first and key in other and not first[key].equals(other[key]):
            raise InputError(f"Variant {key} values differ from the first study")


def effect_vectors(stats, *, suffix="", dtype=float):
    """Return finite BETA and positive finite SE in the requested study's order."""
    names = [f"BETA{suffix}", f"SE{suffix}"]
    if not set(names).issubset(stats.columns):
        raise InputError(f"Summary statistics require {', '.join(names)}")
    beta, se = (pd.to_numeric(stats[key], errors="coerce").to_numpy(dtype=dtype) for key in names)
    if not np.isfinite(beta).all() or not np.isfinite(se).all() or (se <= 0).any():
        raise InputError("BETA must be finite and SE must be finite and positive")
    return beta, se


def iter_study_ld(locus, rows, filelist, *, sizes, fillldna, log, legacy="warn", dtype=float,
                  fallback_missing_sizes=False):
    """Yield checked LD, effects and sample size in input study order."""
    first = None
    for index, row in rows.iterrows():
        checked = read_locus_ld(row, filelist, legacy=legacy, fillldna=fillldna, log=log)
        stats = checked.sumstats
        try:
            beta, se = effect_vectors(stats, dtype=dtype)
            n = None if sizes is None else sizes[index]
            if n is None and (sizes is None or fallback_missing_sizes) and "N" in stats:
                n = pd.to_numeric(stats["N"], errors="coerce").mean()
            if n is None or not np.isfinite(n) or n <= 2:
                raise InputError("A finite sample size greater than 2 is required. Supply sample_sizes or an N column")
            if first is None:
                first = stats
            else:
                check_shared_variants(first, stats)
        except InputError as exc:
            label = row.get("STUDY", "") or (index + 1)
            raise InputError(f"Locus {locus}, study {label}: {exc}") from exc
        yield checked, beta, se, n
