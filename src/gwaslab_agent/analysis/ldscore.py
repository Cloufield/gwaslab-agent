"""Compute LDSC LD scores from a PLINK reference panel.

The maths is in ``gwaslab_agent.algorithm.ld.ldscore``; this module selects samples, SNPs
and annotations, runs each chromosome and writes the LDSC ``--l2`` files.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.ld.ldscore import (
    LDSC_CHUNK_SIZE,
    M_5_50_MAF,
    hardcall_maf,
    ld_scores,
    ldsc_window_lefts,
    ldscore_snp_filter,
    standardize_hardcalls,
    window_lefts,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.files import chr_path, has_chr_placeholder
from gwaslab_agent.io.formats.ldscore import ldscore_prefix, write_ldscore_files
from gwaslab_agent.io.formats.plink import PlinkFormat, resolve_plink_files
from gwaslab_agent.io.formats.tabular import read_delimited
from gwaslab_agent.io.genotypes import open_genotypes

WindowMode = Literal["exact", "ldsc"]
Precision = Literal["double", "single"]
#: Chromosomes looked for when ``bfile`` contains ``@`` (those LDSC reads).
LDSC_CHROMOSOMES = tuple(str(c) for c in range(1, 23))


@dataclass(frozen=True)
class _Window:
    unit: Literal["cm", "kb", "snps"]
    size: float


def _window(window_cm, window_kb, window_snps) -> _Window:
    given = [(unit, value) for unit, value in (("cm", window_cm), ("kb", window_kb), ("snps", window_snps))
             if value is not None]
    if len(given) != 1:
        raise UsageError("Give exactly one of window_cm, window_kb or window_snps (LDSC usually uses window_cm=1).")
    unit, value = given[0]
    if not value >= 0:
        raise UsageError(f"window_{unit} must be non-negative.")
    return _Window(unit, float(value))


def _filesets(bfile: str) -> list[tuple[Optional[str], str]]:
    """``(chromosome or None, path)`` for each fileset; ``@`` is expanded to 1-22."""
    if not has_chr_placeholder(bfile):
        return [(None, bfile)]
    found = []
    for chrom in LDSC_CHROMOSOMES:
        path = chr_path(bfile, chrom)
        if any(Path(path + ext).is_file() for ext in (".bed", ".pgen")) or Path(path).is_file():
            found.append((chrom, path))
    if not found:
        raise InputError(f"No PLINK fileset found for any of chromosomes 1-22 at {bfile}")
    return found


def _id_list(path: str, label: str) -> pd.DataFrame:
    table = read_delimited(path, sep=r"\s+", header=None, dtype=str, comment=None)
    if table.empty:
        raise InputError(f"{label} file is empty: {path}")
    return table


def _isin(values, ids) -> np.ndarray:
    """Hash-based membership of string IDs (``np.isin`` compares object arrays pair by pair)."""
    return pd.Series(values, dtype="string").isin(pd.Series(ids, dtype="string")).to_numpy(dtype=bool)


def _sample_indices(samples: pd.DataFrame, keep: Optional[str], log: Log) -> Optional[np.ndarray]:
    if keep is None:
        return None
    ids = _id_list(keep, "keep")
    iid = samples["IID"].astype("string").to_numpy(dtype=object)
    if ids.shape[1] >= 2 and "FID" in samples.columns:
        wanted = set(zip(ids[0], ids[1]))
        mask = np.array([pair in wanted for pair in zip(samples["FID"].astype("string"), iid)])
    else:
        mask = _isin(iid, ids[0])
    if not mask.any():
        raise InputError(f"No sample in {keep} is in the reference panel.")
    log.write(f" -Kept {int(mask.sum())} of {len(mask)} samples listed in {keep}.")
    return np.flatnonzero(mask)


def _read_annot(path: str, snp_ids: np.ndarray, thin: bool) -> pd.DataFrame:
    """Read an LDSC ``.annot`` (or thin annotation) file aligned to ``snp_ids``."""
    found = next((c for c in (path, path + ".annot.gz", path + ".annot") if Path(c).is_file()), None)
    if found is None:
        raise InputError(f"Annotation file not found: {path}")
    table = read_delimited(found, sep=r"\s+")
    if thin:
        annot = table
    else:
        if "SNP" not in table.columns or len(table.columns) < 5:
            raise InputError(f"{found}: an .annot file has CHR, BP, SNP, CM and annotation columns "
                             "(use thin_annot=True for annotation columns only).")
        if len(table) != len(snp_ids) or np.any(table["SNP"].astype("string").to_numpy(dtype=object) != snp_ids):
            raise InputError(f"{found}: the .annot file must list the SNPs of the .bim file in the same order.")
        annot = table.iloc[:, 4:]
    if len(annot) != len(snp_ids):
        raise InputError(f"{found}: {len(annot)} annotation rows for {len(snp_ids)} panel SNPs.")
    try:
        return annot.astype(float)
    except ValueError as exc:
        raise InputError(f"{found}: annotation columns must be numeric ({exc})") from exc


def _coords(variants: pd.DataFrame, window: _Window, chrom: str) -> np.ndarray:
    if window.unit == "snps":
        coords = np.arange(len(variants), dtype=float)
    elif window.unit == "kb":
        coords = variants["POS"].to_numpy(dtype=float)  # base pairs, so edges compare exactly
    else:
        if "CM" not in variants.columns:
            raise InputError("window_cm needs genetic positions; the variant table has no CM column.",
                             hint_op="window_kb")
        coords = variants["CM"].to_numpy(dtype=float)
        if len(coords) > 1 and np.all(coords == coords[0]):
            raise InputError(f"Chromosome {chrom}: all CM positions are equal, so a cM window spans the "
                             "whole chromosome. Add a genetic map to the .bim file or use window_kb.")
    if np.any(np.diff(coords) < 0):
        raise InputError(f"Chromosome {chrom}: variants must be sorted by {'POS' if window.unit == 'kb' else 'CM'}.")
    return coords


def _one_chromosome(reader, rows, variants, chrom, *, annot, print_ids, window, window_mode, maf,
                    chunk_size, dtype, log):
    """LD scores of the panel rows ``rows`` (file order) of one chromosome."""
    counts = reader.count(rows) if len(rows) else np.empty((0, 4), dtype=np.uint32)
    passing = ldscore_snp_filter(counts, maf_min=0.0 if maf is None else maf)
    log.write(f" -Chromosome {chrom}: {int(passing.sum())} of {len(rows)} SNPs pass the filters; "
              f"{reader.sample_count} samples.")
    if not passing.any():
        raise InputError(f"Chromosome {chrom}: no SNPs remain after filtering.")
    rows, counts, kept = rows[passing], counts[passing], variants[passing].reset_index(drop=True)
    lefts = window_lefts(_coords(kept, window, chrom), window.size * 1000 if window.unit == "kb" else window.size)
    if window_mode == "ldsc":
        lefts = ldsc_window_lefts(lefts, LDSC_CHUNK_SIZE)
    if len(rows) > 1 and lefts[-1] == 0:
        log.warning(f"Chromosome {chrom}: the LD window spans the whole chromosome.")
    annot = None if annot is None else annot[passing]
    if annot is not None and not np.all(np.isfinite(annot)):
        raise InputError(f"Chromosome {chrom}: annotations must be finite numbers (found NaN or inf).")
    # Only the SNPs to report need LD scores; every SNP still contributes to them.
    targets = None if print_ids is None else _isin(kept["SNPID"], print_ids)
    if targets is not None and not targets.any():
        raise InputError(f"Chromosome {chrom}: no SNP to print passes the filters.")

    def read_block(start: int, stop: int) -> np.ndarray:
        return standardize_hardcalls(reader.read(rows[start:stop]), dtype=dtype)

    scores = ld_scores(read_block, lefts, annot, reader.sample_count, targets=targets, chunk_size=chunk_size,
                       dtype=dtype)
    return kept, scores, annot, hardcall_maf(counts), targets


def compute_ld_scores(
    bfile: str,
    *,
    fmt: Optional[PlinkFormat] = None,
    out: Optional[str] = None,
    window_cm: Optional[float] = None,
    window_kb: Optional[float] = None,
    window_snps: Optional[int] = None,
    window_mode: WindowMode = "exact",
    annot: Optional[str] = None,
    thin_annot: bool = False,
    extract: Optional[str] = None,
    keep: Optional[str] = None,
    maf: Optional[float] = None,
    print_snps: Optional[str] = None,
    chunk_size: int = 512,
    precision: Precision = "double",
    log: Log,
) -> pd.DataFrame:
    """Compute LD scores for each chromosome of a PLINK panel; see ``api.analysis.compute_ld_scores``."""
    win = _window(window_cm, window_kb, window_snps)
    if window_mode not in ("exact", "ldsc"):
        raise UsageError("window_mode must be 'exact' or 'ldsc'.")
    if precision not in ("double", "single"):
        raise UsageError("precision must be 'double' or 'single'.")
    if chunk_size < 1:
        raise UsageError("chunk_size must be positive.")
    dtype = np.float64 if precision == "double" else np.float32
    extract_ids = None if extract is None else _id_list(extract, "extract")[0].to_numpy()
    print_ids = None if print_snps is None else _id_list(print_snps, "print_snps")[0].to_numpy()
    log.write(f" -Computing LD scores ({window_mode} window of {win.size:g} {win.unit}).")
    log.write("  -Please cite LDSC: Bulik-Sullivan, B. K., et al. (2015). LD Score regression distinguishes "
              "confounding from polygenicity in genome-wide association studies. Nature Genetics, 47(3), 291-295.")
    per_chrom_annot = annot is not None and has_chr_placeholder(annot)
    results = []
    for _, path in _filesets(bfile):
        dataset = open_genotypes(resolve_plink_files(path, fmt=fmt).genotypes)
        variants_all = dataset.variants
        if "SNPID" not in variants_all.columns:
            raise InputError(f"{path}: the variant table has no ID column.")
        ids_all = variants_all["SNPID"].astype("string").to_numpy(dtype=object)
        # One annotation file for the whole fileset, or one per chromosome with ``@``.
        annot_all = None if annot is None or per_chrom_annot else _read_annot(annot, ids_all, thin_annot)
        chroms = variants_all["CHR"].astype("string").to_numpy(dtype=object)
        with dataset.open_genotype_reader(sample_indices=_sample_indices(dataset.samples, keep, log)) as reader:
            for chrom in pd.unique(chroms):
                rows = np.flatnonzero(chroms == chrom)
                if per_chrom_annot:
                    annot_table = _read_annot(chr_path(annot, chrom), ids_all[rows], thin_annot)
                else:
                    annot_table = None if annot_all is None else annot_all.iloc[rows]
                select = np.ones(len(rows), dtype=bool) if extract_ids is None else _isin(ids_all[rows], extract_ids)
                kept, scores, annot_kept, maf_kept, targets = _one_chromosome(
                    reader, rows[select], variants_all.iloc[rows[select]].reset_index(drop=True), chrom,
                    annot=None if annot_table is None else annot_table.to_numpy()[select], print_ids=print_ids, window=win,
                    window_mode=window_mode, maf=maf, chunk_size=chunk_size, dtype=dtype, log=log)
                # LDSC names a single annotation's column L2, as it does without annotations.
                many = annot_table is not None and annot_table.shape[1] > 1
                names = [f"{c}L2" for c in annot_table.columns] if many else ["L2"]
                table = pd.DataFrame({"CHR": kept["CHR"].astype("string").to_numpy(dtype=object),
                                      "SNP": kept["SNPID"].astype("string").to_numpy(dtype=object),
                                      "BP": kept["POS"].to_numpy()})
                table[names] = scores
                if annot_kept is None:
                    m, m_5_50 = [len(kept)], [int(np.sum(maf_kept > M_5_50_MAF))]
                else:
                    m, m_5_50 = annot_kept.sum(axis=0), annot_kept[maf_kept > M_5_50_MAF].sum(axis=0)
                if targets is not None:
                    table = table[targets].reset_index(drop=True)
                if out is not None:
                    paths = write_ldscore_files(table, m, m_5_50, ldscore_prefix(out, chrom))
                    log.write(f" -Wrote {len(table)} LD scores to {paths['ldscore']}")
                results.append(table)
    log.write(" -Finished computing LD scores.")
    return pd.concat(results, ignore_index=True)
