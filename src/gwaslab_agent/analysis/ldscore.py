"""Compute LDSC LD scores and their annotations from a PLINK reference panel.

The maths is in ``gwaslab_agent.algorithm.ld.ldscore`` and ``gwaslab_agent.algorithm.ld.annotation``;
this module selects samples, SNPs and annotations, runs each chromosome and writes the LDSC
``.annot`` and ``--l2`` files.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.ld.annotation import (
    cts_annotation,
    cts_bin_edges,
    cts_bin_index,
    interval_overlap_counts,
    widen_intervals,
)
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
from gwaslab_agent.io.formats.bed import read_bed
from gwaslab_agent.io.formats.ldscore import (
    annotation_prefix,
    ldscore_prefix,
    write_annot_file,
    write_ldcts_file,
    write_ldscore_files,
)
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
                    pq_exp, chunk_size, dtype, log):
    """LD scores of the panel rows ``rows`` (file order) of one chromosome.

    With ``pq_exp`` the annotation (all ones without one) is weighted by ``(p(1-p))^pq_exp``
    and the weighted annotation is returned, so ``.M`` sums the weights as LDSC does.
    """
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
    if pq_exp is not None:
        freq = hardcall_maf(counts)
        weight = np.power(freq * (1 - freq), pq_exp)[:, None]
        annot = weight if annot is None else annot * weight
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
    pq_exp: Optional[float] = None,
    ldcts: Optional[str] = None,
    control: Optional[str] = None,
    chunk_size: int = 512,
    precision: Precision = "double",
    log: Log,
) -> pd.DataFrame:
    """Compute LD scores for each chromosome of a PLINK panel; see ``api.analysis.compute_ld_scores``."""
    win = _window(window_cm, window_kb, window_snps)
    if ldcts is not None and (out is None or annot is None):
        raise UsageError("ldcts needs out (the LD score files it lists) and annot (one cell type per column).")
    if control is not None and ldcts is None:
        raise UsageError("control names the control annotation of an .ldcts file; give ldcts too.")
    if pq_exp is not None and not np.isfinite(pq_exp):
        raise UsageError("pq_exp must be a finite number.")
    # LDSC appends _S<exponent> to the column names of pq-weighted LD scores.
    suffix = "" if pq_exp is None else f"_S{float(pq_exp)}"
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
    annot_columns = None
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
                    window_mode=window_mode, maf=maf, pq_exp=pq_exp, chunk_size=chunk_size, dtype=dtype, log=log)
                columns = None if annot_table is None else [str(c) for c in annot_table.columns]
                if ldcts is not None:
                    _check_cts_columns(columns, control, annot_columns)
                annot_columns = columns
                # LDSC names a single annotation's column L2, as it does without annotations.
                many = columns is not None and len(columns) > 1
                names = [f"{c}L2{suffix}" for c in columns] if many else [f"L2{suffix}"]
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
                if out is not None and ldcts is None:
                    paths = write_ldscore_files(table, m, m_5_50, ldscore_prefix(out, chrom))
                    log.write(f" -Wrote {len(table)} LD scores to {paths['ldscore']}")
                elif out is not None:
                    # One file set per annotation, the layout an .ldcts file points to.
                    for k, column in enumerate(columns):
                        single = table[["CHR", "SNP", "BP"]].assign(**{f"L2{suffix}": table[names[k]].to_numpy()})
                        write_ldscore_files(single, [m[k]], [m_5_50[k]],
                                            ldscore_prefix(annotation_prefix(out, column), chrom))
                    log.write(f" -Wrote {len(table)} LD scores of chromosome {chrom} for {len(columns)} "
                              f"annotations, one file set each ({annotation_prefix(out, '<annotation>')}).")
                results.append(table)
    if ldcts is not None:
        control_prefix = [] if control is None else [annotation_prefix(out, control)]
        lines = [(name, [annotation_prefix(out, name)] + control_prefix) for name in annot_columns if name != control]
        log.write(f" -Wrote {len(lines)} cell types to {write_ldcts_file(lines, ldcts)}")
    log.write(" -Finished computing LD scores.")
    return pd.concat(results, ignore_index=True)


def _check_cts_columns(columns, control, previous):
    """Check annotation columns used as .ldcts cell types: same on every chromosome, names without spaces."""
    if previous is not None and columns != previous:
        raise InputError("Every chromosome's annotation file must have the same columns for ldcts.")
    if any(not c or re.search(r"[\s,]", c) for c in columns):
        raise InputError("Annotation names written to an .ldcts file may not contain spaces or commas.")
    if control is not None and control not in columns:
        raise UsageError(f"control {control!r} is not an annotation column ({', '.join(columns)}).")
    if control is not None and len(columns) < 2:
        raise UsageError("ldcts with a control needs at least one other annotation column.")


#: PLINK codes of the non-numeric chromosome names in BED and gene coordinate files.
_PLINK_CHROM = {"X": "23", "Y": "24", "XY": "25", "M": "26", "MT": "26"}


def _plink_chrom(values) -> np.ndarray:
    """Chromosome names as in a PLINK ``.bim``: ``chr`` prefix dropped, X/Y/XY/MT as 23-26."""
    names = pd.Series(values, dtype="string").str.replace(r"^chr", "", regex=True, flags=re.IGNORECASE)
    upper = names.str.upper()
    return upper.map(_PLINK_CHROM).fillna(names).astype("string").to_numpy(dtype=object)


def _file_stem(path: str) -> str:
    name = Path(path).name
    for ext in (".gz", ".bgz", ".zst", ".bed", ".txt", ".tsv", ".GeneSet", ".geneset"):
        name = name[:-len(ext)] if name.endswith(ext) and len(name) > len(ext) else name
    return name


def _intervals_by_chrom(chroms, starts, ends) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    table = pd.DataFrame({"CHR": _plink_chrom(chroms), "START": np.asarray(starts, dtype=np.int64),
                          "END": np.asarray(ends, dtype=np.int64)})
    return {str(c): (g["START"].to_numpy(), g["END"].to_numpy()) for c, g in table.groupby("CHR", sort=False)}


def _bed_intervals(path: str) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    bed = read_bed(path, usecols=[0, 1, 2], comment="#")
    if bed[["chromStart", "chromEnd"]].isna().any().any():
        raise InputError(f"{path}: BED start and end must be integers.")
    if (bed["chromStart"] > bed["chromEnd"]).any() or (bed["chromStart"] < 0).any():
        raise InputError(f"{path}: BED intervals need 0 <= start <= end.")
    return _intervals_by_chrom(bed["chrom"], bed["chromStart"], bed["chromEnd"])


def _gene_coordinates(path: str) -> pd.DataFrame:
    table = read_delimited(path, sep=r"\s+", dtype={"GENE": str, "CHR": str})
    missing = {"GENE", "CHR", "START", "END"} - set(table.columns)
    if missing:
        raise InputError(f"{path}: a gene coordinate file has columns GENE, CHR, START and END "
                         f"(missing {', '.join(sorted(missing))}).")
    if table[["START", "END"]].isna().any().any() or (table["START"] > table["END"]).any():
        raise InputError(f"{path}: START and END must be integers with START <= END.")
    return table


def _gene_set_intervals(path: str, coords: pd.DataFrame, window_bp: int, log: Log):
    genes = read_delimited(path, sep=r"\s+", header=None, usecols=[0], dtype=str, comment=None)[0]
    if genes.empty:
        raise InputError(f"Gene set file is empty: {path}")
    found = coords[coords["GENE"].isin(genes)]
    log.write(f" -{path}: {found['GENE'].nunique()} of {genes.nunique()} genes have coordinates.")
    if found.empty:
        raise InputError(f"No gene of {path} is in the gene coordinate file.")
    starts, ends = widen_intervals(found["START"], found["END"], window_bp)
    return _intervals_by_chrom(found["CHR"], starts, ends)


def _cts_values(path: str, chrom: Optional[str], ids: np.ndarray) -> np.ndarray:
    """Values of a continuous annotation file (SNP and value, comma- or space-separated) for ``ids``."""
    found = chr_path(path, chrom) if chrom is not None and has_chr_placeholder(path) else path
    if not Path(found).is_file():
        raise InputError(f"Continuous annotation file not found: {found}")
    table = read_delimited(found, sep=r"[\s,]+", header=None, usecols=[0, 1], names=["SNP", "VALUE"],
                           dtype={"SNP": str}, engine="python")
    if table["SNP"].duplicated().any():
        raise InputError(f"{found}: SNP IDs must be unique.")
    values = pd.Series(pd.to_numeric(table["VALUE"], errors="coerce").to_numpy(), index=table["SNP"])
    matched = values.reindex(pd.Index(ids, dtype=object))
    if matched.isna().any():
        raise InputError(f"{found}: {int(matched.isna().sum())} panel SNPs have no numeric value "
                         "(every SNP needs one to be binned).")
    return matched.to_numpy(dtype=float)


def make_ld_annotations(
    bfile: str,
    *,
    fmt: Optional[PlinkFormat] = None,
    out: Optional[str] = None,
    bed: Optional[list[str]] = None,
    gene_sets: Optional[list[str]] = None,
    gene_coord: Optional[str] = None,
    window_kb: float = 0.0,
    merge: bool = True,
    names: Optional[list[str]] = None,
    cts: Optional[list[str]] = None,
    cts_breaks: Optional[list[str]] = None,
    log: Log,
) -> pd.DataFrame:
    """Make LDSC annotations of a PLINK panel; see ``api.analysis.make_ld_annotations``."""
    bed, gene_sets, cts = list(bed or []), list(gene_sets or []), list(cts or [])
    if not (bed or gene_sets or cts):
        raise UsageError("Give bed, gene_sets or cts files to make annotations from.")
    if gene_sets and gene_coord is None:
        raise UsageError("gene_sets need gene_coord, a table of GENE, CHR, START and END.")
    if not window_kb >= 0:
        raise UsageError("window_kb must be non-negative.")
    if cts and (cts_breaks is None or len(cts_breaks) != len(cts)):
        raise UsageError("Give one list of breaks in cts_breaks for each cts file.")
    if cts_breaks is not None and not cts:
        raise UsageError("cts_breaks needs cts files.")
    try:
        breaks_list = [[float(b) for b in str(text).split(",") if b.strip()] for text in (cts_breaks or [])]
    except ValueError as exc:
        raise UsageError(f"cts_breaks must be comma-separated numbers, such as '0.05,0.1' ({exc}).") from exc
    labels = [_file_stem(p) for p in bed + gene_sets] if names is None else [str(n) for n in names]
    if len(labels) != len(bed) + len(gene_sets):
        raise UsageError(f"names has {len(labels)} entries for {len(bed) + len(gene_sets)} bed and gene set files.")
    window_bp = round(window_kb * 1000)
    sources = [_bed_intervals(p) for p in bed]
    if gene_sets:
        coords = _gene_coordinates(gene_coord)
        sources += [_gene_set_intervals(p, coords, window_bp, log) for p in gene_sets]

    panels = []  # (chromosome, variants) per chromosome of every fileset
    for _, path in _filesets(bfile):
        variants = open_genotypes(resolve_plink_files(path, fmt=fmt).genotypes).variants
        if "SNPID" not in variants.columns:
            raise InputError(f"{path}: the variant table has no ID column.")
        chroms = variants["CHR"].astype("string").to_numpy(dtype=object)
        panels += [(str(c), variants[chroms == c].reset_index(drop=True)) for c in pd.unique(chroms)]

    # Bin edges come from the whole panel, so every chromosome gets the same columns.
    cts_names = [_file_stem(p).replace("@", "").strip("._") or f"ANNOT{i}" for i, p in enumerate(cts)]
    cts_vals = [[_cts_values(p, chrom, v["SNPID"].astype("string").to_numpy(dtype=object)) for chrom, v in panels]
                for p in cts]
    cts_bins = []
    for name, values, breaks in zip(cts_names, cts_vals, breaks_list):
        try:
            cts_bins.append(cts_bin_edges(np.concatenate(values), breaks))
        except ValueError as exc:
            raise InputError(f"cts {name}: {exc}") from exc
    if cts:
        cells = [()]
        for name, (_, bin_labels) in zip(cts_names, cts_bins):
            cells = [c + (f"{name}_{b}",) for c in cells for b in bin_labels]
        labels += ["_".join(c) for c in cells]
    if len(set(labels)) != len(labels):
        raise UsageError(f"Annotation names must be unique: {', '.join(labels)}.")

    log.write(f" -Making {len(labels)} annotations for {sum(len(v) for _, v in panels)} panel SNPs.")
    results = []
    for i, (chrom, variants) in enumerate(panels):
        pos = variants["POS"].to_numpy(dtype=np.int64)
        columns = []
        for intervals in sources:
            starts, ends = intervals.get(chrom, (np.empty(0, np.int64), np.empty(0, np.int64)))
            counts = interval_overlap_counts(pos, starts, ends)
            columns.append(counts if not merge else (counts > 0).astype(np.int64))
        if cts:
            index = [cts_bin_index(vals[i], edges) for vals, (edges, _) in zip(cts_vals, cts_bins)]
            onehot = cts_annotation(index, [len(edges) - 1 for edges, _ in cts_bins])
            columns += list(onehot.T)
        table = pd.DataFrame({"CHR": variants["CHR"].astype("string").to_numpy(dtype=object),
                              "BP": pos,
                              "SNP": variants["SNPID"].astype("string").to_numpy(dtype=object),
                              "CM": variants["CM"].to_numpy(dtype=float) if "CM" in variants.columns else 0.0})
        table[labels] = np.column_stack(columns) if columns else np.empty((len(table), 0), dtype=np.int64)
        log.write(f" -Chromosome {chrom}: " + ", ".join(
            f"{name} {int(np.count_nonzero(table[name]))}" for name in labels[:5])
            + (" ..." if len(labels) > 5 else "") + " SNPs annotated.")
        if out is not None:
            log.write(f" -Wrote {write_annot_file(table, ldscore_prefix(out, chrom))}")
        results.append(table)
    log.write(" -Finished making annotations.")
    return pd.concat(results, ignore_index=True)
