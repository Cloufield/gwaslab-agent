"""Ordered LD sources for multi-study fine-mapping."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from shlex import split
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.sparse import diags, issparse, tril, triu

from gwaslab_agent.io.files import chr_path
from gwaslab_agent.analysis.ld_validation import validate_correlation
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io.formats.ld import VariantCorrelation
from gwaslab_agent.io.formats.matrix import read_matrix
from gwaslab_agent.io.genotypes import open_genotypes
from gwaslab_agent.io.ld import read_ld
from gwaslab_agent.ops.ld import _dosage_r, _load_ld_map, _load_ld_matrix
from gwaslab_agent.schema.chromosomes import contig_number

_COUNTED = "COUNTED_ALLELE"
_OTHER = "OTHER_ALLELE"


@dataclass(frozen=True)
class LDSource:
    """One study's ordered reference variants and its data source."""

    variants: pd.DataFrame
    kind: str
    prefix: Path | None = None
    compressed_pvar: bool = False
    genotypes: np.ndarray | None = None
    correlation: VariantCorrelation | None = None


def _contig_numbers(chrom: pd.Series, species, build, log, what) -> pd.Series:
    """GWASLab chromosome numbers (X, Y, MT = 23, 24, 25; numeric labels kept as written).

    Rows whose label is not a chromosome of the species get a missing CHR and can never
    match; their count is logged as a warning.
    """
    numbers = chrom.map(lambda label: contig_number(str(label), species, build))
    unknown = int(numbers.isna().sum())
    if unknown and log is not None:
        log.warning(f"{what}: {unknown} row(s) with an unrecognised CHR are left unmatched")
    return numbers


def _coded_variants(matrix: VariantCorrelation, *, species, build, log=None) -> pd.DataFrame:
    """Use the bundle's declared coding to resolve the counted allele of each row.

    CHR uses GWASLab numbering: 1-22, X/23, Y/24 and MT/M/25 (25 is MT, not PLINK's XY).
    """
    variants = matrix.variants.copy()
    coding = matrix.allele_coding
    if coding == "ea":
        used = ("EA", "NEA")
    elif coding == "ref":
        if "ALTS" in variants:
            variants["ALT"] = variants["ALTS"].map(
                lambda alleles: alleles[0] if hasattr(alleles, "__len__") and len(alleles) == 1 else None)
        used = ("REF", "ALT")
    elif coding in ("major", "alt") and {_COUNTED, _OTHER}.issubset(variants.columns):
        used = (_COUNTED, _OTHER)
    elif coding == "alt":
        used = ("ALT", "REF")
    else:
        raise InputError("LD bundle must declare ea, ref, alt or major allele coding and include the coded alleles")
    missing = {"CHR", "POS", *used} - set(variants.columns)
    if missing:
        raise InputError(f"LD bundle variant table is missing columns: {', '.join(sorted(missing))}")
    declared = matrix.metadata.build.code if matrix.metadata and matrix.metadata.build else None
    if declared and build not in (None, "99", declared):
        raise InputError(f"LD bundle build {declared} disagrees with sumstats build {build}")
    return variants.assign(CHR=_contig_numbers(variants["CHR"], species, declared or build, log, "LD bundle"),
                           **{_COUNTED: variants[used[0]], _OTHER: variants[used[1]]})


def open_precomputed(path, *, species, build, statistic, map_path=None, fmt="npz", map_columns=None,
                     map_options=None, square=False, add_transpose=False, log) -> LDSource:
    if map_path is None:
        matrix = read_ld(path, format="bundle")
        variants = _coded_variants(matrix, species=species, build=build, log=log)
    else:
        # The legacy API's map declares the ordered effect and non-effect alleles.
        variants = _load_ld_map(map_path, ld_map_rename_dic=map_columns, **(map_options or {}))
        variants = variants.rename(columns={"EA_bim": _COUNTED, "NEA_bim": _OTHER})
        variants["CHR"] = _contig_numbers(variants["CHR"], species, build, log, "LD map")
        values = _load_ld_matrix(path, fmt=fmt, if_square=square, log=log)
        if add_transpose:
            if issparse(values):
                upper, lower = triu(values, k=1).count_nonzero(), tril(values, k=-1).count_nonzero()
                diagonal = diags(values.diagonal())
            else:
                upper, lower = np.any(np.triu(values, k=1)), np.any(np.tril(values, k=-1))
                diagonal = np.diag(values.diagonal())
            if upper and lower:
                raise InputError("ld_if_add_T requires a matrix containing only one stored triangle")
            values = values + values.T - diagonal
        matrix = VariantCorrelation(values, variants, "r2" if square else statistic)
    if matrix.statistic == "r2" and statistic == "r":
        raise InputError("An r² LD matrix cannot be used as signed r")
    return LDSource(variants, "precomputed", correlation=matrix)


def open_panel(path, kind, *, region, species, build) -> LDSource:
    path = chr_path(path, region.contig)
    if kind == "vcf":
        dataset = open_genotypes(path, species=species, build=build)
        if dataset.format not in ("vcf", "bcf"):
            raise InputError(f"Expected a VCF or BCF LD reference: {path}")
        block = dataset.read(region=region)
        if block.samples.empty:
            raise InputError("VCF LD reference has no samples")
        return LDSource(block.variants.data, kind, genotypes=block.values)
    dataset = open_genotypes(path, format={"bfile": "bed", "pfile": "pgen"}[kind], species=species, build=build)
    variants = dataset.variant_table.data
    # The variant table numbers contigs the GWASLab way (X = 23); map the region label the same way.
    chromosome = contig_number(str(region.contig), species, build)
    if chromosome is None:
        raise InputError(f"Unrecognised chromosome for the LD reference region: {region.contig}")
    variants = variants.loc[(variants["POS"] > region.start) & (variants["POS"] <= region.end) &
                            (variants["CHR"] == chromosome).fillna(False)].reset_index(drop=True)
    if kind == "pfile":
        variants = variants.assign(**{_COUNTED: variants[_OTHER], _OTHER: variants[_COUNTED].where(
            variants["ALTS"].str.len() == 1)})
    return LDSource(variants, kind, prefix=dataset.prefix,
                    compressed_pvar=kind == "pfile" and not Path(f"{dataset.prefix}.pvar").is_file())


def _variant_keys(variants: pd.DataFrame, first: str, second: str) -> pd.MultiIndex:
    a, b = (variants[col].astype("string") for col in (first, second))
    chrom, pos = (pd.to_numeric(variants[col], errors="coerce").astype("Int64") for col in ("CHR", "POS"))
    return pd.MultiIndex.from_arrays([chrom, pos, a.where(a < b, b), b.where(a < b, a)])


def match_ld_reference(locus: pd.DataFrame, source: LDSource) -> np.ndarray:
    """Return reference indices, or -1, in the locus summary-statistics order."""
    variants = source.variants
    usable = (variants[[_COUNTED, _OTHER]].notna().all(axis=1) &
              variants[_COUNTED].ne(variants[_OTHER]))
    indices = np.flatnonzero(usable.to_numpy(dtype=bool, na_value=False))
    keys = _variant_keys(variants.iloc[indices], _COUNTED, _OTHER)
    queried = _variant_keys(locus, "EA", "NEA")
    overlaps = keys.isin(queried)
    keys, indices = keys[overlaps], indices[overlaps]
    if keys.has_duplicates:
        raise InputError(f"Duplicate reference variants at {keys[keys.duplicated()][0]}")
    return pd.Series(indices, index=keys).reindex(queried, fill_value=-1).to_numpy(dtype=int)


def _plink_matrix(source, selected, *, chromosome, statistic, plink, plink2, threads, memory,
                  extra_plink_option, log):
    ids = selected["ID"].astype("string")
    if ids.isna().any() or ids.duplicated().any() or ids.str.fullmatch(r"\S+").ne(True).any():
        raise InputError("Matched PLINK variants require unique, nonempty IDs without whitespace")
    extra = split(extra_plink_option)
    # These flags can change the counted allele without updating the input variant table.
    recodes = {"--a1-allele", "--a2-allele", "--reference-allele", "--update-ref-allele",
               "--ref-allele", "--alt1-allele", "--real-ref-alleles", "--maj-ref", "--ref-from-fa",
               "--flip", "--update-alleles", "--update-name", "--set-all-var-ids", "--set-missing-var-ids"}
    if any(flag.split("=")[0] in recodes for flag in extra):
        raise UsageError("Extra PLINK options must preserve variant IDs and allele coding")
    with TemporaryDirectory(prefix="gwaslab-ld-") as directory:
        prefix = Path(directory) / "ld"
        extract = Path(directory) / "variants.txt"
        extract.write_text("\n".join(ids) + "\n", encoding="utf-8")
        if source.kind == "bfile":
            command = [plink, "--bfile", str(source.prefix), "--keep-allele-order", "--write-snplist",
                       "--allow-no-sex", f"--{statistic}", "square", "gz"]
        else:
            command = [plink2, "--pfile", str(source.prefix)]
            if source.compressed_pvar:
                command.append("vzs")
            command.extend([f"--{statistic}-unphased", "square", "ref-based"])
        command.extend(["--chr", str(chromosome), "--extract", str(extract),
                        "--threads", str(threads), "--out", str(prefix)])
        if memory is not None:
            command.extend(["--memory", str(memory)])
        result = run_process([*command, *extra], check=True)
        log.write(result.output.rstrip())
        if source.kind == "pfile":
            suffix = "1" if statistic == "r" else "2"
            matrix = read_ld(f"{prefix}.unphased.vcor{suffix}", variants=selected, id_column="ID",
                             allele_coding="ref", format="plink2")
            values, order = matrix.values, pd.Index(matrix.variants["ID"])
        else:
            order = pd.Index(Path(f"{prefix}.snplist").read_text(encoding="utf-8").splitlines())
            values = read_matrix(f"{prefix}.ld.gz", size=len(order))
        if not order.is_unique or set(order) != set(ids):
            raise InputError("PLINK's LD variant list disagrees with the matched variant IDs")
        positions = order.get_indexer(ids)
        return values[np.ix_(positions, positions)], result.output


def aligned_matrix(source, indices, locus, *, chromosome, statistic, plink, plink2, threads,
                   memory, extra_plink_option, log, fillldna=False, context="LD matrix") -> tuple[np.ndarray, str]:
    """Get a matrix in locus order and make its counted alleles match the EA column."""
    selected = source.variants.iloc[indices]
    plink_log = ""
    if source.correlation is not None:
        values = source.correlation.subset(indices).values
        matrix = values.toarray() if issparse(values) else values
        if not np.issubdtype(matrix.dtype, np.floating):
            matrix = matrix.astype(float)
        if statistic == "r2" and source.correlation.statistic == "r":
            np.square(matrix, out=matrix)
    elif source.genotypes is not None:
        counts = source.genotypes[indices]
        counts = np.where(np.isfinite(counts), counts, -1).astype(np.int8)
        matrix = _dosage_r(counts, counts)
        if statistic == "r2":
            np.square(matrix, out=matrix)
    else:
        matrix, plink_log = _plink_matrix(
            source, selected, chromosome=chromosome, statistic=statistic, plink=plink, plink2=plink2,
            threads=threads, memory=memory, extra_plink_option=extra_plink_option, log=log,
        )
    matrix = validate_correlation(matrix, len(locus), statistic=statistic, fillldna=fillldna,
                                  log=log, context=context)
    if statistic == "r":
        flipped = selected[_COUNTED].to_numpy(dtype=str) != locus["EA"].to_numpy(dtype=str)
        matrix[flipped, :] *= -1
        matrix[:, flipped] *= -1
    return matrix, plink_log
