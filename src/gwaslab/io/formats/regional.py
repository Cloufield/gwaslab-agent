"""L1 loaders for the inputs of a regional plot: reference genotypes, genes, recombination map.

ARCHITECTURE.md §3 L3 viz rule 2: plots never read files. ``Sumstats.plot_region`` (L4)
calls these loaders (or the default resources in ``gwaslab.reference``, normalised by
:func:`gene_table` and :func:`recombination_table`) and hands the loaded data to
``gwaslab.viz.plots.region``.

- :func:`read_vcf_region` — genotypes of one region of a VCF/BCF (scikit-allel; tabix is
  used when installed, otherwise the file is scanned).
- :func:`read_gene_table` / :func:`gene_table` — gene and exon rows of a GTF in a region.
- :func:`read_recombination_map` / :func:`recombination_table` — recombination rate
  (cM/Mb) by position in a region.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from shutil import which
from typing import Optional, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.schema.chromosomes import get_number_to_chr

RegionTuple = Tuple[int, int, int]

#: Columns of :func:`gene_table`.
GENE_COLUMNS = ["name", "feature", "start", "end", "strand", "biotype"]
#: Columns of :func:`recombination_table`.
RECOMBINATION_COLUMNS = ["POS", "RATE"]


@dataclass
class RegionGenotypes:
    """Reference genotypes of the variants in one region.

    Attributes
    ----------
    pos : numpy.ndarray
        Positions (int64), one per variant.
    ref, alt : numpy.ndarray
        Reference and first alternative allele (str), one per variant.
    dosage : numpy.ndarray
        ``(n_variants, n_samples)`` float array of alternative-allele counts; NaN where a
        genotype call is missing.
    source : str
        File the genotypes were read from.
    """

    pos: np.ndarray
    ref: np.ndarray
    alt: np.ndarray
    dosage: np.ndarray
    source: str = ""

    def __len__(self) -> int:
        return len(self.pos)


def read_vcf_region(
    path: Union[str, Path],
    region: RegionTuple,
    *,
    species: Optional[str] = None,
    log: Optional[Log] = None,
) -> RegionGenotypes:
    """Read the genotypes of ``region`` from a VCF/BCF file.

    Parameters
    ----------
    path : str or Path
        Reference-panel VCF/BCF (bgzipped and indexed for a fast region query).
    region : tuple of int
        ``(chromosome number, start, end)``, 1-based inclusive.
    species : str, optional
        Species of the chromosome number; human by default.

    Returns
    -------
    RegionGenotypes
        Empty when the file has no variants in the region.

    Raises
    ------
    InputError
        When the file does not exist.
    """
    if log is None:
        log = Log()
    from allel import read_vcf

    from gwaslab.io.formats.vcf import auto_check_vcf_chr_dict

    path = str(path)
    if not Path(path).exists():
        raise InputError(f"reference VCF not found: {path}")
    chr_dict = auto_check_vcf_chr_dict(path, None, log, species=species)
    contig = chr_dict.get(region[0], str(region[0]))
    query = f"{contig}:{region[1]}-{region[2]}"
    log.write(f" -Reading reference genotypes {query} from {path}")
    raw = read_vcf(path, region=query, tabix=which("tabix"), alt_number=1,
                   fields=["variants/POS", "variants/REF", "variants/ALT", "calldata/GT"])
    if raw is None:
        log.write(" -No reference variants in the region")
        return RegionGenotypes(np.array([], dtype="int64"), np.array([], dtype=object),
                               np.array([], dtype=object), np.empty((0, 0)), path)
    gt = np.asarray(raw["calldata/GT"])
    missing = (gt < 0).any(axis=2)
    dosage = (gt > 0).sum(axis=2).astype("float64")
    dosage[missing] = np.nan
    out = RegionGenotypes(
        pos=np.asarray(raw["variants/POS"], dtype="int64"),
        ref=np.array([str(a) for a in raw["variants/REF"]], dtype=object),
        alt=np.array([str(a) for a in raw["variants/ALT"]], dtype=object),
        dosage=dosage,
        source=path,
    )
    log.write(f" -Reference variants in the region: {len(out)} ({dosage.shape[1]} samples)")
    return out


# --------------------------------------------------------------------------- genes

def gene_table(gtf: pd.DataFrame, region: RegionTuple, *, protein_coding_only: bool = False) -> pd.DataFrame:
    """Gene and exon rows of a loaded GTF table that overlap ``region``.

    Parameters
    ----------
    gtf : pandas.DataFrame
        Output of :func:`gwaslab.io.formats.gtf.read_gtf` (columns ``seqname``, ``feature``,
        ``start``, ``end``, ``strand``, ``gene_id``, optional ``gene_name``,
        ``gene_biotype``), already restricted to the region's chromosome.
    region : tuple of int
        ``(chromosome number, start, end)``.
    protein_coding_only : bool
        Keep only genes whose ``gene_biotype`` is ``protein_coding`` (when the column
        exists).

    Returns
    -------
    pandas.DataFrame
        Columns :data:`GENE_COLUMNS`; ``feature`` is ``gene`` or ``exon``; ``name`` is
        ``gene_name`` (``gene_id`` when there is no name).
    """
    if gtf is None or len(gtf) == 0:
        return pd.DataFrame(columns=GENE_COLUMNS)
    rows = gtf.loc[gtf["feature"].isin(["gene", "exon"])
                   & (gtf["start"] <= region[2]) & (gtf["end"] >= region[1])].copy()
    name = rows["gene_name"] if "gene_name" in rows.columns else pd.Series(pd.NA, index=rows.index)
    rows["name"] = name.where(name.notna() & (name.astype("string") != ""), rows.get("gene_id"))
    rows["biotype"] = rows["gene_biotype"] if "gene_biotype" in rows.columns else pd.NA
    rows = rows.loc[rows["name"].notna()]
    if protein_coding_only and "gene_biotype" in gtf.columns:
        coding = set(rows.loc[(rows["feature"] == "gene") & (rows["biotype"] == "protein_coding"), "name"])
        rows = rows.loc[rows["name"].isin(coding)]
    out = rows[GENE_COLUMNS].astype({"start": "int64", "end": "int64"})
    out["name"] = out["name"].astype("string")
    out["strand"] = out["strand"].astype("string")
    return out.sort_values(["start", "end"]).reset_index(drop=True)


def read_gene_table(
    path: Union[str, Path],
    region: RegionTuple,
    *,
    protein_coding_only: bool = False,
    species: Optional[str] = None,
    log: Optional[Log] = None,
) -> pd.DataFrame:
    """Read the genes of ``region`` (chromosome numbered as in ``species``, human by default) from a GTF file."""
    if log is None:
        log = Log()
    from gwaslab.io.formats.gtf import read_gtf

    if not Path(path).exists():
        raise InputError(f"GTF file not found: {path}")
    chrom = get_number_to_chr(species=species or "homo sapiens")[region[0]]
    log.write(f" -Reading genes on chromosome {chrom} from {path}")
    return gene_table(read_gtf(str(path), chrom=chrom, species=species), region, protein_coding_only=protein_coding_only)


# --------------------------------------------------------------------------- recombination

_RECOMBINATION_ALIASES = {"Position(bp)": "POS", "position": "POS", "pos": "POS", "POS": "POS",
                          "Rate(cM/Mb)": "RATE", "rate": "RATE", "COMBINED_rate(cM/Mb)": "RATE",
                          "RATE": "RATE"}


def recombination_table(table: pd.DataFrame, region: RegionTuple) -> pd.DataFrame:
    """Recombination rate in ``region`` from a loaded genetic map.

    Parameters
    ----------
    table : pandas.DataFrame
        One chromosome of a genetic map with ``Position(bp)`` and ``Rate(cM/Mb)`` columns
        (HapMap / 1000 Genomes format; ``POS``/``RATE`` are accepted too).
    region : tuple of int

    Returns
    -------
    pandas.DataFrame
        Columns ``POS`` (bp) and ``RATE`` (cM/Mb), sorted by position.
    """
    if table is None or len(table) == 0:
        return pd.DataFrame(columns=RECOMBINATION_COLUMNS)
    renamed = table.rename(columns={c: _RECOMBINATION_ALIASES[c] for c in table.columns
                                    if c in _RECOMBINATION_ALIASES})
    missing = [c for c in RECOMBINATION_COLUMNS if c not in renamed.columns]
    if missing:
        raise InputError(f"recombination map needs columns Position(bp) and Rate(cM/Mb); "
                         f"got {', '.join(map(str, table.columns))}")
    out = renamed.loc[(renamed["POS"] >= region[1]) & (renamed["POS"] <= region[2]), RECOMBINATION_COLUMNS]
    return out.astype({"POS": "int64", "RATE": "float64"}).sort_values("POS").reset_index(drop=True)


def read_recombination_map(path: Union[str, Path], region: RegionTuple,
                           *, log: Optional[Log] = None) -> pd.DataFrame:
    """Read a tab-separated genetic map of one chromosome (see :func:`recombination_table`)."""
    if log is None:
        log = Log()
    if not Path(path).exists():
        raise InputError(f"recombination map not found: {path}")
    log.write(f" -Reading recombination map from {path}")
    return recombination_table(pd.read_csv(path, sep="\t"), region)


__all__ = [
    "GENE_COLUMNS", "RECOMBINATION_COLUMNS", "RegionGenotypes", "gene_table", "read_gene_table",
    "read_recombination_map", "read_vcf_region", "recombination_table",
]
