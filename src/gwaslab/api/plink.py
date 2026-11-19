"""L4 API for individual-level PLINK genotype filesets."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from numbers import Integral, Real
from pathlib import Path
from typing import TYPE_CHECKING

from gwaslab.common.errors import UsageError
from gwaslab.common.log import Log
from gwaslab.io.formats.plink import (
    PlinkFiles,
    PlinkFormat,
    read_plink_genotypes,
    resolve_plink_files,
    write_plink_files,
)
from gwaslab.reference.tabular import read_bim, read_fam, read_psam, read_pvar

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd


@dataclass(frozen=True)
class PlinkDataset:
    """An on-disk PLINK binary fileset opened with :func:`read_plink`."""

    _files: PlinkFiles

    @property
    def prefix(self) -> Path:
        """Shared path prefix for the genotype, variant, and sample files."""
        return self._files.prefix

    @property
    def fmt(self) -> PlinkFormat:
        """Fileset format, ``bfile`` or ``pfile``."""
        return self._files.fmt

    @property
    def variants(self) -> pd.DataFrame:
        """Read variant metadata in genotype row order."""
        reader = read_bim if self.fmt == "bfile" else read_pvar
        return reader(str(self._files.variants))

    @property
    def samples(self) -> pd.DataFrame:
        """Read sample metadata in genotype column order."""
        reader = read_fam if self.fmt == "bfile" else read_psam
        return reader(str(self._files.samples))

    def read_genotypes(
        self,
        *,
        variant_indices: Sequence[int] | None = None,
        sample_indices: Sequence[int] | None = None,
        dosage: bool = False,
    ) -> np.ndarray:
        """Read a matrix of A1 (BED) or first ALT (PGEN) allele counts or dosages.

        Parameters
        ----------
        variant_indices, sample_indices : sequence of int, optional
            Zero-based row positions in the original variant and sample tables.
            Each selection must be in increasing order. Omit to read the entire axis.
        dosage : bool, default False
            Read stored dosages, falling back to hardcalls where only those exist.

        Returns
        -------
        numpy.ndarray
            A dense (variants, samples) matrix with -9 for missing values.
            Hardcalls are int8 counts. Dosages are float32 values on a 0–2 scale.

        Notes
        -----
        Requires the ``gwaslab[plink]`` extra. Values use pgenlib's diploid scale,
        including for haploid chromosomes. BED matrix reads support variant-major files.
        """
        return read_plink_genotypes(
            self._files, sample_count=len(self.samples), variant_indices=variant_indices,
            sample_indices=sample_indices, dosage=dosage,
        )

    def write(
        self,
        out: str | Path,
        *,
        fmt: PlinkFormat | None = None,
        keep: str | Path | None = None,
        remove: str | Path | None = None,
        extract: str | Path | None = None,
        exclude: str | Path | None = None,
        chrom: str | int | None = None,
        start: int | None = None,
        end: int | None = None,
        maf: float | None = None,
        geno: float | None = None,
        mind: float | None = None,
        snps_only: bool = False,
        biallelic: bool = False,
        threads: int = 1,
        plink2: str | Path = "plink2",
        verbose: bool = True,
    ) -> PlinkDataset:
        """Filter or convert this fileset and write it to a new prefix with PLINK 2.

        Parameters
        ----------
        out : str or Path
            Destination fileset prefix. Existing output files raise FileExistsError.
        fmt : {"bfile", "pfile"}, optional
            Format to write. Defaults to the input format. BED stores biallelic
            hardcalls and cannot preserve PGEN phase or dosage information.
        keep, remove : str or Path, optional
            PLINK 2 sample ID lists to keep or remove.
        extract, exclude : str or Path, optional
            PLINK 2 variant ID lists to keep or exclude.
        chrom : str or int, optional
            Chromosome to keep, using PLINK 2 chromosome codes.
        start, end : int, optional
            Inclusive base-pair bounds. Set ``chrom`` to one chromosome to use them.
        maf : float, optional
            Minimum non-major allele frequency (PLINK 2's default ``--maf`` mode).
        geno, mind : float, optional
            Maximum missing hardcall fraction per variant or sample, respectively.
        snps_only : bool, default False
            Keep only single-character alleles using ``--snps-only``.
        biallelic : bool, default False
            Exclude variants with more than two alleles using ``--max-alleles 2``.
        threads : int, default 1
            Number of threads for PLINK 2.
        plink2 : str or Path, default "plink2"
            PLINK 2 executable name or path.
        verbose : bool, default True
            Show the PLINK 2 run output in the GWASLab log.

        Returns
        -------
        PlinkDataset
            The written fileset, ready to read or use as a reference panel.
        """
        if not isinstance(threads, Integral) or isinstance(threads, bool) or threads < 1:
            raise UsageError("threads must be a positive integer.")
        filters = []
        for flag, value in (("--keep", keep), ("--remove", remove),
                            ("--extract", extract), ("--exclude", exclude)):
            if value is not None:
                filters.extend((flag, str(Path(value).expanduser().absolute())))

        if chrom is not None:
            chrom = str(chrom)
            if not chrom or chrom.startswith("-") or any(char.isspace() for char in chrom):
                raise UsageError("chrom must be a PLINK chromosome code.")
            filters.extend(("--chr", chrom))
        if start is not None or end is not None:
            if chrom is None:
                raise UsageError("Specify chrom with start or end.")
            for flag, bound in (("--from-bp", start), ("--to-bp", end)):
                if bound is not None:
                    if not isinstance(bound, Integral) or isinstance(bound, bool) or bound < 0:
                        raise UsageError(f"{flag} must be a nonnegative integer.")
                    filters.extend((flag, str(bound)))
            if start is not None and end is not None and start > end:
                raise UsageError("start must be less than or equal to end.")
            if extract is not None:
                filters.append("--force-intersect")

        for flag, value in (("--maf", maf), ("--geno", geno), ("--mind", mind)):
            if value is not None:
                if not isinstance(value, Real) or isinstance(value, bool) or not 0 <= value <= 1:
                    raise UsageError(f"{flag} must be between 0 and 1.")
                filters.extend((flag, str(float(value))))
        if snps_only:
            filters.append("--snps-only")
        if biallelic:
            filters.extend(("--max-alleles", "2"))

        files = write_plink_files(self._files, out=out, fmt=self.fmt if fmt is None else fmt,
                                  filters=filters, threads=threads, plink2=plink2,
                                  log=Log(verbose=verbose))
        return PlinkDataset(files)


def read_plink(path: str | Path, *, fmt: PlinkFormat | None = None) -> PlinkDataset:
    """Open a PLINK 1 BED or PLINK 2 PGEN fileset for reading and filtering.

    Parameters
    ----------
    path : str or Path
        Shared fileset prefix or ``.bed``/``.pgen`` genotype filename.
    fmt : {"bfile", "pfile"}, optional
        Select a format when both exist for the same prefix.

    Returns
    -------
    PlinkDataset
        A handle to the fileset. Metadata and genotype data are read on demand.
    """
    return PlinkDataset(resolve_plink_files(path, fmt=fmt))
