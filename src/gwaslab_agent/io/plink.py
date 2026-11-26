"""Dataset handle for individual-level PLINK genotype filesets."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from numbers import Integral, Real
from pathlib import Path
from typing import TYPE_CHECKING

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.plink import (
    PlinkFiles,
    PlinkFormat,
    open_packed_bed_reader,
    open_plink_genotype_reader,
    pgen_may_have_dosages,
    read_plink_genotypes,
    write_plink_files,
)
from gwaslab_agent.io.formats.plink_tables import read_bim, read_fam, read_psam, read_pvar
from gwaslab_agent.schema.genomic import MetadataSource

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd
    from gwaslab_agent.schema.genomic import GenotypeBlock, VariantCallBlock, VariantTable


@dataclass(frozen=True)
class PlinkDataset:
    """An on-disk PLINK binary fileset opened with :func:`gwaslab_agent.io.open_genotypes`."""

    _files: PlinkFiles
    _source: MetadataSource

    @property
    def format(self) -> str:
        """Registered format name."""
        return "bed" if self._files.fmt == "bfile" else "pgen"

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
    def variant_table(self) -> VariantTable:
        """Read ordered variant data and resolve the fileset build declarations."""
        from gwaslab_agent.io.formats.genotypes import plink_variant_table

        return plink_variant_table(self._files, self.variants, declarations=(self._source,))

    @property
    def metadata(self):
        """Return the resolved species, build and population declarations."""
        return self.variant_table.metadata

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
        Requires the ``gwaslab-agent[plink]`` extra. Values use pgenlib's diploid scale,
        including for haploid chromosomes. BED matrix reads support variant-major files.
        """
        return read_plink_genotypes(
            self._files, sample_count=len(self.samples), variant_indices=variant_indices,
            sample_indices=sample_indices, dosage=dosage,
        )

    def open_genotype_reader(self, *, sample_indices=None, sample_count=None):
        """Open a reusable reader for successive hardcall batches in file order."""
        return open_plink_genotype_reader(self._files, sample_count=len(self.samples) if sample_count is None else sample_count,
                                          sample_indices=sample_indices)

    @property
    def may_have_dosages(self) -> bool:
        """Return whether the binary fileset may contain stored dosage tracks."""
        return self.fmt == "pfile" and pgen_may_have_dosages(self._files.genotypes)

    def open_packed_hardcalls(self, *, sample_indices=None, sample_count=None, variant_count=None):
        """Open packed BED calls for repeated indexed reads, with three uint64 words per 64 samples."""
        return open_packed_bed_reader(
            self._files,
            sample_count=len(self.samples) if sample_count is None else sample_count,
            variant_count=len(self.variants) if variant_count is None else variant_count,
            sample_indices=sample_indices,
        )

    def read(self, *, region=None, sample_ids=None, sample_indices=None, dosage=False) -> GenotypeBlock:
        """Read a region as a genotype block in file variant and sample order."""
        from gwaslab_agent.io.formats.genotypes import read_plink_block, sample_indices_for_ids
        from gwaslab_agent.schema.region import GenomicInterval

        interval = GenomicInterval.parse(region) if isinstance(region, str) else region
        samples = self.samples
        sample_indices = sample_indices_for_ids(samples, sample_ids, sample_indices, source="PLINK fileset")
        return read_plink_block(self._files, self.variants, samples, interval=interval,
                                declarations=(self._source,), sample_indices=sample_indices, dosage=dosage)

    def read_calls(self, *, region=None, sample_ids=None, sample_indices=None) -> VariantCallBlock:
        """Read BED hardcalls or PGEN hardcalls, phase and biallelic ALT1 dosages."""
        return next(self.iter_blocks(region=region, sample_ids=sample_ids, sample_indices=sample_indices,
                                     mode="calls", block_size=None))

    def iter_blocks(self, *, region=None, sample_ids=None, sample_indices=None, mode="counts", block_size=4096):
        """Yield successive count, dosage or sample-call blocks in file order."""
        from gwaslab_agent.io.formats.genotypes import iter_plink_blocks, sample_indices_for_ids
        from gwaslab_agent.schema.region import GenomicInterval

        interval = GenomicInterval.parse(region) if isinstance(region, str) else region
        samples = self.samples
        selection = sample_indices_for_ids(samples, sample_ids, sample_indices, source="PLINK fileset")
        return iter_plink_blocks(self._files, self.variant_table, samples, interval=interval,
                                 sample_indices=selection, mode=mode, block_size=block_size)

    def write(
        self,
        out: str | Path,
        *,
        format: str | None = None,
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
        log: Log | None = None,
        **legacy_options,
    ) -> PlinkDataset:
        """Filter or convert this fileset and write it to a new prefix with PLINK 2.

        Parameters
        ----------
        out : str or Path
            Destination fileset prefix. Existing output files raise FileExistsError.
        format : {"bed", "pgen"}, optional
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
        log : Log, optional
            Logger for PLINK 2 output. Defaults to a new logger. The older
            ``verbose`` keyword still controls the default logger.

        Returns
        -------
        PlinkDataset
            The written fileset, ready to read or use as a reference panel.
        """
        show_output = legacy_options.pop("verbose", True)
        if legacy_options:
            raise TypeError(f"write() got an unexpected keyword argument {next(iter(legacy_options))!r}")
        if log is None:
            log = Log(verbose=show_output)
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

        if format is not None and format not in ("bed", "pgen"):
            raise UsageError(f"Unsupported PLINK output format {format!r}")
        fmt = self.fmt if format is None else {"bed": "bfile", "pgen": "pfile"}[format]
        files = write_plink_files(self._files, out=out, fmt=fmt,
                                  filters=filters, threads=threads, plink2=plink2,
                                  log=log)
        return PlinkDataset(files, self._source)

