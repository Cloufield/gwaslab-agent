"""Typed entry points for VCF, BCF, BED, PGEN and BGEN datasets."""

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.io.formats.contigs import open_variant_file
from gwaslab_agent.io.formats.genotypes import (
    _vcf_metadata,
    iter_vcf_blocks,
    read_vcf_block,
    read_vcf_calls,
)
from gwaslab_agent.io.formats.plink import resolve_plink_files
from gwaslab_agent.io.plink import PlinkDataset
from gwaslab_agent.io.registry import resolve_format
from gwaslab_agent.schema.genomic import MetadataSource, VariantCallBlock
from gwaslab_agent.schema.region import GenomicInterval


@dataclass(frozen=True)
class VariantDataset:
    """A VCF/BCF reader that opens the file for each requested operation."""

    path: Path
    format: str
    metadata_source: MetadataSource

    @property
    def metadata(self):
        """Resolve build declarations directly from the file header."""
        with open_variant_file(self.path) as handle:
            return _vcf_metadata(self.path, handle.header, (self.metadata_source,), handle.header.contigs)

    @property
    def samples(self) -> pd.DataFrame:
        """Return sample IDs in file order."""
        with open_variant_file(self.path) as handle:
            return pd.DataFrame({"IID": list(handle.header.samples)})

    @property
    def variants(self) -> pd.DataFrame:
        """Read variant metadata without loading genotype values."""
        return self.variant_table.data

    @property
    def variant_table(self):
        """Read ordered variant data with its resolved genomic declarations."""
        return self.read(sample_ids=[]).variants

    def read(self, *, region=None, sample_ids=None, sample_indices=None, dosage=False):
        """Read ordered GT counts or ALT1 dosages with hardcall fallback."""
        return read_vcf_block(
            self.path, _interval(region), declarations=(self.metadata_source,),
            sample_ids=self._sample_ids(sample_ids, sample_indices, allow_empty=True), dosage=dosage,
        )

    def read_calls(self, *, region=None, sample_ids=None, sample_indices=None) -> VariantCallBlock:
        """Read sample GT strings, dosages and genotype probabilities from VCF/BCF."""
        return read_vcf_calls(
            self.path, _interval(region), declarations=(self.metadata_source,),
            sample_ids=self._sample_ids(sample_ids, sample_indices, allow_empty=True),
        )

    def iter_blocks(self, *, region=None, sample_ids=None, sample_indices=None, mode="counts", block_size=4096):
        """Yield successive count, dosage or sample-call blocks in file order."""
        return iter_vcf_blocks(self.path, _interval(region), declarations=(self.metadata_source,),
                               sample_ids=self._sample_ids(sample_ids, sample_indices, allow_empty=True),
                               mode=mode, block_size=block_size)

    def _sample_ids(self, sample_ids, sample_indices, *, allow_empty=False):
        if sample_ids is not None and sample_indices is not None:
            raise UsageError("Select samples by ID or by index")
        if sample_indices is not None:
            from gwaslab_agent.io.formats.plink import _plink_indices

            samples = self.samples
            indices = _plink_indices(sample_indices, len(samples), "Sample", allow_empty=allow_empty)
            sample_ids = samples.iloc[indices]["IID"].tolist()
        return sample_ids


def _interval(region):
    return GenomicInterval.parse(region) if isinstance(region, str) else region


def open_genotypes(path, *, format=None, species="homo sapiens", build=None, population=None):
    """Open a local genotype dataset and resolve its file format and sidecars."""
    path = Path(path)
    format = resolve_format(path, "genotypes", format)
    source = MetadataSource("caller", species, build, population)
    if format in ("vcf", "bcf"):
        from gwaslab_agent.io.files import require_input_file

        require_input_file(path, format.upper())
        # Check the file and its header now without reading genotype records.
        with open_variant_file(path):
            pass
        return VariantDataset(path, format, source)
    if format == "bgen":
        from gwaslab_agent.io.bgen import BgenDataset

        return BgenDataset(path, source)
    return PlinkDataset(resolve_plink_files(path, fmt="bfile" if format == "bed" else "pfile"), source)
