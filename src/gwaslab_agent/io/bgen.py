"""BGEN datasets with direct access to stored probabilities."""

from __future__ import annotations

import sys
from dataclasses import dataclass
from functools import cached_property
from math import comb
from pathlib import Path
from struct import unpack_from

import pandas as pd

from gwaslab_agent.common.errors import DependencyError, InputError
from gwaslab_agent.common.extras import missing_extra
from gwaslab_agent.io.formats.genotypes import region_indices, sample_indices_for_ids
from gwaslab_agent.io.formats.plink import _plink_indices
from gwaslab_agent.io.formats.plink_tables import read_bgen_sample
from gwaslab_agent.schema.chromosomes import contig_number
from gwaslab_agent.schema.genomic import (
    GenomicMetadata,
    MetadataSource,
    VariantCall,
    VariantCallBlock,
    VariantTable,
)
from gwaslab_agent.schema.region import GenomicInterval


@dataclass(frozen=True)
class BgenDataset:
    """A BGEN 1.2/1.3 file and its sample and variant metadata."""

    path: Path
    metadata_source: MetadataSource
    format = "bgen"

    def __post_init__(self) -> None:
        if not self.path.is_file():
            raise InputError(f"BGEN file not found: {self.path}")
        if sys.version_info < (3, 10):
            raise DependencyError("BGEN reads require Python 3.10 or later and gwaslab-agent[bgen]")
        if self._compression > 2:
            raise InputError(f"Invalid BGEN compression in {self.path}")

    @cached_property
    def _backend(self):
        try:
            from bgen_reader import read_bgen
        except ImportError as exc:
            raise missing_extra("bgen_reader") from exc

        return read_bgen(self.path, verbose=False)

    @cached_property
    def _compression(self) -> int:
        with self.path.open("rb") as stream:
            header = stream.read(8)
            header_size = int.from_bytes(header[4:8], "little")
            if header_size < 20:
                raise InputError(f"Invalid BGEN header in {self.path}")
            stream.seek(header_size)
            flags = stream.read(4)
        if len(flags) != 4:
            raise InputError(f"Incomplete BGEN header in {self.path}")
        layout = (flags[0] >> 2) & 15
        if layout != 2:
            raise InputError(f"BGEN reads require Layout 2 (BGEN 1.2/1.3): {self.path}")
        return flags[0] & 3

    @cached_property
    def _samples(self) -> pd.DataFrame:
        embedded = self._backend["samples"]
        sidecar = self.path.with_suffix(".sample")
        if not sidecar.is_file():
            return pd.DataFrame({"IID": embedded})
        samples = read_bgen_sample(str(sidecar))
        if len(samples) != len(embedded):
            raise InputError(f"Sample count in {sidecar} does not match {self.path}")
        if "IID" not in samples:
            raise InputError(f"No ID_2 sample ID column in {sidecar}")
        return samples

    @property
    def samples(self) -> pd.DataFrame:
        """Return Oxford sidecar IDs, embedded IDs, or generated positional IDs."""
        return self._samples.copy()

    @cached_property
    def _variant_metadata(self) -> pd.DataFrame:
        return self._backend["variants"].compute()

    @cached_property
    def _variant_table(self) -> VariantTable:
        raw = self._variant_metadata
        contigs = raw["chrom"].astype("string")
        metadata = GenomicMetadata.from_contigs(
            contigs.unique(), self.metadata_source, contig_source=f"{self.path} contigs",
        )
        build = metadata.build.code if metadata.build else None
        variants = pd.DataFrame({
            "CONTIG": contigs,
            "CHR": [contig_number(label, metadata.species, build) if metadata.species else None for label in contigs],
            "POS": raw["pos"],
            "ID": raw["id"],
            "RSID": raw["rsid"],
            "ALLELES": raw["allele_ids"].map(lambda labels: tuple(labels.split(","))),
        })
        return VariantTable(variants, metadata)

    @property
    def metadata(self) -> GenomicMetadata:
        """Resolve caller and contig build evidence."""
        return self._variant_table.metadata

    @property
    def variants(self) -> pd.DataFrame:
        """Return variant metadata, including alleles in BGEN file order."""
        return self._variant_table.data.copy()

    def read_calls(self, *, region=None, sample_ids=None, sample_indices=None) -> VariantCallBlock:
        """Read genotype or haplotype probabilities for the selected BGEN samples."""
        interval = GenomicInterval.parse(region) if isinstance(region, str) else region
        table = self._variant_table
        indices = region_indices(table, interval)
        variants = table.data if indices is None else table.data.iloc[indices]
        variant_indices = range(len(variants)) if indices is None else indices
        samples = self._samples
        selection = sample_indices_for_ids(samples, sample_ids, sample_indices, source="BGEN dataset")
        selector = _plink_indices(selection, len(samples), "Sample", allow_empty=True)
        sample_positions = range(len(samples)) if selector is None else selector
        selected_samples = samples if selector is None else samples.iloc[selector]
        if selected_samples.empty:
            calls = tuple(() for _ in range(len(variants)))
        elif self._compression == 0:
            offsets = self._variant_metadata["vaddr"].to_numpy()
            with self.path.open("rb") as stream:
                calls = tuple(
                    _read_uncompressed_calls(stream, offsets[index], len(samples), len(alleles), sample_positions)
                    for index, alleles in zip(variant_indices, variants["ALLELES"])
                )
        else:
            genotypes = self._backend["genotype"]
            calls = tuple(
                _bgen_calls(genotypes[index].compute(), len(alleles), sample_positions)
                for index, alleles in zip(variant_indices, variants["ALLELES"])
            )
        return VariantCallBlock(VariantTable(variants.reset_index(drop=True), table.metadata),
                                selected_samples.reset_index(drop=True), calls)


def _bgen_calls(genotype, allele_count, sample_positions):
    phased = genotype["phased"]
    calls = []
    for sample in sample_positions:
        ploidy = int(genotype["ploidy"][sample])
        if genotype["missing"][sample]:
            calls.append(VariantCall(ploidy=ploidy))
            continue
        probabilities = genotype["probs"][sample]
        distributions, width = _distribution_shape(ploidy, allele_count, phased)
        decoded = tuple(map(float, probabilities[:distributions * width]))
        calls.append(_probability_call(ploidy, allele_count, phased, decoded))
    return tuple(calls)


def _distribution_shape(ploidy, allele_count, phased):
    """Return the number of probability distributions and their width."""
    if phased:
        return ploidy, allele_count
    return 1, comb(ploidy + allele_count - 1, ploidy)


def _probability_call(ploidy, allele_count, phased, probabilities):
    if not phased:
        return VariantCall(ploidy=ploidy, gp=probabilities)
    haplotypes = tuple(
        probabilities[start:start + allele_count]
        for start in range(0, len(probabilities), allele_count)
    )
    return VariantCall(ploidy=ploidy, haplotype_probs=haplotypes)


def _read_uncompressed_calls(stream, offset, sample_count, allele_count, sample_positions):
    # cbgen 1.0.6 misreads the uncompressed Layout 2 length as a sample count.
    stream.seek(offset)
    size = int.from_bytes(stream.read(4), "little")
    block = stream.read(size)
    if len(block) != size or size < 10 + sample_count or unpack_from("<IH", block) != (sample_count, allele_count):
        raise InputError(f"Invalid BGEN probability block at offset {offset}")
    phased, bits = block[8 + sample_count:10 + sample_count]
    if phased not in (0, 1) or not 1 <= bits <= 32:
        raise InputError(f"Invalid BGEN phase or probability precision at offset {offset}")
    maximum = (1 << bits) - 1
    packed = memoryview(block)[10 + sample_count:]
    selected = iter(sample_positions)
    next_sample = next(selected, None)
    bit_offset = 0
    calls = []
    for index, flags in enumerate(block[8:8 + sample_count]):
        ploidy = flags & 63
        distributions, width = _distribution_shape(ploidy, allele_count, phased)
        end = bit_offset + bits * distributions * (width - 1)
        if end > len(packed) * 8:
            raise InputError(f"Incomplete BGEN probabilities at offset {offset}")
        if index == next_sample:
            call = VariantCall(ploidy=ploidy)
            if not flags & 128:
                probabilities = _unpack_probabilities(packed, bit_offset, bits, maximum, distributions, width)
                call = _probability_call(ploidy, allele_count, phased, probabilities)
            calls.append(call)
            next_sample = next(selected, None)
        bit_offset = end
    return tuple(calls)


def _unpack_probabilities(packed, offset, bits, maximum, distributions, width):
    probabilities = []
    for _ in range(distributions):
        total = 0
        for _ in range(width - 1):
            start = offset // 8
            end = (offset + bits + 7) // 8
            value = (int.from_bytes(packed[start:end], "little") >> (offset % 8)) & maximum
            probabilities.append(value / maximum)
            total += value
            offset += bits
        probabilities.append((maximum - total) / maximum)
    return tuple(probabilities)
