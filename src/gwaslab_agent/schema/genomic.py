"""L0 contracts for genomic data passed between readers and callers."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.ancestry import PopulationLabel, population_label
from gwaslab_agent.schema.build import GenomeBuild, resolve_build
from gwaslab_agent.schema.chromosomes import refseq_build_codes, species_identity


@dataclass(frozen=True)
class MetadataSource:
    """Original genomic labels from a caller, file, or resource registration."""

    source: str
    species: str | None = None
    build: str | None = None
    population: str | None = None


@dataclass(frozen=True)
class GenomicMetadata:
    """Resolved coordinate context and its original declarations."""

    species: str | None
    build: GenomeBuild | None
    populations: tuple[tuple[str, PopulationLabel], ...]
    sources: tuple[MetadataSource, ...]

    @classmethod
    def resolve(cls, *sources: MetadataSource) -> GenomicMetadata:
        """Merge compatible declarations and report conflicting sources."""
        species_by_source = [(s.source, species_identity(s.species)) for s in sources if s.species]
        species = _unique_declaration("species", species_by_source)
        build_by_source = []
        if species is not None:
            for item in sources:
                build = resolve_build(item.build, species)
                if build is not None:
                    build_by_source.append((item.source, build))
        return cls(
            species, _unique_declaration("build", build_by_source),
            tuple((s.source, population_label(s.population)) for s in sources if s.population is not None),
            sources,
        )


    @classmethod
    def from_contigs(cls, contigs, *sources: MetadataSource, contig_source: str) -> GenomicMetadata:
        """Resolve declarations and any unambiguous versioned RefSeq evidence."""
        metadata = cls.resolve(*sources)
        if metadata.species is None:
            return metadata
        builds = refseq_build_codes(contigs, metadata.species)
        if builds is None:
            return metadata
        if not builds or (metadata.build and metadata.build.code not in builds):
            details = ", ".join(f"{item.source}={item.build}" for item in sources if item.build)
            raise InputError(f"Conflicting build evidence in {contig_source}" + (f": {details}" if details else ""))
        if len(builds) == 1:
            return cls.resolve(*sources, MetadataSource(contig_source, build=next(iter(builds))))
        return metadata


def _unique_declaration(field, declarations):
    values = {value for _, value in declarations}
    if len(values) > 1:
        details = ", ".join(f"{source}={getattr(value, 'assembly', value)}" for source, value in declarations)
        raise InputError(f"Conflicting {field} declarations: {details}")
    return next(iter(values), None)


@dataclass(frozen=True)
class VariantTable:
    """Ordered variant metadata with original contigs and one-based positions."""

    data: pd.DataFrame
    metadata: GenomicMetadata


@dataclass(frozen=True)
class GenotypeBlock:
    """Variant-by-sample counts or dosages, with NaN for missing values."""

    variants: VariantTable
    samples: pd.DataFrame
    values: np.ndarray
    dosage_scale: str

    def __post_init__(self) -> None:
        if self.values.shape != (len(self.variants.data), len(self.samples)):
            raise InputError("Genotype matrix dimensions disagree with variant and sample tables")


@dataclass(frozen=True)
class VariantCall:
    """Fields decoded for one sample at one variant."""

    gt: str | None = None
    ds: float | tuple[float | None, ...] | None = None
    gp: tuple[float | None, ...] | None = None
    alt1_dosage: float | None = None
    ploidy: int | None = None
    haplotype_probs: tuple[tuple[float, ...], ...] | None = None
    phase_set: int | str | None = None
    haplotype_dosages: tuple[float | None, ...] | None = None


@dataclass(frozen=True)
class VariantCallBlock:
    """Sample calls in variant-major order, aligned with the two metadata tables."""

    variants: VariantTable
    samples: pd.DataFrame
    calls: tuple[tuple[VariantCall, ...], ...]

    def __post_init__(self) -> None:
        if len(self.calls) != len(self.variants.data) or any(
            len(row) != len(self.samples) for row in self.calls
        ):
            raise InputError("Call dimensions disagree with variant and sample tables")
