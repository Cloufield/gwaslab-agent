"""Genomic metadata keeps source declarations and species-scoped identities."""

import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.build import resolve_build
from gwaslab_agent.schema.chromosomes import resolve_contig
from gwaslab_agent.schema.genomic import GenomicMetadata, MetadataSource
from gwaslab_agent.schema.region import GenomicInterval


def test_species_scoped_metadata_and_coordinates():
    metadata = GenomicMetadata.resolve(
        MetadataSource("caller", "arabidopsis", "TAIR9", "mixed"),
        MetadataSource("legacy field", "Arabidopsis thaliana", "99"),
    )
    assert metadata.species == "arabidopsis thaliana"
    assert metadata.build.assembly == "TAIR9"
    assert resolve_build("99", metadata.species) is None
    assert metadata.populations[0][1].kind == "mixed"
    assert resolve_contig("29", ["chrZ", "23"], "chicken") == "chrZ"
    assert resolve_contig("contig_1", ["contig_1"], None) == "contig_1"
    with pytest.raises(InputError, match="Ambiguous contig"):
        resolve_contig("CHR1", ["1", "chr1"], "human")
    assert GenomicInterval.from_inclusive("chr1", 1, 10) == GenomicInterval("chr1", 0, 10)
    assert GenomicInterval("chr1", 0, 1).as_inclusive() == ("chr1", 1, 1)


def test_refseq_evidence_must_agree_with_the_declared_build():
    declared = MetadataSource("caller", "human", "hg19")
    with pytest.raises(InputError, match="Conflicting build evidence.*header.*hg19"):
        GenomicMetadata.from_contigs(["NC_000001.11"], declared, contig_source="header")
    with pytest.raises(InputError, match="Conflicting build evidence"):
        GenomicMetadata.from_contigs(
            ["NC_000001.10", "NC_000001.11"], MetadataSource("caller", "human"), contig_source="header",
        )
