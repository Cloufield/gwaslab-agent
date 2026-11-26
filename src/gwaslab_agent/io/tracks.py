"""Public readers and writers for genomic intervals, sequences and tracks."""

from dataclasses import dataclass
from pathlib import Path

from gwaslab_agent.io.files import require_input_file, stage_output
from gwaslab_agent.io.registry import resolve_format
from gwaslab_agent.schema.region import GenomicInterval


def read_intervals(path, *, format=None, **options):
    """Read BED or BEDPE with native zero-based half-open coordinates."""
    from gwaslab_agent.io.formats.bed import read_bed
    from gwaslab_agent.io.formats.bedpe import read_bedpe

    format = resolve_format(path, "intervals", format)
    reader = read_bed if format == "bed" else read_bedpe
    return reader(str(path), **options)


def read_annotation(path, *, format=None, **options):
    """Read GTF/GFF annotations in their native coordinate convention."""
    from gwaslab_agent.io.formats.gtf import read_gtf

    resolve_format(path, "annotations", format)
    return read_gtf(path if hasattr(path, "read") else str(path), **options)


@dataclass(frozen=True)
class SequenceDataset:
    """A FASTA source with streaming records."""

    path: Path

    def read(self):
        """Yield ordered FASTA title and sequence pairs."""
        from gwaslab_agent.io.formats.fasta import parse_fasta_simple
        from gwaslab_agent.io.formats.compress import open_text

        with open_text(self.path) as stream:
            yield from parse_fasta_simple(stream)


def open_sequence(path, *, format=None):
    """Open a FASTA source without loading its sequence data."""
    resolve_format(path, "sequences", format)
    require_input_file(path, "FASTA")
    return SequenceDataset(Path(path))


def write_sequence(path, records, *, format=None, wrap=60):
    """Write a FASTA file and publish after encoding succeeds."""
    from gwaslab_agent.io.formats.fasta import write_fasta

    resolve_format(path, "sequences", format, writing=True)
    with stage_output(path) as staged:
        write_fasta(records, str(staged), wrap=wrap)
    return Path(path)


@dataclass(frozen=True)
class TrackDataset:
    """An interval, annotation or indexed binary track."""

    path: Path
    format: str
    species: str = "homo sapiens"
    build: str | None = None

    def _mapper(self):
        from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper

        return ChromosomeMapper(species=self.species, build=self.build)

    def read(self, *, region=None, **options):
        """Read track records, or query a genomic interval."""
        from gwaslab_agent.io.formats.bigwig_bigbed import read_bigbed, read_bigwig

        interval = GenomicInterval.parse(region) if isinstance(region, str) else region
        from gwaslab_agent.schema.chromosomes import resolve_contig
        from gwaslab_agent.schema.build import resolve_build

        assembly = resolve_build(self.build, self.species)
        build_code = assembly.code if assembly else None

        if self.format == "bed":
            table = read_intervals(self.path, format="bed", **options)
            if interval is not None:
                label = resolve_contig(interval.contig, table["chrom"].astype("string").unique(), self.species, build_code)
                return table.loc[(table["chrom"].astype("string") == label) &
                                 (table["chromStart"] < interval.end) & (table["chromEnd"] > interval.start)]
            return table
        if self.format == "gtf":
            options.setdefault("species", self.species)
            table = read_annotation(self.path, format="gtf", **options)
            if interval is not None:
                label = resolve_contig(interval.contig, table["seqname"].astype("string").unique(), self.species, build_code)
                return table.loc[(table["seqname"] == label) &
                                 (table["start"] <= interval.end) & (table["end"] > interval.start)]
            return table
        reader = read_bigwig if self.format == "bigwig" else read_bigbed
        if interval is None:
            return reader(str(self.path), **options)
        return reader(str(self.path), chrom=interval.contig, start=interval.start, end=interval.end,
                      mapper=self._mapper(), **options)

    def intervals(self, *, region, **options):
        """Read stored binary intervals, or intersect a text track with a region."""
        if self.format != "bigwig":
            return self.read(region=region, **options)
        from gwaslab_agent.io.formats.bigwig_bigbed import read_bigwig_intervals

        interval = GenomicInterval.parse(region) if isinstance(region, str) else region
        return read_bigwig_intervals(str(self.path), interval.contig, interval.start, interval.end,
                                     mapper=self._mapper(), **options)

    def stats(self, *, region, **options):
        """Summarize signal over a bigWig region."""
        from gwaslab_agent.common.errors import UsageError
        from gwaslab_agent.io.formats.bigwig_bigbed import read_bigwig_stats

        if self.format != "bigwig":
            raise UsageError("Signal statistics require a bigWig track")
        interval = GenomicInterval.parse(region) if isinstance(region, str) else region
        return read_bigwig_stats(str(self.path), interval.contig, interval.start, interval.end,
                                     mapper=self._mapper(), **options)


def open_track(path, *, format=None, species="homo sapiens", build=None):
    """Open a BED, GTF, bigWig or bigBed track."""
    format = resolve_format(path, "tracks", format)
    require_input_file(path, "Track")
    return TrackDataset(Path(path), format, species, build)


def write_track(path, table, *, format=None, **options):
    """Write a binary track and publish after encoding succeeds."""
    from gwaslab_agent.io.formats.bigwig_bigbed import write_bigbed, write_bigwig

    format = resolve_format(path, "tracks", format, writing=True)
    writer = write_bigwig if format == "bigwig" else write_bigbed
    with stage_output(path) as staged:
        writer(str(staged), table, **options)
    return Path(path)
