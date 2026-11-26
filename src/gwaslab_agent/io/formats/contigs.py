"""Bounded contig discovery without importing genomic record readers."""

from __future__ import annotations

from itertools import islice
from pathlib import Path

from gwaslab_agent.common.extras import missing_extra
from gwaslab_agent.io.formats.compress import open_text
from gwaslab_agent.io.formats.chain import CHAIN_SUFFIXES, read_chain_sequence_names

VCF_BCF_SUFFIXES = (".vcf.gz", ".vcf.bgz", ".vcf.bgzf", ".bcf", ".vcf")
GTF_GFF_SUFFIXES = (".gtf.gz", ".gff.gz", ".gtf", ".gff")
FASTA_SUFFIXES = (".fa.gz", ".fasta.gz", ".fa.bgz", ".fasta.bgz", ".fa", ".fasta")
PLINK_SUFFIXES = (".bim", ".map", ".pvar", ".pvar.zst")
BED_SUFFIXES = (".bed", ".bed.gz", ".bed.bgz", ".bed.zst")


def open_variant_file(path):
    """Open a VCF/BCF handle using its optional backend."""
    try:
        from pysam import VariantFile
    except ImportError as exc:
        raise missing_extra("pysam") from exc
    return VariantFile(str(path))


def read_contigs(path, kind: str, *, limit: int | None = None, unique: bool = False) -> list[str]:
    """Read contig labels in source order from a header or bounded record sample."""
    if kind == "vcf":
        with open_variant_file(path) as vcf:
            return list(islice(vcf.header.contigs, limit))
    if kind == "fasta" and Path(f"{path}.fai").is_file():
        with open_text(f"{path}.fai") as index:
            return [line.split("\t", 1)[0] for line in islice(index, limit)]
    if kind == "chain":
        labels = [target for target, _ in read_chain_sequence_names(path, limit=limit)]
        return list(dict.fromkeys(labels)) if unique else labels
    with open_text(path) as stream:
        sampled = islice(_text_contigs(stream, kind), limit)
        return list(dict.fromkeys(sampled)) if unique else list(sampled)


def _text_contigs(stream, kind):
    for line in stream:
        fields = line.split()
        if not fields:
            continue
        if kind == "fasta":
            if line.startswith(">") and len(fields[0]) > 1:
                yield fields[0][1:]
        elif not fields[0].startswith("#") and fields[0] not in ("browser", "track"):
            yield fields[0]


def contig_format(path) -> str:
    """Return the format used to sample contigs from a path."""
    name = str(path).lower()
    for fmt, suffixes in (
        ("vcf", VCF_BCF_SUFFIXES), ("gtf", GTF_GFF_SUFFIXES),
        ("fasta", FASTA_SUFFIXES), ("chain", CHAIN_SUFFIXES),
        ("plink", PLINK_SUFFIXES), ("bed", BED_SUFFIXES),
    ):
        if name.endswith(suffixes):
            return fmt
    return "generic"
