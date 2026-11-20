"""Region-level genotype readers that share an ordered matrix contract."""

from __future__ import annotations

from itertools import chain
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.io.formats.contigs import open_variant_file
from gwaslab.io.formats.plink import _plink_indices, read_plink_genotypes, read_pvar_assembly_labels
from gwaslab.schema.chromosomes import contig_number, resolve_contig
from gwaslab.schema.genomic import GenomicMetadata, GenotypeBlock, MetadataSource, VariantTable
from gwaslab.schema.region import GenomicInterval


def _vcf_metadata(path, header, declarations, contigs):
    sources = []
    for index, record in enumerate(header.records):
        label = record.value if record.key in ("reference", "assembly") else (
            record.get("assembly") if record.key == "contig" else None
        )
        if label:
            sources.append(MetadataSource(f"{path} header {index}", build=str(label)))
    return GenomicMetadata.from_contigs(contigs, *declarations, *sources, contig_source=f"{path} RefSeq contigs")


def _variant_records(handle, interval, contig):
    if interval is None:
        return handle
    if contig is None or interval.start == interval.end:
        return ()
    if handle.index is not None:
        return handle.fetch(contig, interval.start, interval.end)
    return handle


def read_vcf_block(path, interval: GenomicInterval | None, *, declarations=(), sample_ids=None,
                   count_any_alt=False) -> GenotypeBlock:
    """Read VCF/BCF GT in source order, counting ALT1 and preserving all ALT labels."""
    path = Path(path)
    if not path.is_file():
        raise InputError(f"reference VCF not found: {path}")
    with open_variant_file(path) as handle:
        samples = list(handle.header.samples)
        if sample_ids is not None:
            requested = set(sample_ids)
            missing = requested.difference(samples)
            if missing:
                raise InputError(f"Unknown VCF samples: {', '.join(sorted(missing))}")
            samples = [sample for sample in samples if sample in requested]
            handle.subset_samples(samples)
        contigs = list(handle.header.contigs)
        records = ()
        if not contigs:
            first = next(handle, None)
            if first is not None:
                records = chain((first,), handle)
        metadata = _vcf_metadata(path, handle.header, declarations, contigs)
        build = metadata.build.code if metadata.build else None
        contig = resolve_contig(interval.contig, contigs, metadata.species, build) if contigs and interval is not None else None
        if contigs:
            records = _variant_records(handle, interval, contig)
        variants, values = _collect_vcf(records, interval, contig, metadata, samples, count_any_alt)
    return GenotypeBlock(VariantTable(variants, metadata), pd.DataFrame({"IID": samples}),
                         values, "observed_ploidy")


def _collect_vcf(records, interval, contig, metadata, samples, count_any_alt):
    rows, values = [], []
    build = metadata.build.code if metadata.build else None
    for record in records:
        if interval is not None and not interval.start <= record.start < interval.end:
            continue
        if interval is not None:
            record_contig = contig if contig is not None else resolve_contig(
                interval.contig, (record.contig,), metadata.species, build,
            )
            if record.contig != record_contig:
                continue
        alts = record.alts or ()
        if not alts:
            continue
        counted = ",".join(alts) if count_any_alt else alts[0]
        chrom = contig_number(record.contig, metadata.species, build) if metadata.species else None
        other = record.ref if count_any_alt or len(alts) == 1 else None
        rows.append((record.contig, chrom, record.pos, record.id, record.ref, alts, counted, other))
        values.append([_alt_count(record.samples[sample].get("GT"), count_any_alt) for sample in samples])
    if contig is None and interval is not None:
        matched = resolve_contig(interval.contig, (row[0] for row in rows), metadata.species, build)
        selected = [i for i, row in enumerate(rows) if row[0] == matched]
        rows = [rows[i] for i in selected]
        values = [values[i] for i in selected]
    variants = pd.DataFrame(rows, columns=["CONTIG", "CHR", "POS", "ID", "REF", "ALTS", "COUNTED_ALLELE", "OTHER_ALLELE"])
    return variants, np.asarray(values, dtype=np.float64).reshape(len(rows), len(samples))


def _alt_count(call, count_any_alt):
    if not call or None in call:
        return np.nan
    if count_any_alt:
        return sum(allele > 0 for allele in call)
    return call.count(1)


def plink_variant_table(files, variants, *, declarations=()) -> VariantTable:
    """Resolve ordered variant metadata from a PLINK sidecar without loading genotypes."""
    variants = variants.copy()
    variants["CONTIG"] = variants["CHR"].astype("string")
    sources = []
    if files.fmt == "pfile":
        sources = [
            MetadataSource(f"{files.variants} header {i}", build=label)
            for i, label in enumerate(read_pvar_assembly_labels(files.variants))
        ]
    metadata = GenomicMetadata.from_contigs(
        variants["CONTIG"].unique(), *declarations, *sources, contig_source=f"{files.variants} contigs",
    )
    build = metadata.build.code if metadata.build else None
    variants["CHR"] = [
        contig_number(value, metadata.species, build) if metadata.species else None
        for value in variants["CONTIG"]
    ]
    variants["ID"] = variants["SNPID"]
    if files.fmt == "bfile":
        variants["COUNTED_ALLELE"] = variants["EA"]
        variants["OTHER_ALLELE"] = variants["NEA"]
        variants["REF"] = pd.NA
        variants["ALTS"] = pd.NA
    else:
        variants["ALTS"] = variants["ALT"].map(lambda value: tuple(value.split(",")) if pd.notna(value) else ())
        variants["COUNTED_ALLELE"] = variants["ALTS"].str[0]
        variants["OTHER_ALLELE"] = variants["REF"].where(variants["ALTS"].str.len() == 1)
    return VariantTable(variants, metadata)


def read_plink_block(files, variants, samples, *, interval=None, declarations=(),
                     sample_indices=None, dosage=False) -> GenotypeBlock:
    """Read a region from a PLINK fileset using its existing ordered sidecar tables."""
    table = plink_variant_table(files, variants, declarations=declarations)
    variants, metadata = table.data, table.metadata
    indices = None
    if interval is not None:
        build = metadata.build.code if metadata.build else None
        contig = resolve_contig(interval.contig, variants["CONTIG"].unique(), metadata.species, build)
        select = (variants["CONTIG"] == contig) & (variants["POS"] > interval.start) & (variants["POS"] <= interval.end)
        indices = np.flatnonzero(select)
        variants = variants.iloc[indices]
    selector = _plink_indices(sample_indices, len(samples), "Sample")
    selected_samples = samples if selector is None else samples.iloc[selector]
    if variants.empty or selected_samples.empty:
        values = np.empty((len(variants), len(selected_samples)), dtype=float)
    else:
        values = read_plink_genotypes(files, sample_count=len(samples), variant_indices=indices,
                                      sample_indices=sample_indices, dosage=dosage).astype(np.float32)
        values[values == -9] = np.nan
    return GenotypeBlock(VariantTable(variants.reset_index(drop=True), metadata),
                         selected_samples.reset_index(drop=True), values, "diploid")
