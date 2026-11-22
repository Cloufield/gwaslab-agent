"""Region-level genotype readers that share an ordered matrix contract."""

from __future__ import annotations

from itertools import chain
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError, UsageError
from gwaslab.io.formats.contigs import open_variant_file
from gwaslab.io.formats.plink import (
    _open_plink_genotypes,
    _plink_indices,
    read_plink_genotypes,
    read_pvar_assembly_labels,
)
from gwaslab.schema.chromosomes import contig_number, resolve_contig
from gwaslab.schema.genomic import (
    GenomicMetadata,
    GenotypeBlock,
    MetadataSource,
    VariantCall,
    VariantCallBlock,
    VariantTable,
)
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
    def counts(record, samples):
        return [_alt_count(record.samples[sample].get("GT"), count_any_alt) for sample in samples]

    variants, samples, values = _read_vcf(
        path, interval, declarations, sample_ids, counts, count_any_alt=count_any_alt,
    )
    matrix = np.asarray(values, dtype=np.float64).reshape(len(variants.data), len(samples))
    return GenotypeBlock(variants, samples, matrix, "observed_ploidy")


def read_vcf_calls(path, interval: GenomicInterval | None, *, declarations=(), sample_ids=None) -> VariantCallBlock:
    """Read VCF/BCF GT, DS and GP in file order."""
    variants, samples, calls = _read_vcf(
        path, interval, declarations, sample_ids, _vcf_calls, include_reference_records=True,
    )
    return VariantCallBlock(variants, samples, tuple(calls))


def _read_vcf(path, interval, declarations, sample_ids, read_row, *,
              count_any_alt=False, include_reference_records=False):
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
        variants, values = _collect_vcf(
            records, interval, contig, metadata, samples, read_row,
            count_any_alt, include_reference_records,
        )
    return VariantTable(variants, metadata), pd.DataFrame({"IID": samples}), values


def _collect_vcf(records, interval, contig, metadata, samples, read_row,
                 count_any_alt, include_reference_records):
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
        if not alts and not include_reference_records:
            continue
        counted = (",".join(alts) if count_any_alt else alts[0]) if alts else None
        chrom = contig_number(record.contig, metadata.species, build) if metadata.species else None
        other = record.ref if count_any_alt or len(alts) == 1 else None
        rows.append((record.contig, chrom, record.pos, record.id, record.ref, alts, counted, other))
        values.append(read_row(record, samples))
    if contig is None and interval is not None:
        matched = resolve_contig(interval.contig, (row[0] for row in rows), metadata.species, build)
        selected = [i for i, row in enumerate(rows) if row[0] == matched]
        rows = [rows[i] for i in selected]
        values = [values[i] for i in selected]
    variants = pd.DataFrame(rows, columns=["CONTIG", "CHR", "POS", "ID", "REF", "ALTS", "COUNTED_ALLELE", "OTHER_ALLELE"])
    return variants, values


def _vcf_calls(record, samples):
    if not samples:
        return ()
    # The backend's phased flag cannot represent mixed separators in polyploid GT.
    genotypes = (None,) * len(samples)
    if "GT" in record.format:
        fields = str(record).rstrip("\n").split("\t")
        gt_index = fields[8].split(":").index("GT")
        genotypes = [field.split(":")[gt_index] for field in fields[9:]]
    calls = []
    for sample, gt in zip(samples, genotypes):
        fields = record.samples[sample]
        ds = _vcf_numeric_field(fields.get("DS"))
        gp = _vcf_numeric_field(fields.get("GP"))
        if gp is not None and not isinstance(gp, tuple):
            gp = (gp,)
        calls.append(VariantCall(gt=gt, ds=ds, gp=gp))
    return tuple(calls)


def _vcf_numeric_field(value):
    if isinstance(value, tuple) and (not value or value == (None,)):
        return None
    return value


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
    indices = region_indices(table, interval)
    variants = table.data if indices is None else table.data.iloc[indices]
    selector = _plink_indices(sample_indices, len(samples), "Sample")
    selected_samples = samples if selector is None else samples.iloc[selector]
    if variants.empty or selected_samples.empty:
        values = np.empty((len(variants), len(selected_samples)), dtype=float)
    else:
        values = read_plink_genotypes(files, sample_count=len(samples), variant_indices=indices,
                                      sample_indices=sample_indices, dosage=dosage).astype(np.float32)
        values[values == -9] = np.nan
    return GenotypeBlock(VariantTable(variants.reset_index(drop=True), table.metadata),
                         selected_samples.reset_index(drop=True), values, "diploid")


def region_indices(table: VariantTable, interval: GenomicInterval | None) -> np.ndarray | None:
    """Return positions within an ordered variant table, or None for all positions."""
    if interval is None:
        return None
    variants, metadata = table.data, table.metadata
    build = metadata.build.code if metadata.build else None
    contig = resolve_contig(interval.contig, variants["CONTIG"].unique(), metadata.species, build)
    if contig is None:
        return np.empty(0, dtype=np.intp)
    selected = (variants["CONTIG"] == contig) & (variants["POS"] > interval.start) & (variants["POS"] <= interval.end)
    return np.flatnonzero(selected.to_numpy(dtype=bool, na_value=False))


def sample_indices_for_ids(samples, sample_ids, sample_indices, *, source):
    """Resolve sample IDs to unique row positions in file order."""
    if sample_ids is None:
        return sample_indices
    if sample_indices is not None:
        raise UsageError("Select samples by ID or by index")
    requested = set(sample_ids)
    found = samples["IID"].isin(requested)
    matched = samples.loc[found, "IID"]
    if requested != set(matched) or matched.duplicated().any():
        raise InputError(f"Sample IDs must identify unique samples present in the {source}")
    return np.flatnonzero(found).tolist()


def read_pgen_calls(files, table, samples, *, interval=None, sample_indices=None) -> VariantCallBlock:
    """Read ordered PGEN allele pairs, phase and available biallelic dosages."""
    indices = region_indices(table, interval)
    variants = table.data if indices is None else table.data.iloc[indices]
    selector = _plink_indices(sample_indices, len(samples), "Sample", allow_empty=True)
    selected_samples = samples if selector is None else samples.iloc[selector]
    calls = tuple(() for _ in range(len(variants))) if selected_samples.empty else ()
    if not variants.empty and not selected_samples.empty:
        variant_indices = range(len(variants)) if indices is None else indices
        with _open_plink_genotypes(files, len(samples), selector) as (reader, _):
            calls = tuple(_pgen_calls(reader, index, len(selected_samples), len(alts) == 1)
                          for index, alts in zip(variant_indices, variants["ALTS"]))
    return VariantCallBlock(VariantTable(variants.reset_index(drop=True), table.metadata),
                            selected_samples.reset_index(drop=True), calls)


def _pgen_calls(reader, index, sample_count, biallelic):
    alleles = np.empty(sample_count * 2, dtype=np.int32)
    phased = np.empty(sample_count, dtype=np.uint8)
    reader.read_alleles_and_phasepresent(index, alleles, phased)
    dosages = np.full(sample_count, -9, dtype=np.float32)
    if biallelic:
        reader.read_dosages(index, dosages)
    calls = []
    for (first, second), has_phase, dosage in zip(alleles.reshape(-1, 2), phased, dosages):
        gt = None
        if first >= 0 and second >= 0:
            separator = "|" if has_phase and first != second else "/"
            gt = f"{first}{separator}{second}"
        calls.append(VariantCall(gt=gt, alt1_dosage=float(dosage) if dosage >= 0 else None))
    return tuple(calls)
