"""Region-level genotype readers that share an ordered matrix contract."""

from __future__ import annotations

import re
from functools import partial
from itertools import chain
from numbers import Integral
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io.formats.contigs import open_variant_file
from gwaslab_agent.io.formats.plink import (
    _plink_indices,
    open_plink_genotype_reader,
    read_plink_genotypes,
    read_pvar_assembly_labels,
)
from gwaslab_agent.schema.chromosomes import (
    contig_number,
    resolve_contig,
    species_identity,
)
from gwaslab_agent.schema.genomic import (
    GenomicMetadata,
    GenotypeBlock,
    MetadataSource,
    VariantCall,
    VariantCallBlock,
    VariantTable,
)
from gwaslab_agent.schema.region import GenomicInterval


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
                   count_any_alt=False, dosage=False) -> GenotypeBlock:
    """Read VCF/BCF GT in source order, counting ALT1 and preserving all ALT labels."""
    return next(iter_vcf_blocks(path, interval, declarations=declarations, sample_ids=sample_ids,
                                mode="dosage" if dosage else "counts", count_any_alt=count_any_alt))


def read_vcf_calls(path, interval: GenomicInterval | None, *, declarations=(), sample_ids=None) -> VariantCallBlock:
    """Read VCF/BCF GT, DS and GP in file order."""
    return next(iter_vcf_blocks(path, interval, declarations=declarations, sample_ids=sample_ids, mode="calls"))


def genotype_block_size(block_size, mode):
    if mode not in ("counts", "dosage", "calls"):
        raise UsageError("Genotype block mode must be 'counts', 'dosage' or 'calls'")
    if block_size is None:
        return None
    if isinstance(block_size, bool) or not isinstance(block_size, Integral) or block_size <= 0:
        raise UsageError("Genotype block size must be a positive integer")
    return int(block_size)


def iter_vcf_blocks(path, interval, *, declarations=(), sample_ids=None, mode="counts",
                    block_size=None, count_any_alt=False):
    block_size = genotype_block_size(block_size, mode)
    read_row = _vcf_calls if mode == "calls" else partial(_vcf_counts, dosage=mode == "dosage",
                                                            count_any_alt=count_any_alt)
    for variants, samples, values in iter_vcf_rows(path, interval, declarations, sample_ids, read_row,
                                                    count_any_alt=count_any_alt, block_size=block_size,
                                                    include_reference_records=mode == "calls"):
        if mode == "calls":
            yield VariantCallBlock(variants, samples, tuple(values))
        else:
            matrix = np.asarray(values, dtype=np.float64).reshape(len(variants.data), len(samples))
            yield GenotypeBlock(variants, samples, matrix, "observed_ploidy")


def iter_vcf_rows(path, interval, declarations, sample_ids, read_row, *, block_size=None,
                  count_any_alt=False, include_reference_records=False, accept=None):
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
        sample_table = pd.DataFrame({"IID": pd.Series(samples, dtype="string")})
        for variants, values in _collect_vcf(
            records, interval, contig, metadata, samples, read_row,
            count_any_alt, include_reference_records, block_size, accept,
        ):
            yield VariantTable(variants, metadata), sample_table, values


_VCF_COLUMNS = ["CONTIG", "CHR", "POS", "ID", "REF", "ALTS", "COUNTED_ALLELE", "OTHER_ALLELE"]


def _collect_vcf(records, interval, contig, metadata, samples, read_row,
                 count_any_alt, include_reference_records, block_size, accept):
    rows, values = [], []
    emitted = False
    # A headerless regional scan needs all matching contig labels to resolve aliases.
    deferred = contig is None and interval is not None
    build = metadata.build.code if metadata.build else None
    chrom_codes = {}
    source_index = -1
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
        source_index += 1
        counted = (",".join(alts) if count_any_alt else alts[0]) if alts else None
        if record.contig not in chrom_codes:
            chrom_codes[record.contig] = contig_number(record.contig, metadata.species, build) if metadata.species else None
        chrom = chrom_codes[record.contig]
        if accept is not None and not accept(source_index):
            continue
        other = record.ref if count_any_alt or len(alts) == 1 else None
        rows.append((record.contig, chrom, record.pos, record.id, record.ref, alts, counted, other))
        values.append(read_row(record, samples))
        if not deferred and block_size is not None and len(rows) == block_size:
            yield pd.DataFrame(rows, columns=_VCF_COLUMNS), values
            emitted = True
            rows, values = [], []
    if deferred:
        matched = resolve_contig(interval.contig, (row[0] for row in rows), metadata.species, build)
        selected = [i for i, row in enumerate(rows) if row[0] == matched]
        rows = [rows[i] for i in selected]
        values = [values[i] for i in selected]
    if rows or not emitted:
        step = block_size or max(1, len(rows))
        for start in range(0, max(1, len(rows)), step):
            yield pd.DataFrame(rows[start:start + step], columns=_VCF_COLUMNS), values[start:start + step]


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
        hds = _vcf_numeric_field(fields.get("HDS"))
        if hds is not None and not isinstance(hds, tuple):
            hds = (hds,)
        ploidy = len(re.split(r"[/|]", gt.lstrip("/|"))) if gt not in (None, ".") else None
        calls.append(VariantCall(gt=gt, ds=ds, gp=gp, ploidy=ploidy,
                                 phase_set=fields.get("PS"), haplotype_dosages=hds))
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


def _vcf_counts(record, samples, *, dosage, count_any_alt):
    values = []
    biallelic = len(record.alts or ()) == 1
    for sample in samples:
        fields = record.samples[sample]
        gt = fields.get("GT")
        ds = fields.get("DS") if dosage else None
        if isinstance(ds, tuple):
            ds = ds[0] if ds else None
        elif not biallelic:
            ds = None
        ploidy = len(gt) if gt and (len(gt) > 1 or gt[0] is not None) else None
        if ds is None or not np.isfinite(ds) or ds < 0 or (ploidy is not None and ds > ploidy):
            ds = _alt_count(gt, count_any_alt)
        values.append(ds)
    return values


def vcf_diploid_row(record, samples):
    """Return ALT1 counts and signed heterozygote phase for a biallelic GT record."""
    row = np.empty((2, len(samples)), dtype=np.int8)
    row[0] = -9
    row[1] = 0
    for i, sample in enumerate(samples):
        fields = record.samples[sample]
        gt = fields.get("GT")
        if not gt or all(allele is None for allele in gt):
            continue
        if len(gt) != 2 or None in gt or any(allele not in (0, 1) for allele in gt):
            return None
        row[0, i] = gt[0] + gt[1]
        if fields.phased:
            row[1, i] = gt[0] - gt[1]
    return row


# PLINK's human numeric codes that differ from GWASLab's: 25 is the pseudoautosomal XY region
# (no GWASLab number, so it stays a distinct unnumbered contig) and 26 is MT (GWASLab 25).
_PLINK_HUMAN_CODES = {"25": "XY", "26": "MT"}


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
    if metadata.species and species_identity(metadata.species) == species_identity("homo sapiens"):
        variants["CONTIG"] = variants["CONTIG"].replace(_PLINK_HUMAN_CODES)
    chrom_codes = {value: contig_number(value, metadata.species, build) if metadata.species else None
                   for value in variants["CONTIG"].dropna().unique()}
    variants["CHR"] = variants["CONTIG"].map(chrom_codes)
    variants["ID"] = variants["SNPID"]
    if files.fmt == "bfile":
        variants["COUNTED_ALLELE"] = variants["EA"]
        variants["OTHER_ALLELE"] = variants["NEA"]
        variants["REF"] = pd.NA
        variants["ALTS"] = pd.NA
    else:
        alt = variants["ALT"]
        multiallelic = alt.str.contains(",", regex=False, na=False)
        variants["ALTS"] = alt.map(lambda value: tuple(value.split(",")) if pd.notna(value) else ())
        counted = alt.copy()
        counted.loc[multiallelic] = variants.loc[multiallelic, "ALTS"].str[0]
        variants["COUNTED_ALLELE"] = counted
        variants["OTHER_ALLELE"] = variants["REF"].where(alt.notna() & ~multiallelic)
    return VariantTable(variants, metadata)


def read_plink_block(files, variants, samples, *, interval=None, declarations=(),
                     sample_indices=None, dosage=False) -> GenotypeBlock:
    """Read a region from a PLINK fileset using its existing ordered sidecar tables."""
    table = plink_variant_table(files, variants, declarations=declarations)
    indices = region_indices(table, interval)
    variants = table.data if indices is None else table.data.iloc[indices]
    selector = _plink_indices(sample_indices, len(samples), "Sample", allow_empty=True)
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


def iter_plink_blocks(files, table, samples, *, interval=None, sample_indices=None,
                      mode="counts", block_size=None):
    """Decode successive PLINK blocks through one handle and the same sidecar tables."""
    block_size = genotype_block_size(block_size, mode)
    indices = region_indices(table, interval)
    if indices is None:
        indices = np.arange(len(table.data), dtype=np.uint32)
    selector = _plink_indices(sample_indices, len(samples), "Sample", allow_empty=True)
    selected = (samples if selector is None else samples.iloc[selector]).reset_index(drop=True)
    step = block_size or max(1, len(indices))
    if not len(indices) or selected.empty:
        for start in range(0, max(1, len(indices)), step):
            rows = table.data.iloc[indices[start:start + step]].reset_index(drop=True)
            variants = VariantTable(rows, table.metadata)
            if mode == "calls":
                yield VariantCallBlock(variants, selected, ((),) * len(rows))
            else:
                yield GenotypeBlock(variants, selected, np.empty((len(rows), len(selected))), "diploid")
        return
    with open_plink_genotype_reader(files, sample_count=len(samples), sample_indices=selector) as reader:
        for start in range(0, len(indices), step):
            batch = indices[start:start + step]
            rows = table.data.iloc[batch].reset_index(drop=True)
            variants = VariantTable(rows, table.metadata)
            if mode == "calls":
                calls = _bed_calls(reader.read(batch)) if files.fmt == "bfile" else _pgen_calls(reader, batch, rows)
                yield VariantCallBlock(variants, selected, calls)
            else:
                values = reader.read(batch, dosage=mode == "dosage").astype(np.float32, copy=False)
                values[values == -9] = np.nan
                yield GenotypeBlock(variants, selected, values, "diploid")


def _bed_calls(counts):
    calls = (VariantCall(gt="0/0"), VariantCall(gt="0/1"), VariantCall(gt="1/1"))
    missing = VariantCall()
    return tuple(tuple(calls[count] if count >= 0 else missing for count in row) for row in counts)


def _pgen_calls(reader, indices, rows):
    alleles, phase = reader.allele_pairs(indices)
    biallelic = rows["ALTS"].str.len().to_numpy() == 1
    dosages = np.full(phase.shape, -9, dtype=np.float32)
    haplotypes = np.full(alleles.shape, -9, dtype=np.float32)
    if biallelic.any():
        dosages[biallelic] = reader.read(indices[biallelic], dosage=True)
        phased_dosages = reader.haplotype_dosages(indices[biallelic])
        if phased_dosages is not None:
            haplotypes[biallelic] = phased_dosages
    return tuple(tuple(_plink_call(pair, has_phase, dosage, hds)
                       for pair, has_phase, dosage, hds in zip(*row, strict=True))
                 for row in zip(alleles, phase, dosages, haplotypes, strict=True))


def _plink_call(pair, has_phase, dosage, hds):
    first, second = pair
    gt = None
    if first >= 0 and second >= 0:
        separator = "|" if has_phase and first != second else "/"
        gt = f"{first}{separator}{second}"
    return VariantCall(gt=gt, alt1_dosage=float(dosage) if dosage >= 0 else None,
                       haplotype_dosages=tuple(map(float, hds)) if hds[0] >= 0 else None)
