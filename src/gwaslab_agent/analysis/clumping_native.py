"""Coordinate, panel and report adapters for built-in LD clumping."""

import math
from collections import defaultdict
from contextlib import ExitStack
from numbers import Integral
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import pandas as pd
import polars as pl

from gwaslab_agent.io.files import chr_path, has_chr_placeholder
from gwaslab_agent.common.errors import DependencyError, InputError, UsageError
from gwaslab_agent.io.formats.genotypes import iter_vcf_rows, vcf_diploid_row
from gwaslab_agent.io.genotypes import open_genotypes
from gwaslab_agent.schema.chromosomes import Chromosomes, contig_number

_BINS = np.array([0.0001, 0.001, 0.01, 0.05])
_BIN_NAMES = ("NONSIG", "S0.05", "S0.01", "S0.001", "S0.0001")


def _clump_parameters(p1, p2, r2, kb, threads, memory):
    if not all(math.isfinite(value) and 0 < value <= 1 for value in (p1, p2)):
        raise UsageError("Clumping p1 and p2 must be in (0, 1]")
    if not math.isfinite(r2) or not 0 <= r2 < 1:
        raise UsageError("Clumping r2 must be in [0, 1)")
    if not math.isfinite(kb) or not 0 < kb <= 4_294_967:
        raise UsageError("Clumping window must be positive and fit in 32-bit base-pair coordinates")
    if isinstance(threads, bool) or not isinstance(threads, Integral) or threads < 1:
        raise UsageError("Clumping threads must be a positive integer")
    if memory is not None and (isinstance(memory, bool) or not isinstance(memory, Integral) or memory < 1):
        raise UsageError("Clumping memory must be a positive number of MiB")
    return math.ceil(kb * 1000) - 1, (512 if memory is None else memory) * (1 << 20)


def _associations(sumstats, p, scaled, p1, radius, species, build):
    columns = ["CHR", "POS", "SNPID", p]
    if {"EA", "NEA"}.issubset(sumstats.columns):
        columns += ["EA", "NEA"]
    missing = set(columns).difference(sumstats.columns)
    if missing:
        raise InputError(f"Clumping requires columns {', '.join(sorted(missing))}")
    score = pd.to_numeric(sumstats[p], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    valid = (score >= 0) & (True if scaled else score <= 1)
    rows = np.flatnonzero(valid)
    stats = sumstats[[col for col in columns if col != p]].iloc[rows].reset_index(drop=True)
    chroms = {value: contig_number(str(value), species, build) for value in stats.CHR.dropna().unique()}
    stats["CHR"] = stats.CHR.map(chroms).astype("Int64")
    stats["POS"] = pd.to_numeric(stats.POS, errors="coerce").astype("Int64")
    stats["study_row"] = rows
    stats["reported_p"] = score[rows]
    if scaled:
        stats["score"] = score[rows]
    else:
        with np.errstate(divide="ignore"):
            stats["score"] = -np.log10(score[rows])
    usable = stats.CHR.notna() & stats.POS.between(1, np.iinfo(np.uint32).max)
    stats = stats.loc[usable].reset_index(drop=True)
    index_candidate = stats.score.to_numpy() >= -np.log10(p1)
    if index_candidate.all():
        return stats
    # Variants outside every possible lead window cannot affect membership or bins.
    within_window = np.zeros(len(stats), dtype=bool)
    positions = stats.POS.to_numpy(dtype=np.int64)
    for chrom_rows in stats.groupby("CHR", sort=False).indices.values():
        pos = positions[chrom_rows]
        candidate_pos = np.sort(pos[index_candidate[chrom_rows]])
        if len(candidate_pos):
            next_candidate = np.searchsorted(candidate_pos, pos - radius)
            within_window[chrom_rows] = (next_candidate < len(candidate_pos)) & (
                candidate_pos[np.minimum(next_candidate, len(candidate_pos) - 1)] <= pos + radius
            )
    return stats.loc[within_window].reset_index(drop=True)


def _normalized_keys(table, alleles):
    if not alleles:
        return table
    return table.with_columns(pl.col("EA", "NEA").cast(pl.String).str.to_uppercase()).with_columns(
        pl.min_horizontal("EA", "NEA").alias("first"), pl.max_horizontal("EA", "NEA").alias("second"),
    ).filter(pl.col("EA").is_not_null() & pl.col("NEA").is_not_null())


def _match_clump_rows(associations, reference, *, genotype_format):
    alleles = "EA" in associations
    keys = ["CHR", "POS", "first", "second"] if alleles else ["CHR", "POS"]
    ref = reference[["CHR", "POS"]].assign(reference_row=np.arange(len(reference), dtype=np.int64),
                                           reference_id=reference.ID.astype("string"))
    ref["CHR"] = ref.CHR.astype("Int64")
    ref["POS"] = ref.POS.astype("Int64")
    query = _normalized_keys(pl.from_pandas(associations), alleles)
    if genotype_format == "bed":
        ref = ref.assign(EA=reference.COUNTED_ALLELE, NEA=reference.OTHER_ALLELE, multiallelic=False)
    else:
        ref = ref.assign(EA=reference.COUNTED_ALLELE, NEA=reference.REF, multiallelic=False)
        unpaired = reference.loc[reference.OTHER_ALLELE.isna(), "ALTS"]
        multi = unpaired.index[unpaired.str.len().gt(1)]
        if len(multi):
            expanded = ref.loc[multi].assign(EA=reference.loc[multi, "ALTS"], multiallelic=True).explode("EA")
            ref = pd.concat([ref.drop(index=multi), expanded]).sort_index(kind="stable")
    fields = ["reference_row", "multiallelic"]
    candidates = _normalized_keys(pl.from_pandas(ref), alleles).select(*keys, "reference_id", *fields)
    if alleles:
        query = query.drop("EA", "NEA")
    matched = query.join(candidates.select(*keys, *fields).unique(
        subset=keys, keep="first", maintain_order=True), on=keys, how="inner", maintain_order="left")
    # Distinct IDs can label the same allele pair and position. Resolve those
    # ties with the study ID when it exists in the reference.
    ambiguous = candidates.filter(pl.struct(keys).is_duplicated())
    if not ambiguous.is_empty():
        exact_keys = [*keys, "SNPID"]
        exact = query.select(*exact_keys, "study_row").with_columns(pl.col("SNPID").cast(pl.String)).join(
            ambiguous.select(*keys, "reference_id", *fields).rename({"reference_id": "SNPID"}).unique(
                subset=exact_keys, keep="first", maintain_order=True), on=exact_keys, how="inner",
        ).select("study_row", *[pl.col(col).alias(f"{col}_exact") for col in fields])
        matched = matched.join(exact, on="study_row", how="left", maintain_order="left").with_columns(
            pl.coalesce(f"{col}_exact", col).alias(col) for col in fields
        ).drop(f"{col}_exact" for col in fields)
    if matched["multiallelic"].any():
        index = matched.filter(pl.col("multiallelic"))["reference_row"][0]
        raise InputError(f"Native clumping encountered multiallelic reference variant {reference.ID.iloc[index]!r}. "
                         "Choose backend='plink2' for multiallelic references.")
    return matched


def _founders(dataset):
    samples = dataset.samples
    founder = np.ones(len(samples), dtype=bool)
    for parent in ("PAT", "MAT"):
        if parent in samples:
            founder &= samples[parent].astype("string").fillna("0").eq("0").to_numpy(dtype=bool)
    selected = np.flatnonzero(founder)
    if len(selected) < 2:
        raise InputError("LD clumping requires at least two founders")
    return len(samples), selected


def _clump_storage(stack, rows, samples, stored_dosages, memory, stride):
    shape = (rows, stride)
    dosage_shape = (rows, samples, 2)
    needed = math.prod(shape) * 8 + (math.prod(dosage_shape) * 4 if stored_dosages else 0)
    if needed <= memory * 3 // 4:
        packed = np.empty(shape, dtype=np.uint64)
        haplotypes = np.empty(dosage_shape, dtype=np.float32) if stored_dosages else None
    else:
        directory = Path(stack.enter_context(TemporaryDirectory(prefix="gwaslab-clump-")))
        packed = np.memmap(directory / "hardcalls", mode="w+", shape=shape, dtype=np.uint64)
        stack.callback(packed._mmap.close)
        haplotypes = None
        if stored_dosages:
            haplotypes = np.memmap(directory / "dosages", mode="w+", shape=dosage_shape, dtype=np.float32)
            stack.callback(haplotypes._mmap.close)
    return packed, haplotypes


def _read_clump_bed(dataset, reference_rows, packed, samples, variant_count):
    sample_count, founders = samples
    with dataset.open_packed_hardcalls(sample_count=sample_count, variant_count=variant_count,
                                       sample_indices=founders) as reader:
        reader.read(reference_rows, out=packed)


def _read_clump_pgen(reader, reference_rows, packed, haplotypes, dosage_rows, block_size, pack):
    for start in range(0, len(reference_rows), block_size):
        stop = min(start + block_size, len(reference_rows))
        selection = reference_rows[start:stop]
        count, phase = reader.diploid_hardcalls(selection)
        if haplotypes is not None:
            dosages = reader.haplotype_dosages(selection, required=True)
            changed_count = (dosages.sum(axis=2) != count) & ((dosages[:, :, 0] >= 0) | (count >= 0))
            changed_phase = (dosages[:, :, 0] - dosages[:, :, 1] != (0 if phase is None else phase)) & (count == 1)
            phased_rows = np.any(changed_count | changed_phase, axis=1)
            haplotypes[start:stop][phased_rows] = dosages[phased_rows]
            dosage_rows[start:stop] = phased_rows
        pack(count, phase, packed[start:stop])


def _read_clump_vcf(dataset, reference_rows, reference_count, packed, block_size, pack):
    selected = np.zeros(reference_count, dtype=bool)
    selected[reference_rows] = True
    start = 0
    for table, _, values in iter_vcf_rows(dataset.path, None, (dataset.metadata_source,), None, vcf_diploid_row,
                                          block_size=block_size, accept=selected.__getitem__):
        for i, row in enumerate(values):
            if row is None:
                raise InputError(f"Native clumping requires complete diploid calls at {table.data.ID.iloc[i]!r}. "
                                 "Choose backend='plink2' for this input.")
        if values:
            calls = np.stack(values, axis=1)
            stop = start + len(values)
            pack(calls[0], calls[1], packed[start:stop])
            start = stop
    if start != len(reference_rows):
        raise InputError(f"VCF changed while reading {dataset.path}")


def _clump_report(associations, refs, mapped_rows, positions, chroms, owners, best_rows, scores, p2, scaled):
    leads = np.flatnonzero(owners == np.arange(len(refs)))
    original = associations["study_row"].to_numpy()[best_rows[leads]]
    p = associations["reported_p"].to_numpy()
    lead_p = p[best_rows[leads]]
    assigned = owners[mapped_rows]
    members = assigned >= 0
    totals = np.bincount(assigned[members], minlength=len(refs))[leads] - 1
    if scaled:
        bins = np.searchsorted(-np.log10(_BINS[::-1]), p, side="left")
    else:
        bins = 4 - np.searchsorted(_BINS, p, side="right")
    counts = np.bincount(assigned[members] * 5 + bins[members], minlength=len(refs) * 5).reshape(-1, 5)[leads]
    counts[np.arange(len(leads)), bins[best_rows[leads]]] -= 1
    sp2_eligible = members & (assigned != mapped_rows) & (scores >= -np.log10(p2))
    significant = np.flatnonzero(sp2_eligible)
    significant = significant[np.argsort(mapped_rows[significant], kind="stable")]
    sp2 = defaultdict(list)
    for lead, member in zip(assigned[significant], mapped_rows[significant], strict=True):
        sp2[lead].append(refs[member])
    raw = pd.DataFrame({"CHR": chroms[leads], "POS": positions[leads],
                        "SNPID": associations["SNPID"].to_numpy()[best_rows[leads]],
                        "NEG_LOG10_P" if scaled else "P": lead_p, "TOTAL": totals})
    raw[list(_BIN_NAMES)] = counts
    raw["SP2"] = [",".join(sp2[lead]) if lead in sp2 else "." for lead in leads]
    return original, refs[leads], raw


def _clump_panel(dataset, associations, *, p1, p2, r2, radius, memory, threads, scaled, log, kernel):
    started = perf_counter()
    table = dataset.variant_table
    reference = table.data
    matched = _match_clump_rows(associations, reference, genotype_format=dataset.format)
    if matched.is_empty():
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=object), pd.DataFrame()
    reference_rows, mapped_rows = np.unique(matched["reference_row"].to_numpy(), return_inverse=True)
    chosen = reference.iloc[reference_rows]
    chroms = chosen.CHR.to_numpy(dtype=np.int64)
    positions = chosen.POS.to_numpy(dtype=np.int64)
    if not ((positions > 0) & (positions <= np.iinfo(np.uint32).max)).all():
        raise InputError("Native clumping requires positive 32-bit reference positions")
    autosomes = Chromosomes(table.metadata.species).autosomes
    if not np.isin(chroms, [int(value) for value in autosomes]).all():
        raise InputError("Native clumping supports autosomal variants. Choose backend='plink2' for this reference.")
    boundaries = np.r_[True, chroms[1:] != chroms[:-1]]
    if len(np.unique(chroms)) != np.count_nonzero(boundaries) or np.any(np.diff(positions)[~boundaries[1:]] < 0):
        raise InputError("Native clumping requires reference variants sorted by position with one block per chromosome")
    ref_ids = chosen.ID.astype("string").fillna(".").to_numpy()
    if not reference.ID.is_unique:
        duplicate = reference.duplicated(["CHR", "ID"], keep=False).to_numpy()[reference_rows]
        if duplicate.any():
            raise InputError(f"Duplicate reference variant ID {ref_ids[np.flatnonzero(duplicate)[0]]!r} in clumping input")
    scores = matched["score"].to_numpy()
    by_best = np.lexsort((-scores, mapped_rows))
    best_rows = by_best[np.searchsorted(mapped_rows[by_best], np.arange(len(reference_rows)))]
    if not (scores[best_rows] >= -np.log10(p1)).any():
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=object), pd.DataFrame()
    samples = _founders(dataset)
    sample_count, founders = samples
    n_founders = len(founders)
    stored_dosages = dataset.format == "pgen" and dataset.may_have_dosages
    dosage_rows = np.zeros(len(reference_rows), dtype=np.uint8) if stored_dosages else None
    # Limit transient decode buffers separately from the packed backing store.
    block_size = max(1, min(4096, memory // (n_founders * (96 if stored_dosages else 16))))
    matched_time = perf_counter()
    with ExitStack() as stack:
        with ExitStack() as reads:
            pgen_reader = None
            phased = dataset.format != "bed"
            if dataset.format == "pgen":
                pgen_reader = reads.enter_context(dataset.open_genotype_reader(
                    sample_indices=None if n_founders == sample_count else founders, sample_count=sample_count,
                ))
                phased = stored_dosages or pgen_reader.has_hardcall_phase
            stride = kernel.hardcall_stride(n_founders, phased=phased)
            packed, haplotypes = _clump_storage(stack, len(reference_rows), n_founders, stored_dosages, memory, stride)
            if dataset.format == "bed":
                _read_clump_bed(dataset, reference_rows, packed, samples, len(reference))
            elif pgen_reader is not None:
                _read_clump_pgen(pgen_reader, reference_rows, packed, haplotypes, dosage_rows, block_size,
                                  kernel.pack_clump_calls)
            else:
                _read_clump_vcf(dataset, reference_rows, len(reference), packed, block_size, kernel.pack_clump_calls)
        read_time = perf_counter()
        owners = kernel.assign_clumps(packed, haplotypes, dosage_rows, chroms, positions, scores[best_rows],
                                      sample_count=n_founders, p1=-np.log10(p1), radius=radius, r2=r2,
                                      threads=threads)
        ld_time = perf_counter()
        del packed, haplotypes
    original, lead_reference_ids, raw = _clump_report(matched, ref_ids, mapped_rows, positions, chroms, owners,
                                                      best_rows, scores, p2, scaled)
    log.write(f" -Native clumping: {len(reference_rows)} matched variants, {n_founders} founders, {len(raw)} clumps "
              f"(matching {matched_time - started:.3f}s, decoding {read_time - matched_time:.3f}s, "
              f"LD {ld_time - read_time:.3f}s, report {perf_counter() - ld_time:.3f}s).")
    return original, lead_reference_ids, raw


def clump_native(sumstats, *, bfile=None, pfile=None, vcf=None, species="homo sapiens", build=None,
                 scaled=False, p="P", mlog10p="MLOG10P", threads=1, memory=None,
                 clump_p1=5e-8, clump_p2=5e-8, clump_r2=0.01, clump_kb=250, log):
    """Perform phased LD clumping using shared readers and the compiled in-process kernel."""
    try:
        import gwaslab_agent.algorithm.population.clumping as kernel
    except ImportError as exc:
        raise DependencyError("The native clumping kernel is unavailable. Install a built GWASLab wheel.") from exc
    references = [(kind, str(path)) for kind, path in (("bed", bfile), ("pgen", pfile), ("vcf", vcf))
                  if path is not None]
    if len(references) != 1:
        raise UsageError("Give one LD reference using bfile, pfile or vcf")
    radius, budget = _clump_parameters(clump_p1, clump_p2, clump_r2, clump_kb, threads, memory)
    associations = _associations(sumstats, mlog10p if scaled else p, scaled, clump_p1, radius, species, build)
    if associations.empty:
        return sumstats.iloc[:0].copy(), pd.DataFrame(), ""
    fmt, template = references[0]
    shards = associations.groupby("CHR", sort=False) if has_chr_placeholder(template) else [(None, associations)]
    kept, reference_ids, reports = [], [], []
    for chrom, study in shards:
        path = template if chrom is None else chr_path(template, chrom)
        dataset = open_genotypes(path, format=fmt, species=species, build=build)
        original, matched_ids, raw = _clump_panel(dataset, study, p1=clump_p1, p2=clump_p2, r2=clump_r2,
                                                   radius=radius, memory=budget, threads=threads, scaled=scaled,
                                                   log=log, kernel=kernel)
        if len(original):
            kept.append(original)
            reference_ids.append(matched_ids)
            reports.append(raw)
    if not kept:
        return sumstats.iloc[:0].copy(), pd.DataFrame(), ""
    original = np.concatenate(kept)
    order = np.argsort(original, kind="stable")
    leads = sumstats.iloc[original[order]].copy()
    leads["SNPID_bim"] = pd.array(np.concatenate(reference_ids)[order], dtype="string")
    raw = pd.concat(reports, ignore_index=True).sort_values(["CHR", "POS"], kind="stable", ignore_index=True)
    return leads, raw, ""
