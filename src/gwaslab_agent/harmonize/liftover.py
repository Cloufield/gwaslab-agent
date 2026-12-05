"""Convert summary-statistic coordinates between builds using UCSC chains."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.allele.complement import _COMPLEMENT
from gwaslab_agent.algorithm.core.liftover import index_blocks, lift_points
from gwaslab_agent.common.errors import DependencyError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.registry import record_input
from gwaslab_agent.io.formats.chain import iter_chain_blocks
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.reference.common_data import get_bridge_chain, get_chain
from gwaslab_agent.schema.build import _process_build
from gwaslab_agent.schema.status import (
    build_summary,
    build_value,
    is_status,
    set_status,
)


@dataclass(frozen=True)
class LiftoverResult:
    data: pd.DataFrame
    build: str | None


def _chromosome_number(value, mapper):
    if isinstance(value, str):
        value = value.strip()
        if value.lower().startswith("chr"):
            value = value[3:]
    number = mapper.sumstats_to_number(value)
    return 0 if pd.isna(number) else int(number)


def _chromosome_codes(values, mapper):
    if pd.api.types.is_integer_dtype(values.dtype):
        return values.to_numpy(dtype=np.int64, na_value=0)
    codes, labels = pd.factorize(values, use_na_sentinel=True)
    numbers = np.array([*(_chromosome_number(label, mapper) for label in labels), 0], dtype=np.int64)
    return numbers[codes]


def _positions(values):
    numeric = pd.to_numeric(values, errors="coerce")
    if pd.api.types.is_bool_dtype(numeric.dtype):
        return np.zeros(len(values), dtype=np.int64)
    if pd.api.types.is_signed_integer_dtype(numeric.dtype):
        return numeric.to_numpy(dtype=np.int64, na_value=0)
    numeric = numeric.to_numpy(dtype=np.float64, na_value=np.nan)
    valid = (numeric >= 1) & (numeric < 2**63) & (numeric == np.floor(numeric))
    positions = np.zeros(len(values), dtype=np.int64)
    positions[valid] = numeric[valid].astype(np.int64)
    return positions


def _load_index(path, *, source_mapper, target_mapper, log):
    started = perf_counter()
    by_chromosome = {}
    source_sizes = {}
    for chain, blocks in iter_chain_blocks(path):
        source = _chromosome_number(chain.source, source_mapper)
        if source == 0:
            continue
        source_sizes[source] = chain.source_size
        target = _chromosome_number(chain.target, target_mapper)
        by_chromosome.setdefault(source, []).extend(
            (start, end, target_start, chain.score, chain.target_size, chain.reverse, target)
            for start, end, target_start in blocks
        )
    indices = {}
    for chromosome, blocks in by_chromosome.items():
        values = np.asarray(blocks, dtype=np.int64).T
        index = index_blocks(values[0], ends=values[1], scores=values[3])
        indices[chromosome] = (values, index)
    log.write(f" -Read and indexed chain {path} in {perf_counter() - started:.3f}s")
    return indices, source_sizes


def _map_positions(indices, chromosomes, positions, *, eligible, lifted, multiple, reverse_strand):
    wrong_chromosome = 0
    for chromosome, (values, index) in indices.items():
        rows = np.flatnonzero(eligible & (chromosomes == chromosome))
        if not rows.size:
            continue
        starts, _, target_starts, _, sizes, reverse, target_chromosomes = values
        offsets, blocks, targets, multi_hit = lift_points(
            positions[rows] - 1, index=index, starts=starts, target_starts=target_starts,
            target_sizes=sizes, reverse=reverse.astype(bool),
        )
        rows = rows[offsets]
        same_chromosome = target_chromosomes[blocks] == chromosome
        wrong_chromosome += int((~same_chromosome).sum())
        lifted[rows[same_chromosome]] = targets[same_chromosome] + 1
        reverse_strand[rows[same_chromosome]] = reverse[blocks][same_chromosome].astype(bool)
        multiple[rows[multi_hit]] = True
    return wrong_chromosome


def _mapping_counts(chromosomes, positions, lifted, multiple, *, indexed_chromosomes):
    multi_hits = collisions = 0
    for chromosome in indexed_chromosomes:
        same_chr = chromosomes == chromosome
        multi_hits += np.unique(positions[same_chr & multiple]).size
        mapped = same_chr & (lifted > 0)
        # Each source coordinate is counted once, even for repeated or multiallelic rows.
        _, unique_sources = np.unique(positions[mapped], return_index=True)
        _, source_counts = np.unique(lifted[mapped][unique_sources], return_counts=True)
        collisions += int((source_counts > 1).sum())
    return multi_hits, collisions


def _lifted_column(values, codes, eligible):
    converted = pd.arrays.IntegerArray(codes, codes == 0)
    if eligible.all():
        return converted
    if pd.api.types.is_integer_dtype(values.dtype):
        merged = values.array.astype("Int64", copy=True)
    else:
        merged = values.to_numpy(dtype=object, copy=True)
    merged[eligible] = converted[eligible]
    return merged


_SNP_BASES = frozenset("ACGT")


def _reverse_strand_alleles(sumstats, reverse_strand):
    """Rows lifted through a reverse-strand block whose alleles can be complemented in place
    (single A/C/G/T bases, or missing), and the other reverse-strand rows (indels, multi-base and
    non-ACGT alleles), whose VCF-style left anchor on the target needs the target FASTA."""
    if not reverse_strand.any() or not {"EA", "NEA"} <= set(sumstats.columns):
        return reverse_strand, np.zeros(len(sumstats), dtype=bool)
    simple = np.ones(len(sumstats), dtype=bool)
    for col in ("EA", "NEA"):
        alleles = sumstats[col].astype("string").str.upper()
        simple &= (alleles.isna() | alleles.isin(_SNP_BASES)).to_numpy(dtype=bool, na_value=True)
    return reverse_strand & simple, reverse_strand & ~simple


def _resolve_reverse_strand(sumstats, reverse_strand, lifted, log):
    """Unmap (``lifted`` 0) reverse-strand rows that cannot be complemented in place; return the
    rows whose alleles are to be complemented."""
    complemented, not_anchored = _reverse_strand_alleles(sumstats, reverse_strand & (lifted > 0))
    if not_anchored.any():
        lifted[not_anchored] = 0
        log.write(f" -Unmapped {int(not_anchored.sum()):,} indel or multi-base variants on reverse-strand chain "
                  "blocks: their left-anchored position needs the target FASTA")
    if complemented.any():
        log.write(f" -Complemented the alleles of {int(complemented.sum()):,} variants on reverse-strand chain blocks")
    return complemented


def _complement_alleles(column, rows):
    """Complement single-base alleles on ``rows``, keeping the column's dtype family."""
    values = column.astype("string")
    values[rows] = values[rows].str.translate(_COMPLEMENT)
    if isinstance(column.dtype, pd.CategoricalDtype):
        new = [c for c in values[rows].dropna().unique() if c not in column.cat.categories]
        return pd.Categorical(values, categories=[*column.cat.categories, *new])
    return values if column.dtype != object else values.astype(object)


def _lifted_status(values, *, mapped, unmapped, target_build, complemented=None):
    # STATUS field changes allocate working arrays. Bound those arrays even for large studies.
    result = values.array.copy()
    build = build_value(target_build)
    for start in range(0, len(values), 1_000_000):
        batch = slice(start, start + 1_000_000)
        codes = values.iloc[batch]
        if mapped[batch].any():
            codes = set_status(codes, mapped[batch], data_changed=True, build=build,
                               chr="valid", pos="valid", fixed="lifted")
        if complemented is not None and complemented[batch].any():
            codes = set_status(codes, complemented[batch], resets=False, fixed="rc")
        if unmapped is not None and unmapped[batch].any():
            codes = set_status(codes, unmapped[batch], data_changed=True, build="unmapped",
                               chr="missing", pos="missing")
        result[batch] = codes.array
    return result


def _bridge_pass(chromosomes, positions, valid, lifted, multiple, reverse_strand, *, source_sizes, source_mapper,
                 target_mapper, indexed_chromosomes, log):
    """Retry unmapped rows inside the primary chain's source sequences with the bridge chain."""
    rejected, seconds = 0, 0.0
    pending = valid & (lifted == 0)
    pending_rows = np.flatnonzero(pending)
    pending_chromosomes = chromosomes[pending_rows]
    known_chromosomes = {int(chrom) for chrom in source_mapper.autosomes} | set(source_mapper.xymt_num)
    for chromosome in np.unique(pending_chromosomes):
        rows = pending_rows[pending_chromosomes == chromosome]
        if chromosome in source_sizes:
            pending[rows] = positions[rows] <= source_sizes[chromosome]
        elif chromosome not in known_chromosomes:
            pending[rows] = False
    if pending.any():
        bridge = get_bridge_chain(log=log)
        record_input("bridge_chain_path", bridge)
        index, _ = _load_index(bridge, source_mapper=source_mapper, target_mapper=target_mapper, log=log)
        indexed_chromosomes.update(index)
        started = perf_counter()
        rejected += _map_positions(index, chromosomes, positions, eligible=pending, lifted=lifted,
                                   multiple=multiple, reverse_strand=reverse_strand)
        seconds += perf_counter() - started
    return rejected, seconds


def _liftover_variant(
    sumstats: pd.DataFrame,
    *,
    chain_path: str | Path | None = None,
    from_build: str | None = None,
    to_build: str,
    bridge_chain: bool = False,
    remove: bool = True,
    filter_by_status: bool = True,
    mapper: ChromosomeMapper | None = None,
    log: Log,
) -> LiftoverResult:
    """Lift coordinates and report the resulting build for the calling object.

    SNP alleles lifted through a reverse-strand chain block are complemented (STATUS ``fixed``
    ``rc``). Indels and multi-base alleles on such blocks are left unmapped: their left-anchored
    target position needs the target FASTA.
    """
    species = mapper.species if mapper is not None else "homo sapiens"
    source_build = _process_build(from_build, log=log, species=species)
    target_build = _process_build(to_build, log=log, species=species)
    if target_build == "99":
        raise UsageError(f"Unknown target build {to_build!r} for {species}; use a build such as '19' or '38'")
    if bridge_chain and (source_build, target_build) != ("19", "38"):
        raise UsageError("bridge_chain is available only for GRCh37 to GRCh38")

    eligible = (is_status(sumstats["STATUS"], preset="coords_ok").to_numpy(dtype=bool)
                if filter_by_status and "STATUS" in sumstats else np.ones(len(sumstats), dtype=bool))
    if not eligible.any():
        log.write(" -No variants eligible for liftover. Keeping the input build.")
        return LiftoverResult(sumstats, None)
    log.write(f" -Variants eligible for liftover: {eligible.sum():,}")

    if chain_path is None:
        try:
            chain_path = get_chain(from_build=source_build, to_build=target_build, log=log)
        except (OSError, RuntimeError) as exc:
            raise DependencyError(f"Cannot obtain chain for {source_build} to {target_build}: {exc}") from exc
    record_input("chain_path", chain_path)  # the step record keeps which chain was read

    xymt = mapper.xymt_num if mapper is not None else None
    with log.muted():
        source_mapper = ChromosomeMapper(species=species, build=source_build, xymt_num=xymt, log=log)
        target_mapper = ChromosomeMapper(species=species, build=target_build, xymt_num=xymt, log=log)

    index, source_sizes = _load_index(chain_path, source_mapper=source_mapper, target_mapper=target_mapper, log=log)
    started = perf_counter()
    chromosomes = _chromosome_codes(sumstats["CHR"], source_mapper)
    positions = _positions(sumstats["POS"])
    valid = eligible & (chromosomes > 0) & (positions > 0)
    lifted = np.zeros(len(sumstats), dtype=np.int64)
    multiple = np.zeros(len(sumstats), dtype=bool)
    reverse_strand = np.zeros(len(sumstats), dtype=bool)
    indexed_chromosomes = set(index)
    rejected = _map_positions(index, chromosomes, positions, eligible=valid, lifted=lifted, multiple=multiple,
                              reverse_strand=reverse_strand)
    primary = lifted > 0
    conversion_seconds = perf_counter() - started

    if bridge_chain:
        bridged, seconds = _bridge_pass(chromosomes, positions, valid, lifted, multiple, reverse_strand,
                                        source_sizes=source_sizes, source_mapper=source_mapper,
                                        target_mapper=target_mapper, indexed_chromosomes=indexed_chromosomes, log=log)
        rejected += bridged
        conversion_seconds += seconds
    log.write(f" -Converted coordinates in {conversion_seconds:.3f}s")

    started = perf_counter()
    complemented = _resolve_reverse_strand(sumstats, reverse_strand, lifted, log)
    mapped = lifted > 0
    unmapped = eligible & ~mapped
    n_mapped = int(mapped.sum())
    log.write(f" -Primary chain mapped {np.count_nonzero(mapped & primary):,} variants")
    if bridge_chain:
        log.write(f" -Bridge chain recovered {np.count_nonzero(mapped & ~primary):,} variants")
    log.write(f" -Final unmapped variants: {unmapped.sum():,}")
    if rejected:
        log.write(f" -Rejected {rejected:,} mappings to another chromosome or an alternate contig")
    if log.shows_info:
        multi_hits, collisions = _mapping_counts(
            chromosomes, positions, lifted, multiple, indexed_chromosomes=indexed_chromosomes,
        )
        log.write(f" -Source coordinates hitting multiple chains: {multi_hits:,}")
        log.write(f" -Target coordinates shared by distinct source coordinates: {collisions:,}")

    skipped_with_coords = int((~eligible & (positions > 0) & (chromosomes > 0)).sum()) if not eligible.all() else 0
    del positions, valid, multiple
    if remove and unmapped.any():
        kept = ~unmapped
        out = sumstats.loc[kept].copy(deep=False)
        if not pd.api.types.is_integer_dtype(out["CHR"].dtype):
            chromosomes = chromosomes[kept]
        lifted = lifted[kept]
        complemented = complemented[kept]
        eligible = mapped = mapped[kept]
        unmapped = None
    else:
        out = sumstats.copy(deep=False)
    out["POS"] = _lifted_column(out["POS"], lifted, eligible)
    if not pd.api.types.is_integer_dtype(out["CHR"].dtype) or (unmapped is not None and unmapped.any()):
        out["CHR"] = _lifted_column(out["CHR"], np.where(mapped, chromosomes, 0), eligible)
    if complemented.any():
        for col in ("EA", "NEA"):
            out[col] = _complement_alleles(out[col], complemented)
    if "STATUS" in out:
        out["STATUS"] = _lifted_status(out["STATUS"], mapped=mapped, unmapped=unmapped, target_build=target_build,
                                       complemented=complemented)
    resulting_build = target_build
    if skipped_with_coords:
        log.write(f" -Retained {skipped_with_coords:,} source variants with unchanged coordinates")
        mixed = n_mapped and (source_build != target_build or (
            "STATUS" in out and build_summary(out["STATUS"]) == "mixed"
        ))
        if mixed:
            resulting_build = "99"
            log.warning("Liftover output contains mixed builds. Check row-level STATUS before using a target reference.")
        elif not n_mapped:
            resulting_build = None
    log.write(f" -Validated liftover results in {perf_counter() - started:.3f}s")
    return LiftoverResult(out, resulting_build)
