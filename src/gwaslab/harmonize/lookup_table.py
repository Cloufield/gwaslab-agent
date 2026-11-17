"""L2 harmonize: build variant lookup tables (TSV or parquet) from reference VCF/BCF files with bcftools, and convert VCF to BCF."""

import pandas as pd
from pathlib import Path
from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.common.process import run_process
import shutil
import os
import tempfile
import time
import gc
import shlex
import gzip
from multiprocessing import Pool
from gwaslab.harmonize.steps import harmonize_step
from gwaslab.harmonize.plan_report import write_compute_profile, write_reference_file_info, write_run_plan
from gwaslab.harmonize.run_plan import (
    collect_reference_file_info,
    detect_compute_profile,
    estimate_run_plan,
    RunProgressTracker,
)
from gwaslab.common.formatting import format_duration


# Incomplete NCBI/tabix indexes can silently skip the start of a chromosome on
# whole-chromosome ``-r CHR`` queries. Interval queries and these checks catch that.
_TBI_COVERAGE_FRAC_THRESHOLD = 0.05
_TBI_REBUILD_HINT = "Rebuild the index from the local VCF: bcftools index -t -f {}"


def _bcf_chr_region(chr_val, positions) -> str:
    """Build a bcftools ``-r`` interval ``CHR:minPOS-maxPOS`` from target positions.

Parameters
----------
chr_val : hashable
    Chromosome name in reference (VCF) notation.
positions : array-like
    Target POS values on that chromosome.

Returns
-------
str
    Region string such as ``14:100-500``.
"""
    pos = pd.Series(positions)
    min_pos = int(pos.min())
    max_pos = int(pos.max())
    if min_pos > max_pos:
        min_pos, max_pos = max_pos, min_pos
    return f"{chr_val}:{min_pos}-{max_pos}"


def _first_lookup_pos(lookup_path: str) -> int | None:
    """Return the first POS in a bcftools-query TSV (VCF order), or None if empty."""
    try:
        with open(lookup_path, "r") as inf:
            for line in inf:
                line = line.strip("\n\r")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    continue
                try:
                    return int(parts[1])
                except (TypeError, ValueError):
                    return None
    except OSError:
        return None
    return None


def _chr_lookup_coverage_issue(
    chr_label,
    n_targets,
    min_target_pos,
    min_lookup_pos,
    n_targets_before,
    vcf_path=None,
    frac_threshold: float = _TBI_COVERAGE_FRAC_THRESHOLD,
) -> str | None:
    """Return a warning if a chromosome lookup stream skipped early targets.

    Empty lookup (no records) is treated as every target skipped. A POS gap
    warns when more than ``frac_threshold`` of targets sit before the first
    returned record — the signature of an incomplete whole-chromosome TBI.
"""
    if n_targets is None or int(n_targets) <= 0:
        return None
    n_targets = int(n_targets)
    vcf = vcf_path if vcf_path else "<vcf>"
    hint = _TBI_REBUILD_HINT.format(vcf)

    if min_lookup_pos is None:
        return (
            f"Chromosome {chr_label}: bcftools returned no records for "
            f"{n_targets:,} target positions (min POS {int(min_target_pos):,}). "
            f"This can happen when a tabix/CSI index is incomplete rather than "
            f"variants being absent from dbSNP. {hint}"
        )

    min_lookup_pos = int(min_lookup_pos)
    min_target_pos = int(min_target_pos)
    if min_lookup_pos <= min_target_pos:
        return None
    skipped = int(n_targets_before) if n_targets_before is not None else 0
    frac = skipped / n_targets
    if frac <= frac_threshold:
        return None
    return (
        f"Chromosome {chr_label}: lookup stream starts at POS {min_lookup_pos:,} but "
        f"{skipped:,}/{n_targets:,} ({frac:.1%}) targets are before that "
        f"(min target POS {min_target_pos:,}). Possible incomplete VCF index "
        f"rather than variants missing from dbSNP. {hint}"
    )


def _warn_chr_lookup_coverage(
    chr_label,
    n_targets,
    min_target_pos,
    min_lookup_pos,
    n_targets_before,
    vcf_path,
    log,
    verbose: bool = True,
    frac_threshold: float = _TBI_COVERAGE_FRAC_THRESHOLD,
) -> str | None:
    """Log a coverage warning for one chromosome extract; return the message or None."""
    msg = _chr_lookup_coverage_issue(
        chr_label,
        n_targets,
        min_target_pos,
        min_lookup_pos,
        n_targets_before,
        vcf_path=vcf_path,
        frac_threshold=frac_threshold,
    )
    if msg:
        log.warning(msg, verbose=verbose)
    return msg

def _lookup_table_header(id_col, info_tags):
    return "\t".join(["CHR", "POS", "REF", "ALT", id_col] + info_tags) + "\n"


def _worker_bcf_lookup(args):
    """Run bcftools query for one chromosome; write TSV to a temp file (no in-memory buffer).

    Returns
    -------
    tuple
        ``(lookup_path, orig_chr, n_targets, min_target_pos, min_lookup_pos, n_targets_before)``.
        ``lookup_path`` and ``min_lookup_pos`` are ``None`` when the query returned no rows.
"""
    if len(args) >= 7:
        chr_val, df_chr, vcf_path, fmt, split_by_chr, mapper, bcf_threads = args
    else:
        chr_val, df_chr, vcf_path, fmt, split_by_chr, mapper = args
        bcf_threads = 1
    bcf_threads = max(1, int(bcf_threads))

    orig_chr = mapper.reference_to_sumstats(chr_val, reference_file=vcf_path)
    n_targets = int(len(df_chr))
    min_target_pos = int(df_chr["POS"].min()) if n_targets else 0

    tmp_targets = tempfile.NamedTemporaryFile(
        delete=False, suffix=f".{orig_chr}.targets.txt"
    )
    targets_path = tmp_targets.name
    tmp_targets.close()

    tmp_lookup = tempfile.NamedTemporaryFile(
        delete=False, suffix=f".{orig_chr}.lookup.tsv"
    )
    lookup_path = tmp_lookup.name
    tmp_lookup.close()

    def _empty_result():
        return None, str(orig_chr), n_targets, min_target_pos, None, n_targets

    try:
        df_chr[["CHR", "POS"]].sort_values(["CHR", "POS"]).to_csv(
            targets_path, sep="\t", header=False, index=False
        )

        if split_by_chr:
            region = _bcf_chr_region(chr_val, df_chr["POS"])
            cmd = (
                f"bcftools view --threads {bcf_threads} -r {shlex.quote(region)} "
                f"-T {shlex.quote(targets_path)} -Ou {shlex.quote(vcf_path)} | "
                f"bcftools query -f {shlex.quote(fmt)}"
            )
        else:
            cmd = (
                f"bcftools view --threads {bcf_threads} -T {shlex.quote(targets_path)} "
                f"-Ou {shlex.quote(vcf_path)} | "
                f"bcftools query -f {shlex.quote(fmt)}"
            )

        with open(lookup_path, "w"):
            pass
        run_process(f"{cmd} > {shlex.quote(lookup_path)}", check=True)

        if os.path.getsize(lookup_path) == 0:
            os.remove(lookup_path)
            return _empty_result()

        min_lookup_pos = _first_lookup_pos(lookup_path)
        if min_lookup_pos is None:
            n_before = n_targets
        else:
            n_before = int((df_chr["POS"] < min_lookup_pos).sum())
        return (
            lookup_path,
            str(orig_chr),
            n_targets,
            min_target_pos,
            min_lookup_pos,
            n_before,
        )
    finally:
        try:
            os.remove(targets_path)
        except OSError:
            pass


def _append_chr_lookup_file(out_f, chr_path, mapper, vcf_path):
    """Stream bcftools query output into the lookup file; convert CHR to sumstats notation.
"""
    rows = 0
    with open(chr_path, "r") as inf:
        for line in inf:
            line = line.rstrip("\n\r")
            if not line:
                continue
            parts = line.split("\t")
            if parts:
                converted = mapper.reference_to_sumstats(
                    parts[0], reference_file=vcf_path
                )
                parts[0] = str(converted) if converted is not None else parts[0]
            out_f.write("\t".join(parts) + "\n")
            rows += 1
    return rows


def _consume_chr_lookup_file(out_f, lookup_path, mapper, vcf_path):
    if lookup_path is None:
        return 0
    try:
        return _append_chr_lookup_file(out_f, lookup_path, mapper, vcf_path)
    finally:
        try:
            os.remove(lookup_path)
        except OSError:
            pass


def _handle_chr_lookup_worker_result(
    result, out_f, mapper, vcf_path, log, verbose: bool = True
):
    """Apply TBI coverage warning and append one chromosome lookup file.

    Returns
    -------
    tuple
        ``(n_rows, chr_label)``
"""
    (
        lookup_path,
        chr_label,
        n_targets,
        min_target_pos,
        min_lookup_pos,
        n_targets_before,
    ) = result
    _warn_chr_lookup_coverage(
        chr_label,
        n_targets,
        min_target_pos,
        min_lookup_pos,
        n_targets_before,
        vcf_path,
        log,
        verbose=verbose,
    )
    n_rows = _consume_chr_lookup_file(out_f, lookup_path, mapper, vcf_path)
    return n_rows, chr_label


def _lookup_output_kind(path: str) -> str:
    """Return lookup file kind: bundle, parquet, txt_gz, or txt.
"""
    from gwaslab.harmonize.lookup_cache import is_lookup_bundle

    if is_lookup_bundle(path):
        return "bundle"
    p = str(path).lower()
    if p.endswith(".parquet"):
        return "parquet"
    if p.endswith(".gz"):
        return "txt_gz"
    return "txt"


def _lookup_build_paths(out_lookup: str) -> tuple[str, str]:
    """Return (final_path, streaming_build_path) for lookup extract.
"""
    kind = _lookup_output_kind(out_lookup)
    if kind == "parquet":
        return out_lookup, f"{out_lookup}.build"
    if kind == "txt_gz":
        if out_lookup.endswith(".txt.gz"):
            build_path = out_lookup[:-3]
        else:
            build_path = f"{out_lookup}.build"
        return out_lookup, build_path
    return out_lookup, out_lookup


def _lookup_table_columns(lookup_table: str) -> list:
    import pandas as pd
    from gwaslab.harmonize.lookup_cache import is_lookup_bundle, lookup_bundle_columns

    if is_lookup_bundle(lookup_table):
        return lookup_bundle_columns(Path(lookup_table))
    if _lookup_output_kind(lookup_table) == "parquet":
        import pyarrow.parquet as pq

        return list(pq.ParquetFile(lookup_table).schema.names)
    return pd.read_csv(lookup_table, sep="\t", nrows=0).columns.tolist()


def _lookup_table_has_rows(lookup_table: str) -> bool:
    import pandas as pd
    from gwaslab.harmonize.lookup_cache import is_lookup_bundle, lookup_bundle_has_rows

    if is_lookup_bundle(lookup_table):
        return lookup_bundle_has_rows(Path(lookup_table))
    if _lookup_output_kind(lookup_table) == "parquet":
        import pyarrow.parquet as pq

        meta = pq.ParquetFile(lookup_table).metadata
        return meta is not None and meta.num_rows > 0
    try:
        first_row = pd.read_csv(lookup_table, sep="\t", nrows=1)
        return not first_row.empty
    except (pd.errors.EmptyDataError, pd.errors.ParserError):
        return False


def _iter_lookup_table_chunks(
    lookup_table,
    usecols,
    dtype,
    chunksize,
    chrs=None,
    pos_filter_by_chr=None,
):
    import pandas as pd
    from gwaslab.harmonize.lookup_cache import is_lookup_bundle, iter_lookup_bundle_chunks

    if is_lookup_bundle(lookup_table):
        chr_set = chrs if chrs is not None else set()
        for chunk in iter_lookup_bundle_chunks(
            Path(lookup_table),
            usecols,
            chr_set,
            pos_filter_by_chr,
            dtype,
            chunksize,
        ):
            yield chunk
        return
    if _lookup_output_kind(lookup_table) == "parquet":
        import pyarrow.parquet as pq

        pf = pq.ParquetFile(lookup_table)
        for batch in pf.iter_batches(batch_size=chunksize, columns=usecols):
            chunk = batch.to_pandas()
            for col, col_dtype in dtype.items():
                if col not in chunk.columns:
                    continue
                if col_dtype == "category":
                    chunk[col] = chunk[col].astype("category")
                else:
                    chunk[col] = chunk[col].astype(col_dtype)
            yield chunk
    else:
        for chunk in pd.read_csv(
            lookup_table,
            sep="\t",
            usecols=usecols,
            dtype=dtype,
            chunksize=chunksize,
        ):
            yield chunk


def _finalize_lookup_parquet(build_path: str, out_parquet: str, compression: str = "zstd") -> None:
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq

    chunksize = 5_000_000
    writer = None
    for chunk in pd.read_csv(build_path, sep="\t", chunksize=chunksize):
        table = pa.Table.from_pandas(chunk, preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(
                out_parquet, table.schema, compression=compression
            )
        writer.write_table(table)
    if writer is not None:
        writer.close()
    else:
        # Header-only or empty build file
        empty = pd.read_csv(build_path, sep="\t", nrows=0)
        table = pa.Table.from_pandas(empty, preserve_index=False)
        pq.write_table(table, out_parquet, compression=compression)
    try:
        os.remove(build_path)
    except OSError:
        pass


def _finalize_lookup_build_path(out_lookup, build_path):
    if not str(out_lookup).endswith(".gz"):
        return
    with open(build_path, "rb") as f_in:
        with gzip.open(out_lookup, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
    os.remove(build_path)

@harmonize_step(
    start_to_msg="extract lookup table from vcf/bcf",
    finished_msg="extracting lookup table from vcf/bcf",
    start_cols=["CHR","POS"],
    start_function="._extract_lookup_table_from_vcf_bcf()",
    on_missing_cols="skip",
)
def _extract_lookup_table_from_vcf_bcf(
    vcf_path,
    sumstats,
    *,
    mapper: ChromosomeMapper | None = None,
    assign_cols=None,
    out_lookup=None,
    verbose=True,
    rm_out_lookup=False,
    split_by_chr=True,
    threads=6,
    extract_threads=None,
    log_run_plan=True,
    log: Log,
):
    import os, tempfile

    if extract_threads is None:
        extract_threads = 1
    extract_threads = max(1, int(extract_threads))

    def is_indexed(p):
        return os.path.exists(p + ".tbi") or os.path.exists(p + ".csi")

    if split_by_chr is None:
        split_by_chr = not is_indexed(vcf_path)

    # Get or create mapper
    if mapper is None:
        # Create default mapper
        mapper = ChromosomeMapper(log=log, verbose=verbose)
        # Auto-detect sumstats format
        if not sumstats.empty and "CHR" in sumstats.columns:
            mapper.detect_sumstats_format(sumstats["CHR"])

    # Auto-detect reference format from VCF file
    mapper.detect_reference_format(vcf_path)

    if assign_cols is None:
        assign_cols = []

    if out_lookup is None:
        tmp = tempfile.NamedTemporaryFile(delete=False, suffix=".lookup.parquet")
        out_lookup = tmp.name
        tmp.close()

    # Convert sumstats chromosomes to reference format
    targets = sumstats[["CHR","POS"]].copy()
    log.write(" -Converting chromosome notation to reference notation...", verbose=verbose)
    targets["CHR"] = mapper.sumstats_to_reference_series(targets["CHR"], reference_file=vcf_path)
    targets = targets.dropna().drop_duplicates()
    # Group by chromosome and sort by chromosome to ensure consistent processing order
    # Note: Sorting chromosomes may affect the order in which bcftools processes records,
    # potentially leading to different rsID selection when multiple rsIDs exist at the same
    # position compared to the old method (which processes variants in sumstats order)
    chr_groups = {chr_val: df_chr for chr_val, df_chr in sorted(targets.groupby("CHR"))}
    target_count = len(targets)

    if log_run_plan:
        ref_info = collect_reference_file_info(vcf_path)
        write_reference_file_info(log, ref_info, ref_type="VCF/BCF", verbose=verbose)
        write_compute_profile(log, detect_compute_profile(), verbose=verbose)
        plan = estimate_run_plan(
            "bcf_lookup_extract",
            ref_info=ref_info,
            threads=extract_threads,
            task_count=len(chr_groups),
            target_variants=target_count,
        )
        write_run_plan(log, plan, verbose=verbose)
    extract_start = time.time()

    info_tags = [c for c in assign_cols if c not in ("ID","rsID")]
    id_col = "rsID" if ("rsID" in assign_cols) else "ID"
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%ID" + "".join([f"\t%INFO/{t}" for t in info_tags]) + "\n"

    bcf_per_worker = max(1, min(4, int(threads) // extract_threads))

    # Prepare args for pool (mapper only — cols encoded in fmt)
    tasks = []
    for chr_val, df_chr in chr_groups.items():
        tasks.append((chr_val, df_chr, vcf_path, fmt, split_by_chr, mapper, bcf_per_worker))

    log.write(
        f" -Running multiprocessing: {extract_threads} workers, {len(tasks)} chromosomes",
        verbose=verbose,
    )

    if split_by_chr:
        log.write(" -Calling: "
                  "bcftools view -r <CHR>:<MIN>-<MAX> -T <TARGETS> -Ou <VCF>| "
                  "bcftools query -f '<FMT>'", verbose=verbose)
    else:
        log.write(" -Calling: bcftools view -T <TARGETS> -Ou <VCF> | "
                  "bcftools query -f '<FMT>'", verbose=verbose)

    progress = RunProgressTracker(total=len(tasks), label="chromosomes")
    out_lookup, build_path = _lookup_build_paths(out_lookup)
    lookup_kind = _lookup_output_kind(out_lookup)

    total_rows = 0
    header_line = _lookup_table_header(id_col, info_tags)
    with open(build_path, "w") as out_f:
        out_f.write(header_line)
        if extract_threads <= 1:
            for task in tasks:
                n_rows, chr_label = _handle_chr_lookup_worker_result(
                    _worker_bcf_lookup(task),
                    out_f,
                    mapper,
                    vcf_path,
                    log,
                    verbose=verbose,
                )
                total_rows += n_rows
                progress.update(chr_label)
                progress.log_progress(log, verbose=verbose)
        else:
            with Pool(extract_threads, maxtasksperchild=1) as pool:
                for result in pool.imap_unordered(
                    _worker_bcf_lookup, tasks
                ):
                    n_rows, chr_label = _handle_chr_lookup_worker_result(
                        result,
                        out_f,
                        mapper,
                        vcf_path,
                        log,
                        verbose=verbose,
                    )
                    total_rows += n_rows
                    progress.update(chr_label)
                    progress.log_progress(log, verbose=verbose)

    if lookup_kind == "parquet":
        _finalize_lookup_parquet(build_path, out_lookup)
    elif lookup_kind == "txt_gz":
        _finalize_lookup_build_path(out_lookup, build_path)

    extract_elapsed = time.time() - extract_start
    log.write(
        f" -Lookup extraction finished in {format_duration(extract_elapsed)} ({total_rows:,} rows)",
        verbose=verbose,
    )
    log.write(f" -Lookup table created: {out_lookup}", verbose=verbose)
    gc.collect()
    return out_lookup, rm_out_lookup

def _convert_vcf_to_bcf(reference,
                        *,
                        threads=6,
                        strip=True,
                        ref_fa=None,
                        log: Log,
                        verbose=True):
    """Normalize a reference VCF (multi-allelic splitting) with optional INFO/FORMAT stripping
    and optional left-normalization using a reference FASTA.

Parameters
----------
reference : str or Path
    Path to the reference VCF (bgzipped). If missing '.gz', it will be appended.
threads : int
    Number of threads for bcftools processing.
strip : bool, default True
    If True, remove all INFO and FORMAT fields and name output as <reference>.strip.bcf.
    If False, keep INFO/FORMAT and name output <reference>.bcf.
ref_fa : str or Path, optional
    Reference FASTA for left-normalization (`bcftools norm -f ref.fa`). If None, skip.
    FASTA must be indexed (.fai).
log : Log
verbose : bool
Returns
-------
str
    Path to the generated .bcf file.
"""

    reference = str(reference)
    if not reference.endswith(".gz"):
        reference_vcf = reference + ".gz"
    else:
        reference_vcf = reference

    # Output name
    out_bcf = reference.replace(".vcf.gz","") + (".strip.bcf" if strip else ".bcf")

    # ---- Build normalization command ----
    # Always split multi-allelics
    cmd_norm = f"bcftools norm -m - {reference_vcf} -Ou"

    # Add FASTA for left normalization if provided
    if ref_fa is not None:
        cmd_norm += f" -f {ref_fa}"

    # ---- Strip or keep INFO/FORMAT ----
    if strip:
        cmd_annot = f" | bcftools annotate -x INFO,FORMAT -Ob --threads {threads} -o {out_bcf}"
    else:
        cmd_annot = f" | bcftools view -Ob --threads {threads} -o {out_bcf}"

    cmd1 = ["bash", "-c", cmd_norm + cmd_annot]
    if verbose:
        log.write(" -Running: {}...".format(cmd1[2]), verbose=verbose)
    run_process(cmd1, check=True)

    # ---- Index ----
    cmd2 = ["bcftools", "index", "-f", out_bcf]
    if verbose:
        log.write(" -Running: {}...".format(" ".join(cmd2)), verbose=verbose)
    run_process(cmd2, check=True)

    if verbose:
        log.write(" -Done. Output: {} and index...".format(out_bcf), verbose=verbose)
    return out_bcf


def _run_bcftools_extract(args):
    chr_name, chr_target_file, vcf_path, threads = args
    out_bcf = tempfile.NamedTemporaryFile(delete=False,
                                          suffix=f".gwaslab.chr{chr_name}.bcf").name

    cmd = [
        "bcftools", "view",
        "-T", chr_target_file,
        "-Ob", "-o", out_bcf,
        "--threads", str(threads),
        vcf_path
    ]
    run_process(cmd, check=True)
    run_process(["bcftools", "index", "-f", out_bcf], check=True)

    return out_bcf
