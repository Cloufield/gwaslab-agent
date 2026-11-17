"""L2 harmonize: assign rsIDs and annotate sumstats from reference VCF/BCF/TSV/parquet files.

- ``_assign_rsid``: rsID assignment with allele matching and overwrite control.
- ``_annotate_sumstats``: assign several fields (rsID, AF, ...) from a lookup table.

Lookup tables are built from VCF/BCF by ``harmonize/lookup_table`` and matched against the
sumstats by ``harmonize/assign_lookup``.
"""

import pandas as pd
from pathlib import Path
from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.io.formats.vcf import is_vcf_file
from gwaslab.harmonize.steps import harmonize_step, resolve_mapper
from gwaslab.harmonize.plan_report import write_run_plan
from gwaslab.harmonize.run_plan import (
    estimate_run_plan,
)
from gwaslab.harmonize.lookup_table import _TBI_REBUILD_HINT, _convert_vcf_to_bcf
from gwaslab.harmonize.assign_lookup import _assign_from_lookup


_CHR_ASSIGN_MIN_N = 500
_CHR_ASSIGN_MIN_CHRS = 5
_CHR_ASSIGN_RATE_GAP = 0.15


def _chr_assignment_rate_outliers(
    n_eligible: pd.Series,
    n_filled: pd.Series,
    min_n: int = _CHR_ASSIGN_MIN_N,
    min_chrs: int = _CHR_ASSIGN_MIN_CHRS,
    gap: float = _CHR_ASSIGN_RATE_GAP,
) -> list:
    """Return chromosomes whose rsID fill rate is far below the median.

    Only chromosomes with at least ``min_n`` eligible variants are compared.
    Requires at least ``min_chrs`` such chromosomes. A chromosome is an
    outlier when ``median_rate - rate >= gap``.
"""
    eligible = n_eligible[n_eligible >= min_n]
    if len(eligible) < min_chrs:
        return []
    filled = n_filled.reindex(eligible.index).fillna(0).astype("int64")
    rates = filled.astype("float64") / eligible.astype("float64")
    median_rate = float(rates.median())
    outliers = []
    for chr_val in rates.index:
        rate = float(rates.loc[chr_val])
        if (median_rate - rate) >= gap:
            outliers.append(
                {
                    "chr": chr_val,
                    "rate": rate,
                    "median_rate": median_rate,
                    "n_eligible": int(eligible.loc[chr_val]),
                    "n_filled": int(filled.loc[chr_val]),
                }
            )
    return outliers


def _warn_chr_assignment_outliers(
    sumstats: pd.DataFrame,
    to_assign_mask=None,
    log: "Log" = None,
    verbose: bool = True,
    vcf_path=None,
    min_n: int = _CHR_ASSIGN_MIN_N,
    min_chrs: int = _CHR_ASSIGN_MIN_CHRS,
    gap: float = _CHR_ASSIGN_RATE_GAP,
) -> list:
    """Warn when one chromosome's rsID assignment rate is an extreme outlier."""
    rsid, chrom = "rsID", "CHR"
    if log is None:
        log = Log()
    if to_assign_mask is None:
        return []
    if not getattr(to_assign_mask, "any", lambda: False)():
        return []
    eligible = sumstats.loc[to_assign_mask]
    if eligible.empty or chrom not in eligible.columns or rsid not in eligible.columns:
        return []
    n_eligible = eligible.groupby(chrom, sort=False).size()
    n_filled = (
        eligible[rsid].notna().groupby(eligible[chrom], sort=False).sum().astype("int64")
    )
    outliers = _chr_assignment_rate_outliers(
        n_eligible, n_filled, min_n=min_n, min_chrs=min_chrs, gap=gap
    )
    vcf = vcf_path if vcf_path else "<vcf>"
    hint = _TBI_REBUILD_HINT.format(vcf)
    for row in outliers:
        log.warning(
            f"Chromosome {row['chr']}: rsID assignment rate {row['rate']:.1%} "
            f"({row['n_filled']:,}/{row['n_eligible']:,}) is "
            f"{row['median_rate'] - row['rate']:.1%} below the median "
            f"{row['median_rate']:.1%} across chromosomes. This can indicate an "
            f"incomplete VCF index rather than variants missing from dbSNP. {hint}",
            verbose=verbose,
        )
    return outliers


@harmonize_step(
    start_to_msg="assign rsID from reference",
    finished_msg="assigning rsID from reference",
    start_cols=["CHR","POS","EA","NEA","STATUS"],
    start_function=".assign_rsid()",
    on_missing_cols="skip",
)
def _assign_rsid(
    sumstats: pd.DataFrame,
    *,
    path: str | None = None,
    vcf_path: str | None = None,
    tsv_path: str | None = None,
    lookup_path: str | None = None,
    convert_to_bcf: bool = False,
    strip_info: bool = True,
    threads: int = 6,
    extract_threads: int | None = None,
    overwrite: str = "empty",
    mapper: ChromosomeMapper | None = None,
    log: "Log",
    verbose: bool = True,
    log_run_plan: bool = True,
    cpu_tier: str | None = None,
    storage_profile: str | None = None,
    reuse_lookup: bool = True,
):
    """Assign rsIDs to GWAS summary statistics using reference data with allele matching and STATUS filtering.

    This function assigns rsIDs to a GWAS summary statistics DataFrame by matching variants against a reference
    VCF or TSV file. It performs allele-aware matching and applies STATUS-based filtering to determine which
    variants should be assigned rsIDs. The function handles various reference formats and allows control over
    overwrite behavior for existing rsID values.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame.
path : str or None, optional
    Path to reference file (VCF/BCF or TSV). Overrides `tsv_path`.
vcf_path : str or None, optional
    Path to VCF/BCF file. Overrides `path` and `tsv_path`.
tsv_path : str or None, optional
    Path to precomputed lookup TSV file. If not provided, generated from VCF.
reuse_lookup : bool, optional
    If True, reuse existing lookup TSV if available.
convert_to_bcf : bool, optional
    If True, convert VCF to BCF before processing.
strip_info : bool, optional
    If True, strip INFO fields when converting VCF to BCF.
threads : int, optional
    Number of threads for bcftools operations.
overwrite : str, optional
    Overwrite mode: "all", "invalid", or "empty". Determines which existing rsID values to overwrite.
    Default is "empty".
mapper : ChromosomeMapper, optional
    ChromosomeMapper instance to use for chromosome name conversion.
    If not provided, creates a default mapper with automatic format detection.
log : Log
    Log object for recording progress.
verbose : bool, optional
    If True, log detailed progress messages. Default is True.
Returns
-------
pd.DataFrame
    New DataFrame with the rsID column updated; the input is not modified.

Raises
------
    ValueError
        If required columns are missing in `sumstats` or invalid `overwrite` value is provided.
    FileNotFoundError
        If specified reference file is not found.

Notes
-----
    - The function first checks for required columns in `sumstats`.
    - STATUS filtering uses a regex pattern to identify variants eligible for rsID assignment.
    - Overwrite modes:
      * "all": overwrite all rsIDs for eligible variants
      * "invalid": overwrite only non-rsID formatted values (e.g., not matching "rs[0-9]+")
      * "empty": only fill missing rsID values
    - If `ref_mode` is "auto", the function determines whether to use VCF or TSV based on file extension.
"""
    rsid, chrom, pos = "rsID", "CHR", "POS"
    import os

    sumstats = sumstats.copy(deep=False)  # rsID is written below
    mapper = resolve_mapper(sumstats, mapper, log=log, verbose=verbose)
    path = None if path is None else str(path)
    vcf_path = None if vcf_path is None else str(vcf_path)
    tsv_path = None if tsv_path is None else str(tsv_path)
    lookup_path = None if lookup_path is None else str(lookup_path)

    # Ensure rsID exists
    if rsid not in sumstats.columns:
        sumstats[rsid] = pd.Series(pd.NA, dtype="string")

    total_before = len(sumstats)
    had_rsid_before = (~sumstats[rsid].isna()).sum()

    # ---------------------------
    # STATUS filter - optimized: compute once and reuse
    # ---------------------------
    # Match: digit 4 is 0 and digit 5 is 0-4
    from gwaslab.schema.status import status_match
    # Optimize: extract STATUS once and compute both conditions
    status_series = sumstats["STATUS"]
    digit4_match = status_match(status_series, 4, [0])
    digit5_match = status_match(status_series, 5, [0, 1, 2, 3, 4])
    standardized_normalized = digit4_match & digit5_match
    to_assign_mask = standardized_normalized

    # ---------------------------
    # Overwrite modes - optimized: early exit if no variants to assign
    # ---------------------------
    if overwrite == "all":
        sumstats.loc[to_assign_mask, rsid] = pd.NA
        # After setting to NA, count how many eligible variants need assignment
        variants_to_assign = (to_assign_mask & sumstats[rsid].isna()).sum()
    elif overwrite == "invalid":
        # Optimize: only convert to string for non-NA values that need checking
        rsid_series = sumstats[rsid]
        # For invalid check, only need to check non-NA values
        non_na_mask = rsid_series.notna()
        if non_na_mask.any():
            # Only convert non-NA values to string for regex matching
            rsid_str = rsid_series[non_na_mask].astype("string")
            invalid_mask = pd.Series(False, index=sumstats.index)
            invalid_mask[non_na_mask] = ~rsid_str.str.match(r"^rs[0-9]+$", na=False)
        else:
            invalid_mask = pd.Series(False, index=sumstats.index)
        sumstats.loc[to_assign_mask & invalid_mask, rsid] = pd.NA
        # After setting invalid ones to NA, count how many eligible variants need assignment
        variants_to_assign = (to_assign_mask & sumstats[rsid].isna()).sum()
    elif overwrite == "empty":
        # only fill missing → check which variants need assignment
        variants_to_assign = (to_assign_mask & sumstats[rsid].isna()).sum()
    else:
        raise ValueError("overwrite must be 'all', 'invalid', or 'empty'")

    need_assign_mask = to_assign_mask & sumstats[rsid].isna()

    # Early exit if no variants need assignment
    if variants_to_assign == 0:
        log.write(" -No variants need rsID assignment, skipping lookup...", verbose=verbose)
        had_rsid_after = (~sumstats[rsid].isna()).sum()
        log.write(" -rsID count: {} → {} / {}...".format(had_rsid_before, had_rsid_after, total_before), verbose=verbose)
        log.write(" -Finished assigning rsID from reference.", verbose=verbose)

        # Drop ALLELE_FLIPPED as it's an internal temporary column
        if "ALLELE_FLIPPED" in sumstats.columns:
            sumstats = sumstats.drop(columns=["ALLELE_FLIPPED"])

            return sumstats

    before_missing = sumstats[rsid].isna().sum()

    # ---------------------------
    # Determine lookup TSV - only if we have variants to assign
    # ---------------------------
    if vcf_path is not None:
        if is_vcf_file(vcf_path):
            ref_mode = "vcf/bcf"
            path_to_use = vcf_path
        else:
            ref_mode = "tsv"
            path_to_use = vcf_path
    elif path is not None:
        if is_vcf_file(path):
            ref_mode = "vcf/bcf"
            path_to_use = path
        else:
            ref_mode = "tsv"
            path_to_use = path
    else:
        ref_mode = "tsv"
        path_to_use = tsv_path

    log.write(" -Determining reference mode: {}...".format(ref_mode), verbose=verbose)

    if ref_mode == "tsv":
        # path_to_use is tsv
        if path_to_use is None or not os.path.exists(path_to_use):
            raise FileNotFoundError(f"Lookup TSV not found: {path_to_use}")
        log.write(" -Using TSV directly for lookup: {}...".format(path_to_use), verbose=verbose)
        lookup_tsv = path_to_use
        rm_tmp_lookup = False
    else:
        # path_to_use is vcf/bcf
        if convert_to_bcf:
            if len(path_to_use) < 4 or path_to_use[-4:] != ".bcf":
                log.write(" -Converting VCF to BCF (strip_info={})...".format(strip_info), verbose=verbose)
                path_to_use = _convert_vcf_to_bcf(path_to_use, threads=threads, strip=strip_info, log=log, verbose=verbose)
            else:
                log.write(" -Already bcf", verbose=verbose)

        log.write(" -Extracting new lookup TSV from: {}...".format(path_to_use), verbose=verbose)

        variants_needing_rsid = sumstats.loc[to_assign_mask & sumstats[rsid].isna(), [chrom, pos]].rename(
            columns={chrom: "CHR", pos: "POS"}
        )
        mapper.detect_reference_format(path_to_use)

        from gwaslab.harmonize.lookup_cache import resolve_lookup_for_vcf

        lookup_tsv, rm_tmp_lookup = resolve_lookup_for_vcf(
            vcf_path=path_to_use,
            targets=variants_needing_rsid,
            assign_cols=["rsID"],
            mapper=mapper,
            lookup_path=lookup_path,
            tsv_path=tsv_path,
            reuse_lookup=reuse_lookup,
            threads=threads,
            extract_threads=extract_threads,
            convert_to_bcf=convert_to_bcf,
            strip_info=strip_info,
            verbose=verbose,
            log=log,
            log_run_plan=log_run_plan,
        )

    from gwaslab.harmonize.lookup_cache import is_lookup_bundle, lookup_bundle_size_bytes

    if lookup_tsv and is_lookup_bundle(lookup_tsv):
        lookup_size = lookup_bundle_size_bytes(Path(lookup_tsv))
    else:
        lookup_size = os.path.getsize(lookup_tsv) if lookup_tsv and os.path.exists(lookup_tsv) else 0
    if log_run_plan:
        assign_plan = estimate_run_plan(
            "lookup_assign",
            target_variants=int(variants_needing_rsid.shape[0]) if ref_mode != "tsv" else int(to_assign_mask.sum()),
            sumstats_rows=len(sumstats),
            lookup_size_bytes=lookup_size,
            cpu_tier=cpu_tier,
            storage_profile_override=storage_profile,
        )
        write_run_plan(log, assign_plan, verbose=verbose)

    sumstats = _assign_from_lookup(
        sumstats=sumstats,
        lookup_table=lookup_tsv,
        assign_cols=("rsID",),   # function will map ID → rsID automatically
        verbose=verbose,
        log=log,
        rm_tmp_lookup=rm_tmp_lookup,
        mapper=mapper,
        reference_file=path_to_use if ref_mode == "vcf/bcf" else None,
    )

    after_missing = sumstats[rsid].isna().sum()
    filled = before_missing - after_missing

    had_rsid_after = (~sumstats[rsid].isna()).sum()

    log.write(" -Filled {} rsIDs...".format(filled), verbose=verbose)
    log.write(" -rsID count: {} → {} / {}...".format(had_rsid_before, had_rsid_after, total_before), verbose=verbose)
    if ref_mode == "vcf/bcf":
        _warn_chr_assignment_outliers(
            sumstats,
            to_assign_mask=need_assign_mask,
            log=log,
            verbose=verbose,
            vcf_path=path_to_use,
        )
    log.write(" -Finished assigning rsID from reference.", verbose=verbose)

    return sumstats

@harmonize_step(
    start_to_msg="annotate GWAS summary statistics",
    finished_msg="annotating GWAS summary statistics",
    start_cols=["CHR","POS","EA","NEA"],
    start_function=".annotate_sumstats()",
    on_missing_cols="skip",
)
def _annotate_sumstats(
    sumstats: pd.DataFrame,
    *,
    path: str | None = None,
    vcf_path: str | None = None,
    tsv_path: str | None = None,
    lookup_path: str | None = None,
    assign_cols=("rsID",),
    mapper: ChromosomeMapper | None = None,
    threads=6,
    extract_threads: int | None = None,
    reuse_lookup=True,
    convert_to_bcf=False,
    strip_info=True,
    verbose=True,
    log: Log,
    log_run_plan: bool = True,
    swapped_af_col: str | None = None,
):
    """Annotate GWAS summary statistics by assigning fields (e.g., rsID, AF)
    from a lookup table extracted from a VCF/BCF.

    Two modes:
      (1) If tsv_path exists and reuse_lookup=True → skip extraction.
      (2) Otherwise extract from VCF → create tsv_path → annotate.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame. Must contain CHR, POS, EA, NEA.
vcf_path : str or None
    Required if lookup table needs to be generated.
tsv_path : str
    Lookup table file (tsv or tsv.gz).
assign_cols : tuple[str]
    Columns to assign (e.g., ("rsID","AF")).
mapper : ChromosomeMapper, optional
    ChromosomeMapper instance to use for chromosome name conversion.
    If not provided, creates a default mapper with automatic format detection.
threads : int
    bcftools threads.
    chrom, pos, ea, nea : str
    Column names in sumstats.
reuse_lookup : bool
    If True, reuse lookup if exists.
Returns
-------
sumstats : pd.DataFrame
tsv_path : str
"""
    chrom, pos = "CHR", "POS"
    import os

    sumstats = sumstats.copy(deep=False)  # annotation columns are written below
    mapper = resolve_mapper(sumstats, mapper, log=log, verbose=verbose)
    path = None if path is None else str(path)
    vcf_path = None if vcf_path is None else str(vcf_path)
    tsv_path = None if tsv_path is None else str(tsv_path)
    lookup_path = None if lookup_path is None else str(lookup_path)

    # ----------------------------------------------
    # Initialize ALLELE_FLIPPED column early (before early exit check)
    # ----------------------------------------------
    # Initialize ALLELE_FLIPPED column to track which variants had swapped alleles
    # This must be done before the early exit check to ensure it's always present
    if "ALLELE_FLIPPED" not in sumstats.columns:
        sumstats["ALLELE_FLIPPED"] = False
        log.write(f" -Initialized ALLELE_FLIPPED column (early initialization)", verbose=verbose)
    if swapped_af_col is not None and swapped_af_col not in sumstats.columns:
        sumstats[swapped_af_col] = pd.NA

    # ----------------------------------------------
    # Early check: determine which columns need annotation
    # ----------------------------------------------
    # Initialize missing columns and check which need annotation
    cols_to_assign = []
    for col in assign_cols:
        if col not in sumstats.columns:
            sumstats[col] = pd.NA
            cols_to_assign.append(col)
        elif sumstats[col].isna().any():
            # Column exists but has missing values
            cols_to_assign.append(col)

    # Early exit if no columns need annotation
    # However, we still need to check for ALLELE_FLIPPED if it's all False
    # (meaning it was just initialized and hasn't been set based on matching yet)
    if not cols_to_assign:
        # Check if ALLELE_FLIPPED needs to be set based on matching
        # If ALLELE_FLIPPED exists but is all False, we should still do matching
        # to determine which variants are flipped
        need_flip_check = (
            "ALLELE_FLIPPED" in sumstats.columns and
            sumstats["ALLELE_FLIPPED"].fillna(False).sum() == 0 and
            sumstats["ALLELE_FLIPPED"].notna().all()
        )
        if not need_flip_check:
            log.write(" -All annotation columns already present, skipping annotation...", verbose=verbose)
            return sumstats
        else:
            log.write(" -All annotation columns already present, but checking for allele flips...", verbose=verbose)
            # Continue to matching logic to set ALLELE_FLIPPED
            # We'll skip annotation updates but still do matching
            # Set a flag to indicate we only need to update ALLELE_FLIPPED, not annotation columns
            only_update_flip = True

    # ----------------------------------------------
    # Step 1 — reuse or extract lookup table
    # ----------------------------------------------
    if vcf_path is not None:
        if is_vcf_file(vcf_path):
            ref_mode = "vcf/bcf"
            path_to_use = vcf_path
        else:
            ref_mode = "tsv"
            path_to_use = vcf_path
    elif path is not None:
        if is_vcf_file(path):
            ref_mode = "vcf/bcf"
            path_to_use = path
        else:
            ref_mode = "tsv"
            path_to_use = path
    else:
        ref_mode = "tsv"
        path_to_use = tsv_path

    log.write(" -Annotating {} from {}".format(",".join(assign_cols), path_to_use if path_to_use else "lookup"))
    log.write(" -Determining reference mode: {}...".format(ref_mode), verbose=verbose)

    if ref_mode == "tsv":
        # path_to_use is tsv
        if path_to_use is None or not os.path.exists(path_to_use):
            raise FileNotFoundError(f"Lookup TSV not found: {path_to_use}")
        log.write(" -Using TSV directly for lookup: {}...".format(path_to_use), verbose=verbose)
        lookup_tsv = path_to_use
        rm_tmp_lookup = False
    else:
        # path_to_use is vcf/bcf
        if convert_to_bcf:
            # Fix: use proper string check instead of indexing
            if len(path_to_use) < 4 or path_to_use[-4:] != ".bcf":
                log.write(" -Converting VCF to BCF (strip_info={})...".format(strip_info), verbose=verbose)
                path_to_use = _convert_vcf_to_bcf(path_to_use, threads=threads, strip=strip_info, log=log, verbose=verbose)
            else:
                log.write(" -Already bcf", verbose=verbose)

        assign_cols_list = list(assign_cols)
        missing_mask = sumstats[assign_cols_list].isna().any(axis=1)
        if missing_mask.any():
            variants_needing_annotation = sumstats.loc[missing_mask, [chrom, pos]].rename(
                columns={chrom: "CHR", pos: "POS"}
            )
        else:
            variants_needing_annotation = sumstats[[chrom, pos]].rename(
                columns={chrom: "CHR", pos: "POS"}
            )

        mapper.detect_reference_format(path_to_use)

        from gwaslab.harmonize.lookup_cache import resolve_lookup_for_vcf

        lookup_tsv, rm_tmp_lookup = resolve_lookup_for_vcf(
            vcf_path=path_to_use,
            targets=variants_needing_annotation,
            assign_cols=assign_cols_list,
            mapper=mapper,
            lookup_path=lookup_path,
            tsv_path=tsv_path,
            reuse_lookup=reuse_lookup,
            threads=threads,
            extract_threads=extract_threads,
            convert_to_bcf=convert_to_bcf,
            strip_info=strip_info,
            verbose=verbose,
            log=log,
            log_run_plan=log_run_plan,
        )

    # ----------------------------------------------
    # Step 2 — assign annotation fields
    # ----------------------------------------------
    ref_for_lookup = path_to_use if ref_mode == "vcf/bcf" else None
    sumstats = _assign_from_lookup(
        sumstats     = sumstats,
        lookup_table = lookup_tsv,
        assign_cols  = assign_cols,
        log          = log,
        verbose      = verbose,
        rm_tmp_lookup=rm_tmp_lookup,
        mapper       = mapper,
        reference_file=ref_for_lookup,
        swapped_af_col=swapped_af_col,
    )

    return sumstats
