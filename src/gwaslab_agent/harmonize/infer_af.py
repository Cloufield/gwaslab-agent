"""L2 harmonize: strand inference from allele frequencies (sweep lookup of a reference VCF)."""
import pandas as pd
import numpy as np
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.status import is_status, write_status
from gwaslab_agent.harmonize.assign_rsid import _annotate_sumstats
from gwaslab_agent.harmonize.harmonize import INDEL_SWAPPED_AF_COL
from gwaslab_agent.harmonize.harmonize import _indel_outcome_from_two_records_vec
from gwaslab_agent.harmonize.steps import resolve_mapper
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.schema.dtypes import categorical_str_len

# Epsilon for floating point precision in frequency comparisons
# Used to handle floating point precision issues when comparing MAF values at threshold
FREQ_COMPARISON_EPSILON = 1e-6

#: STATUS fields of each outcome code for an indel whose orientation is read from panel allele
#: frequencies (align ambiguous): 3 forward, 6 reverse, 7 ambiguous, 8 not usable.
_INDEL_V5 = {
    3: dict(align="match", source="panel_af", strand="not_applicable", panel="concordant"),
    6: dict(align="flip", source="panel_af", strand="not_applicable", panel="concordant"),
    7: dict(strand="not_applicable", panel="found"),
    8: dict(strand="maf_too_high"),
}


def _block_unaligned(sumstats: pd.DataFrame, mask, log: Log) -> None:
    """Palindromic SNPs whose alignment is not settled: STATUS strand ``blocked``, logged."""
    n = int(mask.sum())
    if n:
        log.write(f" -Palindromic SNPs skipped because NEA is not aligned to REF (strand blocked): {n}")
        write_status(sumstats, mask, strand="blocked")


def _infer_strand_with_annotation(
    sumstats: pd.DataFrame,
    *,
    path: str | None = None,
    vcf_path: str | None = None,
    tsv_path: str | None = None,
    assign_cols: tuple = ("AF",),
    mapper: ChromosomeMapper | None = None,
    threads: int = 6,
    extract_threads: int | None = None,
    reuse_lookup: bool = True,
    convert_to_bcf: bool = False,
    strip_info: bool = True,
    raf: str = "RAF",
    flipped_col: str = "ALLELE_FLIPPED",
    strand_col: str = "STRAND",
    maf_threshold: float = 0.40,
    ref_maf_threshold: float = 0.40,
    daf_tolerance: float = 0.20,
    log: "Log",
    log_run_plan: bool = True,
) -> pd.DataFrame:
    """Annotate summary statistics with reference allele frequency and infer strand orientation.

    This function performs a two-step process:
    1. **Annotation**: Annotates summary statistics with reference allele frequency (RAF) from a
       reference VCF/BCF or TSV file using `_annotate_sumstats`. The RAF is stored in a column
       (default: "RAF") for use in strand inference.
    2. **Strand Inference**: Infers strand orientation for palindromic SNPs and indels using the
       annotated RAF and effect allele frequency (EAF) from the sumstats using `_infer_strand`.

    The function determines strand orientation by comparing EAF (from sumstats) with RAF (from
    reference) to identify whether variants are on the forward (+) or reverse (-) strand. This
    is particularly important for palindromic SNPs (A/T, G/C) and indels where strand orientation
    cannot be determined from alleles alone.

    **STATUS fields written** (docs/StatusCode.md):
    - Non-palindromic SNPs: ``strand`` ``not_applicable``
    - Palindromic SNPs: ``strand`` ``forward`` or ``reverse`` (``flip_allele_stats`` flips the
      statistics and sets ``fixed`` ``strand_flipped``), ``maf_too_high`` above the thresholds
    - Indels (align ``ambiguous``): ``align`` ``match`` or ``flip`` with ``source`` ``panel_af``
      and ``panel`` ``concordant``; ``panel`` ``found`` when DAF-ambiguous
    - Variants not found in the reference: ``strand`` ``not_in_panel``, ``panel`` ``not_found``
    - Variants not checked keep ``strand`` ``unchecked``

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame. Must contain columns: CHR, POS, EA, NEA, EAF, STATUS.
path : str or None, optional
    Path to reference file (VCF/BCF or TSV). If provided, overrides `tsv_path`.
    The function will automatically detect the file format.
vcf_path : str or None, optional
    Path to VCF/BCF file. If provided, overrides both `path` and `tsv_path`.
tsv_path : str or None, optional
    Path to precomputed lookup TSV file. If not provided and `vcf_path` is given,
    a lookup table will be generated from the VCF/BCF file.
assign_cols : tuple or str, default ("AF",)
    Column names to extract from reference file during annotation. The first column
    will be renamed to `raf` (default: "RAF") for use in strand inference.
mapper : ChromosomeMapper, optional
    ChromosomeMapper instance to use for chromosome name conversion; a default mapper
    with the notation detected from ``sumstats`` when omitted.
threads : int, default 6
    Number of threads for parallel processing during annotation and lookup table generation.
reuse_lookup : bool, default True
    If True, reuse existing lookup table TSV file if found. If False, regenerate from VCF/BCF.
convert_to_bcf : bool, default False
    If True, convert VCF to BCF format for faster processing. Note: `strip_info` will be
    set to False if converting to BCF (INFO fields are needed for AF extraction).
strip_info : bool, default True
    If True, strip INFO fields from VCF during lookup table generation to reduce file size.
    Set to False if INFO fields are needed for other purposes.
raf : str, default "RAF"
    Column for the panel frequency of EA (float64). The ALT AF of a record matched in swapped
    order (REF=EA, ALT=NEA) is stored as 1 − AF.
flipped_col : str, default "ALLELE_FLIPPED"
    Temporary column set by the annotation: True where the panel record matched in swapped
    order (REF=EA, ALT=NEA). Dropped before return.
strand_col : str, default "STRAND"
    String column with the strand orientation ('+' forward, '-' reverse, '?' unknown, missing
    when not inferred). Created if it doesn't exist.
maf_threshold : float, default 0.40
    Maximum minor allele frequency threshold for palindromic SNPs. Palindromic SNPs with
    MAF > threshold in either EAF or RAF will be excluded from strand determination and
    assigned STATUS ``strand`` ``maf_too_high``. Higher values allow more variants to be processed,
    but may reduce accuracy for ambiguous cases.
ref_maf_threshold : float, default 0.40
    Maximum minor allele frequency threshold for reference allele frequency (RAF). Used as
    an additional filter for palindromic SNPs. Variants with MAF(RAF) > threshold will be
    excluded from strand determination.
daf_tolerance : float, default 0.20
    Difference in allele frequency tolerance for indels. For indels, the function compares
    |EAF - RAF| (forward) and |EAF - (1 - RAF)| (reverse). If the difference is within
    `daf_tolerance`, the strand is assigned. If both differences are within tolerance or
    both exceed tolerance, the indel is marked as indistinguishable (STATUS ``panel`` ``found``).
log : Log
    Logging object for recording process information.
Returns
-------
pd.DataFrame
    New DataFrame with RAF and STRAND columns and updated STATUS.

Notes
-----
    - This function requires the sumstats to have been harmonized (STATUS codes present) and
      to have EAF values for variants of interest.
    - The function uses optimized bulk lookup methods for faster processing compared to
      per-variant VCF queries.
    - For palindromic SNPs, strand inference is only performed if MAF can be reliably
      determined from EAF alone (EAF < maf_threshold OR EAF > 1 - maf_threshold).
    - The function automatically handles chromosome name mapping using ChromosomeMapper.
    - Lookup tables are cached as TSV files for faster subsequent runs when `reuse_lookup=True`.

    See Also
    --------
    _annotate_sumstats : Function that performs the annotation step.
    _infer_strand : Function that performs the strand inference step.
"""
    mapper = resolve_mapper(sumstats, mapper, log=log)
    path = None if path is None else str(path)
    vcf_path = None if vcf_path is None else str(vcf_path)
    tsv_path = None if tsv_path is None else str(tsv_path)

    # Normalize assign_cols parameter to tuple format
    if isinstance(assign_cols, str):
        assign_cols = tuple([assign_cols])
    elif isinstance(assign_cols, list):
        assign_cols = tuple(assign_cols)
    else:
        assign_cols = tuple(assign_cols)

    if convert_to_bcf:  # INFO fields are needed for AF extraction
        strip_info = False

    source_col = assign_cols[0] if assign_cols else None
    # Step 1: Annotate sumstats with reference allele frequency (RAF)
    annotated_sumstats = _annotate_sumstats(
        sumstats=sumstats.copy(deep=False),
        path=path,
        vcf_path=vcf_path,
        tsv_path=tsv_path,
        assign_cols=assign_cols,
        mapper=mapper,
        threads=threads,
        extract_threads=extract_threads,
        reuse_lookup=reuse_lookup,
        convert_to_bcf=convert_to_bcf,
        strip_info=strip_info,
        log=log,
        log_run_plan=log_run_plan,
        swapped_af_col=INDEL_SWAPPED_AF_COL,
    )

    _keep_prefilled_orientation(annotated_sumstats, sumstats, source_col, flipped_col)
    # Rename annotated column to RAF (if different from source column name)
    if source_col is not None and source_col in annotated_sumstats.columns and source_col != raf:
        log.write(" -Renaming {} in reference to {} in Sumstats".format(source_col, raf))
        # Drop target column if it exists to avoid conflicts
        if raf in annotated_sumstats.columns:
            annotated_sumstats = annotated_sumstats.drop(columns=[raf])
        annotated_sumstats = annotated_sumstats.rename(columns={source_col: raf})

    # Step 2: Infer strand orientation using EAF and RAF
    log.write(" -[Match and fill] Inferring strand from the reference frequencies")
    result = _infer_strand(
        sumstats=annotated_sumstats,
        raf=raf,  # The AF column added by annotation
        flipped_col=flipped_col,
        strand_col=strand_col,
        maf_threshold=maf_threshold,
        ref_maf_threshold=ref_maf_threshold,
        daf_tolerance=daf_tolerance,
        raf_swapped_col=INDEL_SWAPPED_AF_COL,
        log=log,
    )

    # Remove temporary ALLELE_FLIPPED column (used internally for strand inference)
    if "ALLELE_FLIPPED" in result.columns:
        result = result.drop(columns=["ALLELE_FLIPPED"])
    if INDEL_SWAPPED_AF_COL in result.columns:
        result = result.drop(columns=[INDEL_SWAPPED_AF_COL])

    return result


def _keep_prefilled_orientation(annotated: pd.DataFrame, sumstats: pd.DataFrame, source_col, flipped_col) -> None:
    """Values already in the source column are not looked up again: take them as EA-oriented."""
    if source_col not in sumstats.columns or flipped_col not in annotated.columns:
        return
    pre_filled = sumstats[source_col].notna().to_numpy()
    if pre_filled.any():
        annotated[flipped_col] = annotated[flipped_col].fillna(False).astype(bool).to_numpy() & ~pre_filled


def _orient_raf_to_ea(sumstats: pd.DataFrame, raf: str, flipped_col: str) -> np.ndarray:
    """Make ``raf`` the panel frequency of EA (float64) in place; return the swapped-match mask.

    The annotation stores the ALT AF of the matched panel record. A record matched in swapped
    order (REF=EA, ALT=NEA; ``flipped_col`` True) gives the NEA frequency, so its RAF is 1 − AF,
    as in ``check_af``.
    """
    raf_values = pd.to_numeric(sumstats[raf], errors="coerce").astype("float64")
    flipped = sumstats[flipped_col].fillna(False).astype(bool).to_numpy()
    sumstats[raf] = raf_values.where(~flipped, 1.0 - raf_values)
    return flipped

def _infer_strand(
    sumstats: pd.DataFrame,
    *,
    raf: str = "RAF",
    flipped_col: str = "ALLELE_FLIPPED",
    strand_col: str = "STRAND",
    log: "Log",
    maf_threshold: float = 0.40,
    ref_maf_threshold: float = 0.40,
    daf_tolerance: float = 0.20,
    raf_swapped_col: str | None = None
) -> pd.DataFrame:
    """Infer strand orientation for palindromic SNPs and indels using allele frequencies.

    This function determines strand orientation (forward `+` or reverse `-`) for variants where
    strand cannot be determined from alleles alone. It uses effect allele frequency (EAF) from
    the sumstats and reference allele frequency (RAF) from a reference file to infer strand.

    **Workflow:**

    1. **Non-Palindromic SNPs**: Single-character alleles that are NOT palindromic pairs
       (A/T, T/A, G/C, C/G). These get STATUS ``strand`` ``not_applicable``.

    2. **Palindromic SNPs**: Single-character alleles that ARE palindromic pairs (A/T, T/A, G/C, C/G).
       - Only processes variants with ``align`` ``match`` (not by panel AF) and an unknown strand.
       - Filters by MAF threshold: Only processes if MAF(EAF) ≤ maf_threshold AND MAF(RAF) ≤ ref_maf_threshold.
       - Compares |EAF - RAF| (forward) vs |EAF - (1 - RAF)| (reverse).
       - Assigns forward strand (`+`) if forward difference ≤ reverse difference, else reverse (`-`).
       - STATUS ``strand``: ``forward``, ``reverse`` (needs flip), ``maf_too_high``, ``not_in_panel``.

    3. **Indels**: Variants with alleles longer than 1 character.
       - Only processes variants with ``align`` ``ambiguous`` (indel orientation not known).
       - Filters by MAF threshold: Only processes if MAF(EAF) ≤ maf_threshold AND MAF(RAF) ≤ ref_maf_threshold.
       - Compares |EAF - RAF| (forward) vs |EAF - (1 - RAF)| (reverse) with `daf_tolerance`.
       - Assigns forward strand (`+`) if |EAF - RAF| ≤ daf_tolerance, else checks reverse.
       - Assigns reverse strand (`-`) if |EAF - (1 - RAF)| ≤ daf_tolerance AND forward not within tolerance.
       - STATUS: ``align`` ``match`` (forward) or ``flip`` (reverse, needs flip) with ``source``
         ``panel_af``; ``panel`` ``found`` when DAF-ambiguous; ``strand`` ``not_in_panel`` or
         ``maf_too_high`` otherwise.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics DataFrame. Must contain columns: CHR, POS, EA, NEA, EAF, RAF,
    ALLELE_FLIPPED, and STATUS.
raf : str, default "RAF"
    Column with the ALT AF of the matched panel record (typically annotated by
    `_annotate_sumstats`). Rewritten as the panel frequency of EA (float64): 1 − AF where
    `flipped_col` is True.
flipped_col : str, default "ALLELE_FLIPPED"
    Column, True where the panel record matched in swapped order (REF=EA, ALT=NEA). Such a
    record's AF is the NEA frequency. For an indel it is the swapped candidate only (no direct
    record) in the two-record comparison.
strand_col : str, default "STRAND"
    String column with the strand orientation ('+' forward, '-' reverse, '?' unknown, missing
    when not inferred). Created if it doesn't exist.
maf_threshold : float, default 0.40
    Maximum minor allele frequency threshold for palindromic SNPs. Palindromic SNPs with
    MAF > threshold in EAF get STATUS ``strand`` ``maf_too_high`` (cannot infer).
    Higher values allow more variants to be processed but may reduce accuracy.
ref_maf_threshold : float, default 0.40
    Maximum minor allele frequency threshold for reference allele frequency (RAF). Used as
    an additional filter for both palindromic SNPs and indels. Variants with MAF(RAF) >
    threshold will be excluded from strand determination.
daf_tolerance : float, default 0.20
    Difference in allele frequency tolerance for indels. For indels, compares |EAF - RAF|
    (forward) and |EAF - (1 - RAF)| (reverse). If the difference is within `daf_tolerance`,
    the strand is assigned. If both differences exceed tolerance,
    the indel is marked as indistinguishable (STATUS ``panel`` ``found``).
log : Log
    Logging object for recording process information.
Returns
-------
pd.DataFrame
    Updated summary statistics DataFrame with:
    - `strand_col`: Strand orientation ('+', '-', or '?')
    - STATUS: ``strand``, ``panel`` and (indels) ``align`` / ``source`` from the inference
    - `flipped_col`: Removed (if present) as it's no longer needed after inference

Notes
-----
    - This function requires RAF to be pre-annotated (typically by `_annotate_sumstats` or
      `_infer_strand_with_annotation`).
    - The function only processes variants whose strand is not known yet (STATUS ``strand``).
    - For palindromic SNPs, strand inference is only performed if MAF can be reliably determined
      from EAF alone (EAF < maf_threshold OR EAF > 1 - maf_threshold) before checking RAF.
    - The function uses vectorized operations for efficient processing of large datasets.
    - STATUS codes are Int64 (schema invariant, ARCHITECTURE.md §5.4).

    See Also
    --------
    _infer_strand_with_annotation : Function that annotates RAF and then calls this function.
    _annotate_sumstats : Function that annotates RAF from reference file.
"""
    chrom, pos, ea, nea, eaf, status_col = "CHR", "POS", "EA", "NEA", "EAF", "STATUS"

    sumstats = sumstats.copy(deep=False)  # STRAND and STATUS are written below
    required_cols = [chrom, pos, ea, nea, eaf, raf, flipped_col]
    missing_cols = [col for col in required_cols if col not in sumstats.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    na_counts = {}
    for col in [flipped_col, eaf, raf]:
        na_count = sumstats[col].isna().sum()
        if na_count > 0:
            na_counts[col] = na_count
            log.write(" -WARNING: {} variants have NA in {} column...".format(na_count, col))

    flipped = _orient_raf_to_ea(sumstats, raf, flipped_col)

    # Initialize strand column if not present ("+", "-", "?" or missing)
    if strand_col not in sumstats.columns:
        sumstats[strand_col] = pd.Series(pd.NA, index=sumstats.index, dtype="string")
        log.write(" -Initialized new {} column...".format(strand_col))
    else:
        sumstats[strand_col] = sumstats[strand_col].astype("string")
        existing_strand_count = sumstats[strand_col].notna().sum()
        log.write(" -Found existing {} column with {} non-NA values...".format(strand_col, existing_strand_count))

    ea_series = sumstats[ea]
    nea_series = sumstats[nea]
    ea_valid = ea_series.notna() & (ea_series != ".")
    nea_valid = nea_series.notna() & (nea_series != ".")
    both_alleles_valid = ea_valid & nea_valid

    ea_len = categorical_str_len(ea_series)
    nea_len = categorical_str_len(nea_series)
    both_single_char = (ea_len == 1) & (nea_len == 1)
    valid_snp_mask = both_alleles_valid & both_single_char

    # Palindromic SNPs (A/T, T/A, G/C, C/G) look the same on both strands
    palindromic_pairs = (
        ((ea_series == "A") & (nea_series == "T")) |
        ((ea_series == "T") & (nea_series == "A")) |
        ((ea_series == "G") & (nea_series == "C")) |
        ((ea_series == "C") & (nea_series == "G"))
    )
    palindromic_mask = palindromic_pairs & valid_snp_mask

    # Non-palindromic SNPs: strand is unambiguous (not_applicable)
    non_palindromic_mask = valid_snp_mask & ~palindromic_mask
    if non_palindromic_mask.any():
        write_status(sumstats, non_palindromic_mask, strand="not_applicable")

    valid_palindromic_mask = palindromic_mask

    # Pre-compute frequency series and validity masks for efficient processing
    eaf_notna = sumstats[eaf].notna()
    raf_notna = sumstats[raf].notna()
    eaf_series = sumstats[eaf]
    raf_series = sumstats[raf]

    # Step 1: Filter palindromic SNPs by MAF threshold (based on EAF alone)
    # For palindromic SNPs, we can only infer strand if MAF is clearly defined
    # MAF can be inferred if: EAF <= maf_threshold OR EAF >= (1 - maf_threshold)
    # If MAF is between threshold and (1-threshold), strand cannot be reliably inferred
    if valid_palindromic_mask.any():
        palindromic_with_eaf = valid_palindromic_mask & eaf_notna
        if palindromic_with_eaf.any():
            eaf_values = eaf_series[palindromic_with_eaf]
            # Check if MAF can be determined from EAF: either minor or major allele is clear
            maf_can_infer = (eaf_values <= maf_threshold + FREQ_COMPARISON_EPSILON) | (eaf_values >= 1 - maf_threshold - FREQ_COMPARISON_EPSILON)

            # Variants where MAF cannot be inferred (ambiguous frequency) -> strand maf_too_high
            maf_cannot_infer_local = ~maf_can_infer
            maf_cannot_infer_mask = pd.Series(False, index=sumstats.index)
            maf_cannot_infer_mask.loc[palindromic_with_eaf] = maf_cannot_infer_local.values

            if maf_cannot_infer_mask.any():
                sumstats.loc[maf_cannot_infer_mask, strand_col] = "?"
                write_status(sumstats, maf_cannot_infer_mask, strand="maf_too_high")
                # Exclude these from further processing
                valid_palindromic_mask = valid_palindromic_mask & ~maf_cannot_infer_mask

    # Step 2: Filter to palindromic SNPs with unknown strand status
    # palindromic SNPs aligned by the reference genome whose strand is not known yet
    if status_col in sumstats.columns:
        status_series = sumstats[status_col]
        # NEA aligned to REF by the genome (not by panel AF) and strand not yet known
        aligned = is_status(status_series, align="match") & ~is_status(status_series, source="panel_af")
        unknown_palindromic_mask = aligned & is_status(
            status_series, strand=["unchecked", "not_in_panel", "blocked", "af_missing"])
        _block_unaligned(sumstats, valid_palindromic_mask & ~aligned
                         & is_status(status_series, strand=["unchecked", "blocked"]), log)
        valid_palindromic_mask = valid_palindromic_mask & unknown_palindromic_mask
    else:
        log.write(" -WARNING: STATUS column '{}' not found, cannot filter by strand status...".format(status_col))

    # Step 3: Infer strand for palindromic SNPs using EAF and RAF comparison
    if valid_palindromic_mask.any():
        # Require both EAF and RAF to be available for comparison
        valid_palindromic_with_af_mask = valid_palindromic_mask & eaf_notna & raf_notna

        if valid_palindromic_with_af_mask.any():
            # Filter by MAF threshold: both EAF and RAF must have MAF <= threshold
            # This ensures frequencies are unambiguous enough for reliable inference
            eaf_values = eaf_series[valid_palindromic_with_af_mask]
            raf_values = raf_series[valid_palindromic_with_af_mask]
            maf_eaf = np.minimum(eaf_values, 1 - eaf_values)
            maf_raf = np.minimum(raf_values, 1 - raf_values)
            maf_mask_local = (maf_eaf <= maf_threshold + FREQ_COMPARISON_EPSILON) & (maf_raf <= ref_maf_threshold + FREQ_COMPARISON_EPSILON)

            # Map mask back to full index
            maf_mask = pd.Series(False, index=sumstats.index)
            maf_mask.loc[valid_palindromic_with_af_mask] = maf_mask_local.values
            valid_palindromic_with_af_mask = valid_palindromic_with_af_mask & maf_mask

        if valid_palindromic_with_af_mask.any():
            # Compare EAF with RAF to determine strand orientation
            # Forward strand: EAF should match RAF (same strand)
            # Reverse strand: EAF should match (1 - RAF) (opposite strand, alleles flipped)
            eaf_subset = eaf_series[valid_palindromic_with_af_mask]
            raf_subset = raf_series[valid_palindromic_with_af_mask]
            af_diff_forward = np.abs(eaf_subset - raf_subset)
            af_diff_reverse = np.abs(eaf_subset - (1 - raf_subset))

            # Assign forward strand if EAF is closer to RAF than to (1-RAF)
            forward_palindromic = af_diff_forward <= af_diff_reverse

            # Map results back to full index
            forward_palindromic_full = pd.Series(False, index=sumstats.index)
            forward_palindromic_full.loc[valid_palindromic_with_af_mask] = forward_palindromic.values
            forward_mask = valid_palindromic_with_af_mask & forward_palindromic_full
            reverse_mask = valid_palindromic_with_af_mask & ~forward_palindromic_full

            # forward strand
            if forward_mask.any():
                sumstats.loc[forward_mask, strand_col] = "+"
                write_status(sumstats, forward_mask, strand="forward")

            # reverse strand (flip_allele_stats flips the statistics)
            if reverse_mask.any():
                sumstats.loc[reverse_mask, strand_col] = "-"
                write_status(sumstats, reverse_mask, strand="reverse")

        # Step 4: Handle remaining palindromic SNPs that couldn't be processed
        if valid_palindromic_mask.any():
            # Category 1: Variants with both EAF and RAF but filtered out by MAF threshold
            maf_exceed_mask = valid_palindromic_mask & eaf_notna & raf_notna
            if 'valid_palindromic_with_af_mask' in locals() and valid_palindromic_with_af_mask.any():
                maf_exceed_mask = maf_exceed_mask & ~valid_palindromic_with_af_mask

                # Sub-category 1a: MAF(RAF) > ref_maf_threshold -> strand maf_too_high
                if maf_exceed_mask.any():
                    raf_exceed_values = raf_series[maf_exceed_mask]
                    maf_raf_exceed = np.minimum(raf_exceed_values, 1 - raf_exceed_values)
                    maf_raf_exceed_bool = maf_raf_exceed > ref_maf_threshold + FREQ_COMPARISON_EPSILON
                    maf_raf_exceed_mask = pd.Series(False, index=sumstats.index)
                    maf_raf_exceed_mask.loc[maf_exceed_mask] = maf_raf_exceed_bool.values

                    if maf_raf_exceed_mask.any():
                        sumstats.loc[maf_raf_exceed_mask, strand_col] = "?"
                        write_status(sumstats, maf_raf_exceed_mask, strand="maf_too_high")
                        maf_exceed_mask = maf_exceed_mask & ~maf_raf_exceed_mask

            # Category 2: Variants checked but not found in reference (EAF present, RAF missing) -> strand not_in_panel
            checked_but_not_found_mask = valid_palindromic_mask & eaf_notna & ~raf_notna

            # Category 3: Variants with MAF(EAF) > threshold but MAF(RAF) <= threshold -> strand maf_too_high
            # (These passed RAF check but failed EAF check)
            if maf_exceed_mask.any():
                sumstats.loc[maf_exceed_mask, strand_col] = "?"
                write_status(sumstats, maf_exceed_mask, strand="maf_too_high")

            # variants not found in the reference: strand not_in_panel
            if checked_but_not_found_mask.any():
                sumstats.loc[checked_but_not_found_mask, strand_col] = "?"
                write_status(sumstats, checked_but_not_found_mask, strand="not_in_panel", panel="not_found")

    # Process indels: variants with multi-character alleles
    # Use pre-computed length masks to identify indels
    indel_mask = (ea_len > 1) | (nea_len > 1)
    valid_indel_mask = indel_mask & both_alleles_valid

    # Filter to indels with unknown strand status
    # indels whose orientation is not known yet (align ambiguous)
    if status_col in sumstats.columns:
        if 'status_series' not in locals():
            status_series = sumstats[status_col]
        # indels with both alleles on the genome whose orientation is not yet known
        unknown_indel_mask = is_status(status_series, align="ambiguous") & (
            is_status(status_series, strand="unchecked")
            | ~is_status(status_series, panel=["concordant", "discordant", "found"]))
        valid_indel_mask = valid_indel_mask & unknown_indel_mask
    else:
        log.write(" -WARNING: STATUS column '{}' not found, cannot filter by strand status...".format(status_col))

    # Infer strand for indels using EAF and RAF comparison with tolerance
    # Only process indels found in reference (RAF available)
    if valid_indel_mask.any():
        # Require both EAF and RAF to be available
        valid_indel_with_af_mask = valid_indel_mask & eaf_notna & raf_notna

        if valid_indel_with_af_mask.any():
            # Filter by MAF threshold: both EAF and RAF must have MAF <= threshold
            eaf_values = eaf_series[valid_indel_with_af_mask]
            raf_values = raf_series[valid_indel_with_af_mask]
            maf_eaf = np.minimum(eaf_values, 1 - eaf_values)
            maf_raf = np.minimum(raf_values, 1 - raf_values)
            maf_mask_local = (maf_eaf <= maf_threshold + FREQ_COMPARISON_EPSILON) & (maf_raf <= ref_maf_threshold + FREQ_COMPARISON_EPSILON)

            # Map mask back to full index
            maf_mask = pd.Series(False, index=sumstats.index)
            maf_mask.loc[valid_indel_with_af_mask] = maf_mask_local.values
            valid_indel_with_af_mask = valid_indel_with_af_mask & maf_mask

            # Track ambiguous indels (both forward and reverse differences exceed tolerance)
            ambiguous_indel_mask_full = pd.Series(False, index=sumstats.index)
            two_record_mask = pd.Series(False, index=sumstats.index)
            if raf_swapped_col is not None and raf_swapped_col in sumstats.columns:
                two_record_mask = valid_indel_with_af_mask & sumstats[raf_swapped_col].notna()
            one_record_mask = valid_indel_with_af_mask & ~two_record_mask

            if two_record_mask.any():
                # A swapped-only match has no direct record: its AF is the swapped candidate only.
                direct_af = np.array(raf_series[two_record_mask], dtype=float)
                direct_af[flipped[two_record_mask.to_numpy()]] = np.nan
                outcomes = _indel_outcome_from_two_records_vec(
                    direct_af,
                    sumstats.loc[two_record_mask, raf_swapped_col].to_numpy(dtype=float),
                    eaf_series[two_record_mask].to_numpy(dtype=float),
                    daf_tolerance,
                    ref_maf_threshold,
                )
                outcome_series = pd.Series(outcomes, index=sumstats.index[two_record_mask])
                for outcome, strand_value in ((3, "+"), (6, "-"), (7, "?"), (8, "?")):
                    outcome_mask = pd.Series(False, index=sumstats.index)
                    hit = outcome_series[outcome_series == outcome].index
                    if len(hit) == 0:
                        continue
                    outcome_mask.loc[hit] = True
                    sumstats.loc[outcome_mask, strand_col] = strand_value
                    write_status(sumstats, outcome_mask, **_INDEL_V5[outcome])

            if one_record_mask.any():
                # Compare EAF with RAF using tolerance-based approach
                # For indels, we use daf_tolerance instead of exact matching
                eaf_subset = eaf_series[one_record_mask]
                raf_subset = raf_series[one_record_mask]
                af_diff_forward = np.abs(eaf_subset - raf_subset)
                af_diff_reverse = np.abs(eaf_subset - (1 - raf_subset))

                # Determine strand based on which difference is within tolerance
                # Forward strand: |EAF - RAF| < daf_tolerance (matches old method: abs(raf - eaf) < daf_tolerance)
                # Reverse strand: |EAF - (1-RAF)| < daf_tolerance (matches old method: abs(raf - (1-eaf)) < daf_tolerance)
                # Ambiguous: both differences >= tolerance
                forward_within_tolerance = af_diff_forward < daf_tolerance
                reverse_within_tolerance = af_diff_reverse < daf_tolerance

                # Track ambiguous cases (both differences exceed tolerance)
                ambiguous_indel_mask_local = (~forward_within_tolerance) & (~reverse_within_tolerance)
                ambiguous_indel_mask_full.loc[one_record_mask] = ambiguous_indel_mask_local.values

                # Map results back to full index
                forward_within_tolerance_full = pd.Series(False, index=sumstats.index)
                forward_within_tolerance_full.loc[one_record_mask] = forward_within_tolerance.values
                forward_indel_mask = one_record_mask & forward_within_tolerance_full

                # Reverse strand only if forward is not within tolerance (forward takes precedence)
                reverse_within_tolerance_full = pd.Series(False, index=sumstats.index)
                reverse_within_tolerance_full.loc[one_record_mask] = reverse_within_tolerance.values
                reverse_indel_mask = one_record_mask & reverse_within_tolerance_full & ~forward_within_tolerance_full

                # forward: align match by panel AF
                if forward_indel_mask.any():
                    sumstats.loc[forward_indel_mask, strand_col] = "+"
                    write_status(sumstats, forward_indel_mask, **_INDEL_V5[3])

                # reverse: align flip by panel AF
                if reverse_indel_mask.any():
                    sumstats.loc[reverse_indel_mask, strand_col] = "-"
                    write_status(sumstats, reverse_indel_mask, **_INDEL_V5[6])

        # Handle remaining indels that couldn't be processed
        if valid_indel_mask.any():
            # Category 1: Indels checked but not found in reference (EAF present, RAF missing) -> strand not_in_panel
            indel_not_found_mask = valid_indel_mask & eaf_notna & ~raf_notna

            # Category 2: Indels with both EAF and RAF but filtered out by MAF threshold -> strand maf_too_high
            indel_maf_exceed_mask = valid_indel_mask & eaf_notna & raf_notna
            if 'valid_indel_with_af_mask' in locals() and valid_indel_with_af_mask.any():
                indel_maf_exceed_mask = indel_maf_exceed_mask & ~valid_indel_with_af_mask

            # Category 3: Ambiguous indels (both forward and reverse differences > tolerance) -> panel found
            # These are indels with valid AF that passed MAF check but couldn't be assigned to either strand
            if 'ambiguous_indel_mask_full' in locals() and ambiguous_indel_mask_full.any():
                indel_ambiguous_mask = ambiguous_indel_mask_full & valid_indel_mask
            else:
                indel_ambiguous_mask = pd.Series(False, index=sumstats.index)

            # not found or MAF exceeded
            indel_status8_mask = indel_not_found_mask | indel_maf_exceed_mask
            if indel_status8_mask.any():
                sumstats.loc[indel_status8_mask, strand_col] = "?"
                write_status(sumstats, indel_not_found_mask, strand="not_in_panel", panel="not_found")
                write_status(sumstats, indel_maf_exceed_mask & ~indel_not_found_mask, strand="maf_too_high")

            # indistinguishable indels (both DAF differences exceed tolerance)
            if indel_ambiguous_mask.any():
                sumstats.loc[indel_ambiguous_mask, strand_col] = "?"
                write_status(sumstats, indel_ambiguous_mask, **_INDEL_V5[7])

    if not valid_palindromic_mask.any() and not valid_indel_mask.any():
        log.write(" -[Match and fill] No eligible palindromic SNPs or indels for strand inference")

    return sumstats
