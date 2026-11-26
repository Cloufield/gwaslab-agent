"""L2 ops: variant filtering, sample sizes, INFO and causal-effect setup for summary-statistics simulation."""
from __future__ import annotations

from typing import List, Optional, Tuple, Union

import numpy as np

from gwaslab_agent.algorithm.core.conversions import z_to_mlog10p as _z_to_mlog10p
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.ops.simulate_vcf import _read_vcf_variants

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import polars as pl


def _filter_variants(
    df: pl.DataFrame,
    maf_min: float = 0.0,
    maf_max: float = 0.5,
    eaf_min: float = 0.0,
    eaf_max: float = 1.0,
    exclude_rare: bool = False,
    rare_maf_threshold: float = 0.01,
    *,
    log: Log
) -> pl.DataFrame:
    """Apply variant-level filters (MAF, EAF, rare variant exclusion) using Polars.
    
    Returns filtered Polars DataFrame.
"""
    import polars as pl
    
    m = df.height
    if m == 0:
        return df
    
    # Log filter parameters when non-default values are used
    if maf_min > 0.0 or maf_max < 0.5 or eaf_min > 0.0 or eaf_max < 1.0 or exclude_rare:
        log.write(f" -Applying filters: MAF=[{maf_min:.4f}, {maf_max:.4f}], EAF=[{eaf_min:.4f}, {eaf_max:.4f}], exclude_rare={exclude_rare}")
    
    # Step 1: Compute MAF from EAF
    # MAF (Minor Allele Frequency) = min(EAF, 1-EAF)
    # This ensures MAF is always between 0 and 0.5, regardless of which allele is the effect allele
    df = df.with_columns([
        (pl.min_horizontal(pl.col("EAF"), 1.0 - pl.col("EAF"))).alias("_MAF")
    ])
    
    # Step 2: Build filter conditions
    # We build conditions separately and combine them at the end
    conditions = []
    
    # Step 2a: MAF filter condition
    # Always apply MAF filter (even if maf_min=0.0 and maf_max=0.5, it's a no-op but ensures consistency)
    # Exclude NaN values from passing the filter (they fail the condition)
    maf_condition = (pl.col("_MAF").is_not_null()) & (pl.col("_MAF") >= maf_min) & (pl.col("_MAF") <= maf_max)
    conditions.append(maf_condition)
    # Count how many variants pass/fail for logging
    n_filtered_maf = df.filter(~maf_condition).height
    n_passed_maf = df.filter(maf_condition).height
    if maf_min > 0.0 or maf_max < 0.5:
        log.write(f" -MAF filter: {n_passed_maf} variants passed, {n_filtered_maf} filtered (MAF in [{maf_min:.4f}, {maf_max:.4f}])")
    elif n_filtered_maf > 0:
        # Even with default bounds, log if any were filtered (e.g., due to NaN)
        log.write(f" -MAF filter: {n_passed_maf} variants passed, {n_filtered_maf} filtered (MAF in [{maf_min:.4f}, {maf_max:.4f}])")
    
    # Step 2b: EAF filter condition
    # Always apply EAF filter (even if eaf_min=0.0 and eaf_max=1.0, it's a no-op but ensures consistency)
    # Exclude NaN values from passing the filter (they fail the condition)
    eaf_condition = (pl.col("EAF").is_not_null()) & (pl.col("EAF") >= eaf_min) & (pl.col("EAF") <= eaf_max)
    conditions.append(eaf_condition)
    # Count how many variants pass/fail for logging
    n_filtered_eaf = df.filter(~eaf_condition).height
    n_passed_eaf = df.filter(eaf_condition).height
    if eaf_min > 0.0 or eaf_max < 1.0:
        log.write(f" -EAF filter: {n_passed_eaf} variants passed, {n_filtered_eaf} filtered (EAF in [{eaf_min:.4f}, {eaf_max:.4f}])")
    elif n_filtered_eaf > 0:
        # Even with default bounds, log if any were filtered (e.g., due to NaN)
        log.write(f" -EAF filter: {n_passed_eaf} variants passed, {n_filtered_eaf} filtered (EAF in [{eaf_min:.4f}, {eaf_max:.4f}])")
    
    # Step 2c: Rare variant exclusion (optional)
    # If exclude_rare=True, exclude variants with MAF below the threshold
    if exclude_rare:
        rare_condition = pl.col("_MAF") >= rare_maf_threshold
        conditions.append(rare_condition)
        n_rare = df.filter(~rare_condition).height
        if n_rare > 0:
            log.write(f" -Excluded {n_rare} rare variants (MAF < {rare_maf_threshold:.4f})")
    
    # Step 3: Apply all filter conditions
    # Combine all conditions with AND logic (all must be satisfied)
    if conditions:
        combined_condition = conditions[0]
        for cond in conditions[1:]:
            combined_condition = combined_condition & cond
        df = df.filter(combined_condition)
    
    # Step 4: Clean up temporary MAF column
    df = df.drop("_MAF")
    
    # Step 5: Log final filter results
    n_before_filter = m
    m_filtered = df.height
    n_filtered = n_before_filter - m_filtered
    
    if n_filtered > 0:
        log.write(f" -After filtering: {m_filtered} variants remaining ({n_filtered} excluded)")
    
    if m_filtered == 0:
        raise InputError("No variants remaining after applying filters. Please adjust filter criteria.")
    
    return df


def _setup_sample_sizes(
    m: int,
    trait: str,
    n: Optional[int] = None,
    n_case: Optional[int] = None,
    n_ctrl: Optional[int] = None,
    n_drop_rate: float = 0.0,
    n_drop_min: float = 0.5,
    rng: Optional[np.random.Generator] = None
) -> Tuple[np.ndarray, np.ndarray]:
    """Setup sample sizes (N) and effective sample sizes (N_eff) for variants.
    
Returns
-------
tuple
    (N, N_eff) arrays of length m
"""
    if rng is None:
        rng = np.random.default_rng()
    
    # Step 1: Set baseline N and N_eff based on trait type
    if trait == "binary":
        if n_case is None or n_ctrl is None:
            raise UsageError("For trait='binary', you must provide n_case and n_ctrl.")
        # For binary traits:
        # - Total N = n_case + n_ctrl
        # - Effective N accounts for unequal case/control sizes: N_eff ≈ 4 / (1/N_case + 1/N_ctrl)
        #   This formula comes from the fact that variance in case-control studies depends on both sample sizes
        neff_base = 4.0 / (1.0 / float(n_case) + 1.0 / float(n_ctrl))
        N = np.full(m, float(n_case + n_ctrl), dtype=float)
        N_eff = np.full(m, neff_base, dtype=float)
    else:
        if n is None:
            raise UsageError("For trait='quant', you must provide n_samples.")
        # For quantitative traits:
        # - N = n (user-specified sample size)
        # - N_eff = N (no adjustment needed for quantitative traits)
        N = np.full(m, float(n), dtype=float)
        N_eff = N.copy()  # numpy array scaled in place below
    
    # Step 2: Apply per-SNP N variation to simulate missingness/QC issues
    # In real GWAS, not all SNPs have the same sample size due to:
    # - Missing genotypes
    # - Quality control filtering
    # - Different imputation quality
    if n_drop_rate > 0:
        # Randomly select n_drop_rate fraction of SNPs to have reduced N
        drop = rng.random(m) < n_drop_rate
        n_dropped = drop.sum()
        if n_dropped > 0:
            # Multiply N by a random factor in [n_drop_min, 1.0]
            mult = rng.uniform(n_drop_min, 1.0, size=n_dropped)
            # Cases and controls drop in proportion, so N_eff scales with N for both traits.
            N[drop] *= mult
            N_eff[drop] *= mult
    
    return N, N_eff


def _setup_info_scores(
    df: pl.DataFrame,
    use_info: bool = True,
    info_mean: float = 0.95,
    info_sd: float = 0.05,
    info_min: float = 0.3,
    info_max: float = 1.0,
    rng: Optional[np.random.Generator] = None
) -> np.ndarray:
    """Setup INFO scores for variants (from VCF or simulated).
    
Returns
-------
np.ndarray
    INFO scores array of length m
"""
    if rng is None:
        rng = np.random.default_rng()
    
    m = df.height
    
    if use_info and "INFO" in df.columns:
        info = np.clip(df["INFO"].to_numpy().astype(float), info_min, info_max)
    else:
        info = rng.normal(info_mean, info_sd, size=m)
        info = np.clip(info, info_min, info_max)
    
    return info


def _select_causal_variants(
    df: pl.DataFrame,
    mode: str,
    pi: float,
    n_causal: int,
    alpha: float,
    effect_sd: float,
    causal_maf_min: Optional[float] = None,
    causal_maf_max: Optional[float] = None,
    causal_eaf_min: Optional[float] = None,
    causal_eaf_max: Optional[float] = None,
    causal_idx: Optional[np.ndarray] = None,
    causal_beta: Optional[np.ndarray] = None,
    rng: Optional[np.random.Generator] = None,
    *,
    log: Log
) -> Tuple[np.ndarray, np.ndarray]:
    """Select causal variants and assign effect sizes.
    
Returns
-------
tuple
    (beta_true, is_causal) arrays of length m
"""
    if rng is None:
        rng = np.random.default_rng()
    
    m = df.height
    beta_true = np.zeros(m, dtype=float)  # True causal effect sizes (0 for non-causal)
    is_causal = np.zeros(m, dtype=bool)    # Boolean mask indicating which variants are causal
    
    # Step 1: Compute MAF and EAF for causal variant filtering
    # Extract EAF values and compute MAF = min(EAF, 1-EAF)
    eaf_values = df["EAF"].to_numpy().astype(float)
    maf_values = np.minimum(eaf_values, 1.0 - eaf_values)
    
    # Step 2: Build causal variant candidate mask
    # Apply causal_maf_min/max and causal_eaf_min/max filters to restrict which variants
    # are eligible to be selected as causal (separate from variant-level filters)
    causal_candidate_mask = np.ones(m, dtype=bool)
    
    # Apply causal variant filters if specified
    if causal_maf_min is not None or causal_maf_max is not None:
        causal_maf_mask = np.ones(m, dtype=bool)
        if causal_maf_min is not None:
            causal_maf_mask = causal_maf_mask & (maf_values >= causal_maf_min)
        if causal_maf_max is not None:
            causal_maf_mask = causal_maf_mask & (maf_values <= causal_maf_max)
        causal_candidate_mask = causal_candidate_mask & causal_maf_mask
        n_excluded_maf = (~causal_maf_mask).sum()
        if n_excluded_maf > 0:
            log.write(f" -Excluded {n_excluded_maf} variants from causal selection by MAF filter")
    
    if causal_eaf_min is not None or causal_eaf_max is not None:
        causal_eaf_mask = np.ones(m, dtype=bool)
        if causal_eaf_min is not None:
            causal_eaf_mask = causal_eaf_mask & (eaf_values >= causal_eaf_min)
        if causal_eaf_max is not None:
            causal_eaf_mask = causal_eaf_mask & (eaf_values <= causal_eaf_max)
        causal_candidate_mask = causal_candidate_mask & causal_eaf_mask
        n_excluded_eaf = (~causal_eaf_mask).sum()
        if n_excluded_eaf > 0:
            log.write(f" -Excluded {n_excluded_eaf} variants from causal selection by EAF filter")
    
    # Get candidate indices
    causal_candidate_indices = np.where(causal_candidate_mask)[0]
    n_candidates = len(causal_candidate_indices)
    
    if n_candidates == 0:
        raise InputError("No variants eligible for causal selection after applying causal filters. Please adjust filter criteria.")
    
    # Step 3: Select causal variants and assign effect sizes
    if causal_idx is not None and causal_beta is not None:
        # Option A: Use explicit causal variants provided by user
        # Validate inputs
        causal_idx = np.asarray(causal_idx, dtype=int)
        causal_beta = np.asarray(causal_beta, dtype=float)
        if causal_idx.ndim != 1 or causal_beta.ndim != 1 or len(causal_idx) != len(causal_beta):
            raise UsageError("causal_idx and causal_beta must be 1D and same length.")
        if np.any((causal_idx < 0) | (causal_idx >= m)):
            raise UsageError("causal_idx contains indices outside the variant range.")
        
        # Check if explicit causal indices pass the causal filters (warn if not)
        if not np.all(causal_candidate_mask[causal_idx]):
            invalid_causal = causal_idx[~causal_candidate_mask[causal_idx]]
            log.warning(f" -Warning: {len(invalid_causal)} explicit causal variants do not pass causal filters")
        
        # Assign explicit effect sizes
        beta_true[causal_idx] = causal_beta
        is_causal[causal_idx] = True
    else:
        # Option B: Select causals based on mode (polygenic or sparse)
        if mode == "sparse":
            # Sparse mode: Select exactly n_causal variants uniformly at random
            k = min(int(n_causal), n_candidates)
            if k < int(n_causal):
                log.warning(f" -Requested {n_causal} causal variants but only {n_candidates} candidates available, selecting {k}")
            if k == 0:
                idx = np.array([], dtype=int)
            else:
                selected_candidate_idx = rng.choice(n_candidates, size=k, replace=False)
                idx = causal_candidate_indices[selected_candidate_idx]
        elif mode == "polygenic":
            # Polygenic mode: independent Bernoulli(pi) per eligible variant
            bernoulli_mask = rng.random(n_candidates) < float(pi)
            idx = causal_candidate_indices[bernoulli_mask]
            if len(idx) == 0:
                idx = rng.choice(n_candidates, size=1, replace=False)
                idx = causal_candidate_indices[idx]
                log.warning(
                    " -Polygenic draw yielded 0 causals; forced 1 causal variant",
                )
        else:
            raise UsageError("mode must be 'polygenic' or 'sparse'")
        
        # Step 4: Sample causal effect sizes with MAF-dependent architecture
        if len(idx) > 0:
            if alpha > 0.0:
                # MAF-dependent architecture: β_j^raw ~ N(0, [2p_j(1-p_j)]^(-alpha))
                p_causal = eaf_values[idx]
                variance_scale = np.power(2.0 * p_causal * (1.0 - p_causal), -alpha)
                variance_scale = np.clip(variance_scale, 1e-10, 1e10)
                beta_true[idx] = rng.normal(0.0, np.sqrt(variance_scale), size=len(idx))
            else:
                beta_true[idx] = rng.normal(0.0, float(effect_sd), size=len(idx))
            is_causal[idx] = True
    
    log.write(f" -Selected {is_causal.sum()} causal variants")
    
    return beta_true, is_causal


def _convert_z_to_sumstats(
    z: np.ndarray,
    N_eff: np.ndarray,
    *,
    log: Log
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Convert Z-scores to summary statistics (SE, BETA, P, MLOG10P).
    
Returns
-------
tuple
    (se, beta_hat, p, mlog10p) arrays
"""
    
    m = len(z)
    
    # Validate N_eff
    N_eff = np.clip(N_eff, 1.0, None)
    
    # Standard error: SE = 1 / sqrt(N_eff)
    se = 1.0 / np.sqrt(N_eff)
    
    # Validate Z scores
    z_nonzero_count = np.sum(z != 0.0)
    z_finite_count = np.sum(np.isfinite(z))
    z_abs_max = np.abs(z[np.isfinite(z)]).max() if z_finite_count > 0 else 0.0
    z_abs_mean = np.abs(z[np.isfinite(z)]).mean() if z_finite_count > 0 else 0.0
    
    log.write(f" -Z-score statistics: {z_nonzero_count}/{m} non-zero, {z_finite_count}/{m} finite, max|Z|={z_abs_max:.6f}, mean|Z|={z_abs_mean:.6f}")
    
    if z_nonzero_count == 0:
        log.warning(" -WARNING: All Z scores are zero! This will result in all betas being zero.")
        log.warning(" -Possible causes:")
        log.warning("   1. All causal effects are zero (check causal variant selection)")
        log.warning("   2. LD matrices are all identity (variants not matching in VCF)")
        log.warning("   3. Numerical issues causing all Z to be replaced with 0")
    
    # Replace NaN/Inf Z scores with 0 (no effect)
    z_valid = np.where(np.isfinite(z), z, 0.0)
    
    # Effect estimate: BETA = Z * SE
    beta_hat = z_valid * se
    
    # Calculate MLOG10P directly from Z using log-space for numerical precision
    mlog10p = _z_to_mlog10p(z_valid)
    mlog10p = np.where(np.isfinite(mlog10p), mlog10p, 0.0)
    
    # Calculate P from MLOG10P: P = 10^(-MLOG10P)
    p = np.power(10.0, -mlog10p)
    p = np.where(np.isfinite(p), p, 0.5)
    
    # Log warning if there were invalid Z scores
    invalid_z_count = np.sum(~np.isfinite(z))
    if invalid_z_count > 0:
        log.warning(f" -Found {invalid_z_count} invalid Z scores (NaN/Inf), replaced with 0")
    
    return se, beta_hat, p, mlog10p


def _extract_causal_snp_ids(
    df: pl.DataFrame,
    is_causal: np.ndarray,
    *,
    log: Log
) -> List[str]:
    """Extract causal SNP IDs from Polars DataFrame.
    
    Uses VCF ID field if available, otherwise constructs as "CHR:POS:EA:NEA".
"""
    import polars as pl
    
    causal_indices = np.where(is_causal)[0]
    if len(causal_indices) == 0:
        return []
    
    # Filter to causal variants only (Polars is fast)
    # Use row indices to filter - create a boolean mask
    # Polars int_range().is_in() works with lists or Series
    is_causal_mask = pl.int_range(0, df.height).is_in(causal_indices)
    causal_df = df.filter(is_causal_mask)
    
    # Extract SNP IDs
    causal_snp_ids = []
    
    # Check if SNPID column exists (from VCF)
    if "SNPID" in df.columns:
        snpid_col = causal_df["SNPID"].to_list()
        chr_col = causal_df["CHR"].to_list()
        pos_col = causal_df["POS"].to_list()
        ea_col = causal_df["EA"].to_list()
        nea_col = causal_df["NEA"].to_list()
        
        for snp_id, chr_val, pos_val, ea_val, nea_val in zip(snpid_col, chr_col, pos_col, ea_col, nea_col):
            # Use VCF ID if available and not missing
            if snp_id is not None and str(snp_id) != 'None' and str(snp_id) != '.' and str(snp_id) != '':
                causal_snp_ids.append(str(snp_id))
            else:
                # Fallback: construct ID from CHR:POS:EA:NEA
                snp_id = f"{chr_val}:{pos_val}:{ea_val}:{nea_val}"
                causal_snp_ids.append(snp_id)
    else:
        # No SNPID column: construct from CHR:POS:EA:NEA
        chr_col = causal_df["CHR"].to_list()
        pos_col = causal_df["POS"].to_list()
        ea_col = causal_df["EA"].to_list()
        nea_col = causal_df["NEA"].to_list()
        
        for chr_val, pos_val, ea_val, nea_val in zip(chr_col, pos_col, ea_col, nea_col):
            snp_id = f"{chr_val}:{pos_val}:{ea_val}:{nea_val}"
            causal_snp_ids.append(snp_id)
    
    log.write(f" -Extracted {len(causal_snp_ids)} causal SNP IDs")
    
    return causal_snp_ids



def _thin_variants_df(
    df: pl.DataFrame,
    thin: float,
    rng: np.random.Generator,
    *,
    log: Log,
) -> pl.DataFrame:
    """Randomly keep a fraction of variants."""
    if thin <= 0.0 or thin >= 1.0:
        raise UsageError(f"thin must be between 0 and 1 (exclusive), got {thin}")

    m = df.height
    n_keep = max(1, int(m * thin))
    log.write(
        f" -Thinning variants: keeping {n_keep} out of {m} variants (thin={thin:.4f})",
    )
    keep_indices = np.sort(rng.choice(m, size=n_keep, replace=False))
    df = df[keep_indices]
    log.write(f" -After thinning: {df.height} variants remaining")
    return df


def _load_global_variants_streaming(
    vcf_path: str,
    chromosomes: List[Union[int, str]],
    *,
    maf_min: float,
    maf_max: float,
    eaf_min: float,
    eaf_max: float,
    exclude_rare: bool,
    rare_maf_threshold: float,
    thin: Optional[float],
    vcf_chr_dict: Optional[dict],
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    rng: np.random.Generator,
    log: Log,
) -> pl.DataFrame:
    """Load variant metadata per chromosome with filter/thin applied incrementally."""
    import polars as pl

    all_dfs: List[pl.DataFrame] = []
    for chr_val in chromosomes:
        log.write(f"   -Loading chromosome {chr_val}...")
        try:
            with log.muted():
                df_chr = _read_vcf_variants(
                    vcf_path=vcf_path,
                    region=(chr_val, 1, 500_000_000),
                    vcf_chr_dict=vcf_chr_dict,
                    tabix=tabix,
                    mapper=mapper,
                    log=log,
                )
        except InputError:
            continue
        if df_chr.height == 0:
            continue

        df_chr = df_chr.filter(pl.col("CHR").cast(pl.Utf8) == str(chr_val))
        if df_chr.height == 0:
            continue

        with log.muted():
            df_chr = _filter_variants(
                df=df_chr,
                maf_min=maf_min,
                maf_max=maf_max,
                eaf_min=eaf_min,
                eaf_max=eaf_max,
                exclude_rare=exclude_rare,
                rare_maf_threshold=rare_maf_threshold,
                log=log,
            )
        if thin is not None:
            with log.muted():
                df_chr = _thin_variants_df(df_chr, thin, rng, log=log)

        all_dfs.append(df_chr)
        log.write(f"     -Kept {df_chr.height} variants from chromosome {chr_val}")

    if len(all_dfs) == 0:
        raise InputError(f"No variants found for chromosomes: {chromosomes}")

    df = pl.concat(all_dfs).sort(["CHR", "POS"])
    log.write(f" -Loaded variants from {len(chromosomes)} chromosomes")
    log.write(f" -Total variants loaded: {df.height}")
    return df


def _assemble_output(
    df: pl.DataFrame,
    columns: dict,
    *,
    trait: str,
    n_case: Optional[int],
    n_ctrl: Optional[int],
):
    """Variant table plus simulated columns as pandas; binary traits get N_CASE and N_CONTROL.

    ``columns`` maps INFO, N, N_EFF, IS_CAUSAL, BETA_TRUE, Z, SE, BETA, P and MLOG10P to arrays.
    N is rounded to integers; for a binary trait the cases are ``round(n_case * N / (n_case + n_ctrl))``
    and the controls the rest, so ``N == N_CASE + N_CONTROL`` on every row.
    """
    import polars as pl

    from gwaslab_agent.common.frames import to_pandas

    dtypes = {"N": pl.Int64, "IS_CAUSAL": pl.Boolean}
    n_total = np.round(np.asarray(columns["N"], dtype=float)).astype(np.int64)
    series = [pl.Series(name, n_total if name == "N" else values, dtype=dtypes.get(name, pl.Float64))
              for name, values in columns.items()]
    if trait == "binary":
        cases = np.round(float(n_case) * n_total / float(n_case + n_ctrl)).astype(np.int64)
        series += [pl.Series("N_CASE", cases, dtype=pl.Int64),
                   pl.Series("N_CONTROL", n_total - cases, dtype=pl.Int64)]
    return to_pandas(df.with_columns(series))
