"""L2 ops: simulate GWAS summary statistics from a reference-panel LD model (region and genome-wide)."""
from __future__ import annotations

from pathlib import Path
from shutil import which
from typing import List, Literal, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.frames import to_pandas
from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.io.formats.vcf import auto_check_vcf_chr_dict
from gwaslab.ops.simulate_ld import (
    _accumulate_V_g_from_causal_snps,
    _accumulate_V_g_ld_panel_per_chromosome,
    _binary_liability_mu_scale,
    _calibrate_beta_to_h2,
    _resolve_null_mode,
    _simulate_z_from_panel,
    _simulate_z_iid_far,
    _simulate_z_ld_panel_per_chromosome,
)
from gwaslab.ops.simulate_variants import (
    _convert_z_to_sumstats,
    _extract_causal_snp_ids,
    _filter_variants,
    _load_global_variants_streaming,
    _select_causal_variants,
    _setup_info_scores,
    _setup_sample_sizes,
)
from gwaslab.ops.simulate_vcf import (
    _autodetect_chromosomes_from_vcf,
    _get_standardized_genotypes_for_block,
    _read_vcf_variants,
)
from gwaslab.schema.region import parse_region


def simulate_sumstats_region(
    vcf_path: Union[str, Path],
    *,
    region: Optional[str] = None,
    # trait and sample size
    trait: Literal["quant", "binary"] = "quant",
    n_samples: Optional[int] = 300_000,      # required if trait="quant"
    n_case: Optional[int] = None,            # required if trait="binary"
    n_ctrl: Optional[int] = None,            # required if trait="binary"
    # genetic architecture
    mode: Literal["sparse", "polygenic"] = "sparse",
    pi: float = 2e-3,                        # causal fraction if polygenic
    n_causal: int =1,                     # number of causals if sparse
    effect_sd: float = 0.05,                 # SD of causal effects (standardized units, used if alpha=0)
    alpha: float = 0,                       # MAF dependence parameter (0 = MAF-independent, uses effect_sd)
    h2: Optional[float] = None,              # optional target heritability (region calibration)
    trait_model: Literal["linear", "liability"] = "linear",
    # variant filtering
    maf_min: float = 0.01,                    # minimum MAF for variants (0.0 = no filter)
    maf_max: float = 0.5,                    # maximum MAF for variants (0.5 = no filter)
    eaf_min: float = 0.0,                    # minimum EAF for variants (0.0 = no filter)
    eaf_max: float = 1.0,                    # maximum EAF for variants (1.0 = no filter)
    exclude_rare: bool = False,              # if True, exclude rare variants (MAF < 0.01)
    rare_maf_threshold: float = 0.01,        # MAF threshold for rare variants
    thin: Optional[float] = None,            # fraction of variants to keep after filtering (None = keep all)
    # causal variant selection filters
    causal_maf_min: Optional[float] = None,  # minimum MAF for causal variants (None = no filter)
    causal_maf_max: Optional[float] = None,  # maximum MAF for causal variants (None = no filter)
    causal_eaf_min: Optional[float] = None,  # minimum EAF for causal variants (None = no filter)
    causal_eaf_max: Optional[float] = None,  # maximum EAF for causal variants (None = no filter)
    # realism knobs
    n_drop_rate: float = 0.0,               # fraction of SNPs with reduced N
    n_drop_min: float = 0.5,                 # minimum N multiplier for dropped SNPs
    use_info: bool = True,                   # if INFO column exists, use it
    info_mean: float = 0.95,                 # if simulating INFO
    info_sd: float = 0.05,
    info_min: float = 0.3,
    info_max: float = 1.0,
    # confounding / inflation parameters
    lambda_gc: float = 1.0,              # cryptic relatedness / global inflation (λ)
    sigma_strat: float = 0.0,            # population stratification (σ_strat)
    # deterministic
    seed: int = 1,
    # explicit causals (optional)
    causal_idx: Optional[Sequence[int]] = None,
    causal_beta: Optional[Sequence[float]] = None,
    # VCF reading options
    vcf_chr_dict: Optional[dict] = None,
    tabix: Optional[bool] = None,
    log: Log,
    verbose: bool = True,
) -> Tuple[pd.DataFrame, List[str]]:
    """Simulate GWAS summary statistics (BETA/SE/Z/P) for a genomic region using a reference panel LD model.

    Z-scores are drawn with the X^T X approach (no explicit LD matrix): standardized panel
    genotypes X, causal mean ``sqrt(N_eff) * (1/n) X^T (X beta)``, LD-shaped noise
    ``lambda_gc * (1/sqrt(n)) X^T u`` and optional stratification bias
    ``sigma_strat * (1/sqrt(n)) X^T v``; so ``z ~ N(mu, (lambda_gc + sigma_strat^2) R)``.

Parameters
----------
vcf_path : str or Path
    VCF/BCF reference panel with genotypes (calldata/GT) and AF in INFO; an INFO score
    field is used for imputation quality when present.
region : str, optional
    Region ``CHR:START-END`` (1-based, inclusive), e.g. ``"7:126253550-128253550"``.
    If None, all variants in the VCF are used.
trait : {"quant", "binary"}, default "quant"
    Quantitative trait or case-control trait.
n_samples : int, optional, default 300000
    Sample size for a quantitative trait (required if ``trait="quant"``).
n_case : int, optional
    Number of cases (required if ``trait="binary"``).
n_ctrl : int, optional
    Number of controls (required if ``trait="binary"``).
mode : {"sparse", "polygenic"}, default "sparse"
    ``"sparse"`` selects exactly ``n_causal`` causal variants; ``"polygenic"`` makes each
    variant causal with probability ``pi``.
pi : float, default 2e-3
    Causal fraction if ``mode="polygenic"``.
n_causal : int, default 1
    Number of causal variants if ``mode="sparse"``.
effect_sd : float, default 0.05
    SD of causal effects (standardized units); used only when ``alpha=0``.
alpha : float, default 0
    MAF dependence: effect variance scales as ``[2p(1-p)]^(-alpha)``. 0 means MAF-independent.
h2 : float, optional
    Target regional heritability; effects are rescaled so ``(1/n)||X beta||^2 = h2``.
trait_model : {"linear", "liability"}, default "linear"
    For binary traits, ``"liability"`` attenuates the causal mean with a probit liability factor.
maf_min : float, default 0.01
    Minimum MAF of simulated variants.
maf_max : float, default 0.5
    Maximum MAF of simulated variants.
eaf_min : float, default 0.0
    Minimum EAF of simulated variants.
eaf_max : float, default 1.0
    Maximum EAF of simulated variants.
exclude_rare : bool, default False
    Exclude variants with MAF below ``rare_maf_threshold``.
rare_maf_threshold : float, default 0.01
    MAF threshold used by ``exclude_rare``.
thin : float, optional
    Fraction of variants (0-1, exclusive) randomly kept after filtering, to mimic incomplete coverage.
causal_maf_min : float, optional
    Minimum MAF of variants eligible as causal.
causal_maf_max : float, optional
    Maximum MAF of variants eligible as causal.
causal_eaf_min : float, optional
    Minimum EAF of variants eligible as causal.
causal_eaf_max : float, optional
    Maximum EAF of variants eligible as causal.
n_drop_rate : float, default 0.0
    Fraction of variants whose N is reduced (missingness/QC).
n_drop_min : float, default 0.5
    Minimum N multiplier for those variants (uniform in ``[n_drop_min, 1]``).
use_info : bool, default True
    Use the VCF INFO score when present; otherwise INFO is simulated.
info_mean : float, default 0.95
    Mean of simulated INFO scores.
info_sd : float, default 0.05
    SD of simulated INFO scores.
info_min : float, default 0.3
    Lower clip of INFO scores.
info_max : float, default 1.0
    Upper clip of INFO scores. N_eff is multiplied by INFO.
lambda_gc : float, default 1.0
    Global inflation (cryptic relatedness) applied to the noise term.
sigma_strat : float, default 0.0
    Population stratification strength (LD-shaped bias).
seed : int, default 1
    Random seed.
causal_idx : sequence of int, optional
    Explicit 0-based causal indices in the filtered variant order; with ``causal_beta``
    overrides ``mode``/``pi``/``n_causal``.
causal_beta : sequence of float, optional
    Effect sizes for ``causal_idx`` (same length).
vcf_chr_dict : dict, optional
    Chromosome mapping ``{sumstats_chr: vcf_chr}``; auto-detected when None.
tabix : bool, optional
    Use tabix for region queries; auto-detected when None.
log : Log
    Logger.
verbose : bool, default True
    Write progress to the log.

Returns
-------
tuple of (pandas.DataFrame, list of str)
    The simulated table (CHR, POS, EA, NEA, EAF, SNPID when the VCF has IDs, INFO, N, N_EFF,
    IS_CAUSAL, BETA_TRUE, Z, SE, BETA, P, MLOG10P; N_CASE and N_CONTROL for binary traits)
    and the causal variant IDs (VCF ID, or ``CHR:POS:EA:NEA`` when missing).

Notes
-----
    SE = 1/sqrt(N_eff), BETA = Z * SE and MLOG10P is computed from Z in log space.
    Genotypes are standardized with sample mean and SD so that diag(R) = 1.
"""
    import polars as pl
    vcf_path = str(vcf_path)
    region_tuple = parse_region(region) if region is not None else None
    n = n_samples
    if region_tuple is not None:
        log.write(f" -Region: chr{region_tuple[0]}:{region_tuple[1]}-{region_tuple[2]}", verbose=verbose)
    
    rng = np.random.default_rng(seed)
    
    log.write("Starting GWAS summary statistics simulation...", verbose=verbose)
    log.write(f" -VCF path: {vcf_path}", verbose=verbose)

    # -------------------------------------------------------------------------
    # Step 0: Load variants from VCF file
    # -------------------------------------------------------------------------
    # Initialize chromosome mapper to handle different chromosome naming conventions
    # (e.g., "1" vs "chr1", "chr1" vs "1" in VCF vs sumstats format)
    log.write("Loading variants from VCF...", verbose=verbose)
    mapper = ChromosomeMapper(log=log, verbose=verbose)
    mapper.detect_reference_format(vcf_path)
    
    # Read variant metadata from VCF (CHR, POS, EA, NEA, EAF, INFO)
    # Only loads variant-level data, not genotypes (genotypes loaded later when needed)
    df = _read_vcf_variants(
        vcf_path=vcf_path,
        region=region_tuple,
        vcf_chr_dict=vcf_chr_dict,
        tabix=tabix,
        mapper=mapper,
        log=log,
        verbose=verbose
    )
    
    # Validate that required columns are present
    for col in ("CHR", "POS", "EA", "NEA", "EAF"):
        if col not in df.columns:
            raise ValueError(f"VCF must provide column '{col}'")
    
    # Extract position array and count variants
    # DataFrame is already sorted by POS from _read_vcf_variants
    pos = df["POS"].to_numpy().astype(np.int64)
    m = df.height
    
    if m == 0:
        raise ValueError("No variants returned for the requested region.")
    
    log.write(f" -Loaded {m} variants", verbose=verbose)
    
    # -------------------------------------------------------------------------
    # Step 0.5: Apply variant-level filters (MAF/EAF thresholds, exclude rare)
    # -------------------------------------------------------------------------
    # Filter variants based on minor allele frequency (MAF) and effect allele frequency (EAF)
    # This reduces the number of variants to process and ensures only valid variants are included
    df = _filter_variants(
        df=df,
        maf_min=maf_min,
        maf_max=maf_max,
        eaf_min=eaf_min,
        eaf_max=eaf_max,
        exclude_rare=exclude_rare,
        rare_maf_threshold=rare_maf_threshold,
        log=log,
        verbose=verbose
    )
    m = df.height
    
    # -------------------------------------------------------------------------
    # Step 0.6: Thin variants to simulate incomplete GWAS coverage
    # -------------------------------------------------------------------------
    # Real GWAS don't cover all sites - they may only have genotyped/imputed variants
    # at a subset of positions. This step randomly samples a fraction of variants
    # to simulate this incomplete coverage.
    if thin is not None:
        if thin <= 0.0 or thin >= 1.0:
            raise ValueError(f"thin must be between 0 and 1 (exclusive), got {thin}")
        n_keep = max(1, int(m * thin))  # Keep at least 1 variant
        log.write(f" -Thinning variants: keeping {n_keep} out of {m} variants (thin={thin:.4f})", verbose=verbose)
        # Randomly sample indices without replacement
        keep_indices = rng.choice(m, size=n_keep, replace=False)
        keep_indices = np.sort(keep_indices)  # Sort to maintain position order
        df = df[keep_indices]
        m = df.height
        log.write(f" -After thinning: {m} variants remaining", verbose=verbose)
    
    pos = df["POS"].to_numpy().astype(np.int64)
    
    # -------------------------------------------------------------------------
    # Step 1: Setup sample sizes (N and N_eff) for each variant
    # -------------------------------------------------------------------------
    # For quantitative traits: N = n (user-specified), N_eff = N
    # For binary traits: N = n_case + n_ctrl, N_eff = 4 / (1/n_case + 1/n_ctrl)
    # Also applies per-SNP N variation to simulate missingness/QC issues:
    # Randomly selects n_drop_rate fraction of SNPs and reduces their N
    N, N_eff = _setup_sample_sizes(
        m=m,
        trait=trait,
        n=n,
        n_case=n_case,
        n_ctrl=n_ctrl,
        n_drop_rate=n_drop_rate,
        n_drop_min=n_drop_min,
        rng=rng
    )
    
    # -------------------------------------------------------------------------
    # Step 2: Setup INFO scores and apply attenuation to N_eff
    # -------------------------------------------------------------------------
    # INFO score represents imputation quality (0-1 scale)
    # If INFO column exists in VCF and use_info=True: uses actual INFO scores
    # Otherwise: simulates INFO scores from Normal(info_mean, info_sd)
    info = _setup_info_scores(
        df=df,
        use_info=use_info,
        info_mean=info_mean,
        info_sd=info_sd,
        info_min=info_min,
        info_max=info_max,
        rng=rng
    )
    
    # Attenuate N_eff by INFO: N_eff <- N_eff * INFO
    # Lower INFO (poor imputation) => less information => larger SE => smaller Z-scores
    # Ensure N_eff is always positive and valid (minimum of 1.0) to prevent division issues
    N_eff = np.clip(N_eff * info, 1.0, None)
    
    # -------------------------------------------------------------------------
    # Step 3: Select causal variants and assign effect sizes
    # -------------------------------------------------------------------------
    # Selects which variants are causal based on mode (polygenic or sparse)
    # Assigns effect sizes with MAF-dependent architecture if alpha > 0
    # Effect size variance scales as [2p(1-p)]^(-alpha) where p is EAF
    if alpha > 0.0:
        log.write(f" -Sampling causal effect sizes: β_j^raw ~ N(0, [2p_j(1-p_j)]^(-α)) where α = {alpha:.4f}", verbose=verbose)
    else:
        log.write(f" -Sampling causal effect sizes: β_j^raw ~ N(0, effect_sd²) where effect_sd = {effect_sd:.4f}", verbose=verbose)
    beta_true, is_causal = _select_causal_variants(
        df=df,
        mode=mode,
        pi=pi,
        n_causal=n_causal,
        alpha=alpha,
        effect_sd=effect_sd,
        causal_maf_min=causal_maf_min,
        causal_maf_max=causal_maf_max,
        causal_eaf_min=causal_eaf_min,
        causal_eaf_max=causal_eaf_max,
        causal_idx=causal_idx,
        causal_beta=causal_beta,
        rng=rng,
        log=log,
        verbose=verbose
    )
    
    # -------------------------------------------------------------------------
    # Step 4: Simulate Z-scores using efficient X^T X approach
    # -------------------------------------------------------------------------
    # This method avoids explicit LD matrix construction (O(k²) memory) and 
    # Cholesky decomposition (O(k³) time) by using matrix-vector products.
    # Instead of computing R = (1/n) X^T X and then sampling z ~ N(μ, R),
    # we directly compute z = μ_causal + b_strat + ε where:
    #   - μ_causal = sqrt(N_eff) * (1/n) X^T (X β)  [mean term: causal effects spread via LD]
    #   - ε = λ * (1/sqrt(n)) X^T u, u ~ N(0, I_n)  [noise term: scaled by λ for cryptic relatedness]
    #   - b_strat = σ_strat * (1/sqrt(n)) X^T v, v ~ N(0, I_n)  [bias term: population stratification]
    # This is mathematically equivalent but much more efficient for large k.
    z = np.empty(m, dtype=np.float64)
    
    log.write(" -Simulating Z-scores using X^T X method", verbose=verbose)
    
    # Load genotypes from VCF and standardize them
    # Standardization: X_ij = (G_ij - μ_j) / σ_j where μ_j and σ_j are sample mean and SD
    # This ensures each variant has mean=0 and var=1 in the sample
    X, p_block, matched_indices = _get_standardized_genotypes_for_block(
        vcf_path=vcf_path,
        variant_df=df,
        start_idx=0,
        end_idx=m,
        region=region_tuple,
        vcf_chr_dict=vcf_chr_dict,
        tabix=tabix,
        mapper=mapper,
        log=log,
        verbose=verbose
    )
    
    if X.shape[0] == 0 or X.shape[1] == 0:
        # No matched variants found in VCF, set all Z-scores to 0
        z[:] = 0.0
        n_ref = 0
        n_matched = 0
    else:
        n_ref = X.shape[0]  # reference panel sample size
        n_matched = X.shape[1]
        log.write(f" -Reference panel samples (n_ref): {n_ref}", verbose=verbose)
        log.write(f" -Matched variants in panel: {n_matched}/{m}", verbose=verbose)

        beta_matched = beta_true[matched_indices]
        N_eff_matched = N_eff[matched_indices]
        V_g_raw = None
        scale_factor = 1.0

        if h2 is not None:
            beta_true, V_g_raw, scale_factor = _calibrate_beta_to_h2(
                beta_true, X, matched_indices, h2, log=log, verbose=verbose
            )
            beta_matched = beta_true[matched_indices]
            log.write(
                f" -Region h2 calibration: V_g_raw={V_g_raw:.6f}, scale={scale_factor:.6f}, target h2={h2:.4f}",
                verbose=verbose,
            )

        mu_scale = 1.0
        if trait == "binary" and trait_model == "liability":
            if n_case is None or n_ctrl is None:
                raise ValueError("trait_model='liability' with trait='binary' requires n_case and n_ctrl.")
            mu_scale = _binary_liability_mu_scale(int(n_case), int(n_ctrl))
            log.write(f" -Binary liability mu_scale: {mu_scale:.4f}", verbose=verbose)
        elif trait == "binary" and trait_model == "linear":
            log.write(
                " -Binary trait uses linear Z with case-control N_eff (trait_model='linear')",
                verbose=verbose,
            )

        log.write(" -Simulating Z-scores using X^T X method", verbose=verbose)
        z_matched = _simulate_z_from_panel(
            X,
            beta_matched,
            N_eff_matched,
            lambda_gc=lambda_gc,
            sigma_strat=sigma_strat,
            rng=rng,
            log=log,
            verbose=verbose,
            mu_scale=mu_scale,
        )

        z[matched_indices] = z_matched

        all_indices = np.arange(m)
        unmatched = np.setdiff1d(all_indices, matched_indices)
        if len(unmatched) > 0:
            z[unmatched] = 0.0

    log.write(
        f" -Simulation summary: n_variants={m}, n_causal={int(is_causal.sum())}",
        verbose=verbose,
    )
    
    # -------------------------------------------------------------------------
    # Step 5: Convert Z-scores to summary statistics (SE, BETA, P, MLOG10P)
    # -------------------------------------------------------------------------
    # Convert Z-scores to other summary statistics:
    #   - SE = 1 / sqrt(N_eff)  [standard error]
    #   - BETA = Z * SE  [effect estimate, ensures Z = BETA/SE]
    #   - P = 2 * P(Z > |z|)  [two-sided p-value]
    #   - MLOG10P = -log10(P)  [negative log10 p-value, computed in log-space for precision]
    se, beta_hat, p, mlog10p = _convert_z_to_sumstats(
        z=z,
        N_eff=N_eff,
        log=log,
        verbose=verbose
    )
    
    # -------------------------------------------------------------------------
    # Step 6: Assemble output DataFrame (using Polars for performance)
    # -------------------------------------------------------------------------
    # Combine all variant metadata with simulated summary statistics
    # Use Polars for fast DataFrame operations, then convert to pandas through common.frames
    # Create Series first with explicit types to ensure proper dtypes
    out = df.with_columns([
        pl.Series("INFO", info, dtype=pl.Float64),
        pl.Series("N", np.round(N).astype(int), dtype=pl.Int64),
        pl.Series("N_EFF", N_eff, dtype=pl.Float64),
        pl.Series("IS_CAUSAL", is_causal, dtype=pl.Boolean),
        pl.Series("BETA_TRUE", beta_true, dtype=pl.Float64),
        pl.Series("Z", z, dtype=pl.Float64),
        pl.Series("SE", se, dtype=pl.Float64),
        pl.Series("BETA", beta_hat, dtype=pl.Float64),
        pl.Series("P", p, dtype=pl.Float64),
        pl.Series("MLOG10P", mlog10p, dtype=pl.Float64),
    ])
    
    # Add binary trait specific columns (N_CASE and N_CONTROL)
    if trait == "binary":
        out = out.with_columns([
            pl.Series("N_CASE", np.full(m, int(n_case), dtype=int), dtype=pl.Int64),
            pl.Series("N_CONTROL", np.full(m, int(n_ctrl), dtype=int), dtype=pl.Int64),
        ])
    
    out = to_pandas(out)
    log.write("Simulation completed successfully!", verbose=verbose)

    # Causal IDs: VCF ID field if available, otherwise "CHR:POS:EA:NEA"
    causal_snp_ids = _extract_causal_snp_ids(
        df=df,
        is_causal=is_causal,
        log=log,
        verbose=verbose
    )
    return out, causal_snp_ids


def simulate_sumstats_global(
    vcf_path: Union[str, Path],
    *,
    chromosomes: Optional[Sequence[Union[int, str]]] = None,
    # trait and sample size
    trait: Literal["quant", "binary"] = "quant",
    n_samples: Optional[int] = 300_000,      # required if trait="quant"
    n_case: Optional[int] = None,            # required if trait="binary"
    n_ctrl: Optional[int] = None,            # required if trait="binary"
    # genetic architecture
    mode: Literal["polygenic", "sparse"] = "polygenic",
    pi: float = 2e-3,
    n_causal: Optional[int] = None,
    h2: float = 0.1,
    alpha: float = 0.2,
    trait_model: Literal["linear", "liability"] = "linear",
    # variant filtering
    maf_min: float = 0.01,
    maf_max: float = 0.5,
    eaf_min: float = 0.0,
    eaf_max: float = 1.0,
    exclude_rare: bool = False,
    rare_maf_threshold: float = 0.01,
    thin: Optional[float] = None,
    # causal variant selection filters
    causal_maf_min: Optional[float] = None,
    causal_maf_max: Optional[float] = None,
    causal_eaf_min: Optional[float] = None,
    causal_eaf_max: Optional[float] = None,
    # block-wise processing
    window_bp: int = 1_000_000,
    block_overlap_bp: int = 0,               # reserved; noise is block-local at boundaries today
    null_mode: Optional[Literal["ld_panel", "iid_far"]] = None,
    ld_window_bp: Optional[int] = None,
    # realism knobs
    n_drop_rate: float = 0.0,
    n_drop_min: float = 0.5,
    use_info: bool = True,
    info_mean: float = 0.95,
    info_sd: float = 0.05,
    info_min: float = 0.3,
    info_max: float = 1.0,
    lambda_gc: float = 1.0,
    sigma_strat: float = 0.0,
    seed: int = 1,
    # VCF reading options
    vcf_chr_dict: Optional[dict] = None,
    tabix: Optional[bool] = None,
    log: Log,
    verbose: bool = True,
) -> Tuple[pd.DataFrame, List[str]]:
    """Simulate genome-wide GWAS summary statistics using an efficient reference-panel LD model.

    Chromosomes are processed sequentially with the X^T X approach (no explicit LD matrices)
    and causal effects are rescaled once so that the genome-wide genetic variance equals ``h2``.

Parameters
----------
vcf_path : str or Path
    VCF/BCF reference panel with genotypes and AF in INFO.
chromosomes : sequence of int or str, optional
    Chromosomes to simulate (e.g. ``["7"]``); all contigs in the VCF header when None.
trait : {"quant", "binary"}, default "quant"
    Quantitative trait or case-control trait.
n_samples : int, optional, default 300000
    Sample size for a quantitative trait (required if ``trait="quant"``).
n_case : int, optional
    Number of cases (required if ``trait="binary"``).
n_ctrl : int, optional
    Number of controls (required if ``trait="binary"``).
mode : {"polygenic", "sparse"}, default "polygenic"
    ``"polygenic"``: each variant causal with probability ``pi``; ``"sparse"``: exactly ``n_causal`` causals.
pi : float, default 2e-3
    Causal fraction if ``mode="polygenic"``.
n_causal : int, optional
    Number of causal variants if ``mode="sparse"``; about 0.1% of variants when None.
h2 : float, default 0.1
    Target heritability on the standardized genotype scale.
alpha : float, default 0.2
    MAF dependence: effect variance scales as ``[2p(1-p)]^(-alpha)``.
trait_model : {"linear", "liability"}, default "linear"
    For binary traits, ``"liability"`` attenuates the causal mean with a probit liability factor.
maf_min : float, default 0.01
    Minimum MAF of simulated variants.
maf_max : float, default 0.5
    Maximum MAF of simulated variants.
eaf_min : float, default 0.0
    Minimum EAF of simulated variants.
eaf_max : float, default 1.0
    Maximum EAF of simulated variants.
exclude_rare : bool, default False
    Exclude variants with MAF below ``rare_maf_threshold``.
rare_maf_threshold : float, default 0.01
    MAF threshold used by ``exclude_rare``.
thin : float, optional
    Fraction of variants (0-1, exclusive) randomly kept per chromosome after filtering.
causal_maf_min : float, optional
    Minimum MAF of variants eligible as causal.
causal_maf_max : float, optional
    Maximum MAF of variants eligible as causal.
causal_eaf_min : float, optional
    Minimum EAF of variants eligible as causal.
causal_eaf_max : float, optional
    Maximum EAF of variants eligible as causal.
window_bp : int, default 1000000
    Block size in base pairs.
block_overlap_bp : int, default 0
    Reserved; block overlap is not implemented yet.
null_mode : {"ld_panel", "iid_far"}, optional
    ``"ld_panel"``: panel LD genome-wide (per chromosome); ``"iid_far"``: i.i.d. null Z outside
    causal LD windows. Default ``"iid_far"`` for sparse mode, else ``"ld_panel"``.
ld_window_bp : int, optional
    Radius in base pairs of the LD panel around each causal under ``"iid_far"``; defaults to ``window_bp``.
n_drop_rate : float, default 0.0
    Fraction of variants whose N is reduced.
n_drop_min : float, default 0.5
    Minimum N multiplier for those variants.
use_info : bool, default True
    Use the VCF INFO score when present; otherwise INFO is simulated.
info_mean : float, default 0.95
    Mean of simulated INFO scores.
info_sd : float, default 0.05
    SD of simulated INFO scores.
info_min : float, default 0.3
    Lower clip of INFO scores.
info_max : float, default 1.0
    Upper clip of INFO scores.
lambda_gc : float, default 1.0
    Global inflation applied to the noise term.
sigma_strat : float, default 0.0
    Population stratification strength.
seed : int, default 1
    Random seed.
vcf_chr_dict : dict, optional
    Chromosome mapping ``{sumstats_chr: vcf_chr}``; auto-detected when None.
tabix : bool, optional
    Use tabix for region queries; auto-detected when None.
log : Log
    Logger.
verbose : bool, default True
    Write progress to the log.

Returns
-------
tuple of (pandas.DataFrame, list of str)
    The simulated table (same columns as :func:`simulate_sumstats_region`) and the causal variant IDs.

Notes
-----
    Raw genetic variance ``V_g = (1/n)||X beta||^2`` is accumulated over all blocks and
    effects are rescaled by ``sqrt(h2 / V_g)``. Noise scales with ``1/sqrt(n)`` so that
    ``Var(eps) = R``.
"""
    import polars as pl
    vcf_path = str(vcf_path)
    n = n_samples
    if chromosomes is not None:
        chromosomes = [str(c) for c in chromosomes]
    
    rng = np.random.default_rng(seed)
    
    log.write("Starting genome-wide GWAS summary statistics simulation...", verbose=verbose)
    log.write(f" -VCF path: {vcf_path}", verbose=verbose)
    log.write(f" -Target heritability: {h2:.4f}", verbose=verbose)
    log.write(f" -MAF dependence (alpha): {alpha:.4f}", verbose=verbose)

    effective_null_mode = _resolve_null_mode(mode, null_mode)
    effective_ld_window_bp = int(window_bp if ld_window_bp is None else ld_window_bp)
    log.write(f" -Null mode: {effective_null_mode}", verbose=verbose)
    if effective_null_mode == "iid_far":
        log.write(f" -LD window for panel SNPs: {effective_ld_window_bp} bp", verbose=verbose)
    
    # Initialize mapper
    mapper = ChromosomeMapper(log=log, verbose=verbose)
    mapper.detect_reference_format(vcf_path)
    
    # -------------------------------------------------------------------------
    # Phase 1: Load variants and select causals
    # -------------------------------------------------------------------------
    log.write("Phase 1: Loading variants and selecting causal variants...", verbose=verbose)

    if tabix is None:
        tabix = which("tabix")

    if vcf_chr_dict is None:
        vcf_chr_dict = auto_check_vcf_chr_dict(vcf_path, None, verbose, log)

    if chromosomes is None:
        chromosomes = _autodetect_chromosomes_from_vcf(
            vcf_path=vcf_path,
            mapper=mapper,
            vcf_chr_dict=vcf_chr_dict,
            log=log,
            verbose=verbose,
        )

    df = _load_global_variants_streaming(
        vcf_path=vcf_path,
        chromosomes=chromosomes,
        maf_min=maf_min,
        maf_max=maf_max,
        eaf_min=eaf_min,
        eaf_max=eaf_max,
        exclude_rare=exclude_rare,
        rare_maf_threshold=rare_maf_threshold,
        thin=thin,
        vcf_chr_dict=vcf_chr_dict,
        tabix=tabix,
        mapper=mapper,
        rng=rng,
        log=log,
        verbose=verbose,
    )

    m = df.height
    # Setup N and N_eff
    N, N_eff = _setup_sample_sizes(
        m=m,
        trait=trait,
        n=n,
        n_case=n_case,
        n_ctrl=n_ctrl,
        n_drop_rate=n_drop_rate,
        n_drop_min=n_drop_min,
        rng=rng
    )
    
    # Setup INFO scores and apply attenuation
    info = _setup_info_scores(
        df=df,
        use_info=use_info,
        info_mean=info_mean,
        info_sd=info_sd,
        info_min=info_min,
        info_max=info_max,
        rng=rng
    )
    N_eff = np.clip(N_eff * info, 1.0, None)
    
    # Select causal variants (for global, we use raw effects that will be rescaled)
    # Note: For global simulation, we need to handle n_causal=None differently
    if mode == "sparse" and n_causal is None:
        # Default: ~10 per chromosome (rough estimate)
        n_causal_effective = max(1, int(round(m * 0.001)))
    else:
        n_causal_effective = n_causal if n_causal is not None else 3
    
    beta_raw, is_causal = _select_causal_variants(
        df=df,
        mode=mode,
        pi=pi,
        n_causal=n_causal_effective,
        alpha=alpha,
        effect_sd=1.0,  # Will be rescaled globally, so use 1.0 as placeholder
        causal_maf_min=causal_maf_min,
        causal_maf_max=causal_maf_max,
        causal_eaf_min=causal_eaf_min,
        causal_eaf_max=causal_eaf_max,
        causal_idx=None,  # Not supported in global mode
        causal_beta=None,  # Not supported in global mode
        rng=rng,
        log=log,
        verbose=verbose
    )
    
    # -------------------------------------------------------------------------
    # Phase 2: Compute raw genetic variance for heritability calibration
    # -------------------------------------------------------------------------
    log.write("Phase 2: Computing raw genetic variance for heritability calibration...", verbose=verbose)

    pos = df["POS"].to_numpy().astype(np.int64)
    chr_array = df["CHR"].to_numpy()

    chr_to_indices = {}
    for i, chr_val in enumerate(chr_array):
        if chr_val not in chr_to_indices:
            chr_to_indices[chr_val] = []
        chr_to_indices[chr_val].append(i)

    if mode == "sparse":
        V_g_raw_total, n_blocks_processed = _accumulate_V_g_from_causal_snps(
            vcf_path=vcf_path,
            df=df,
            beta_raw=beta_raw,
            is_causal=is_causal,
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            log=log,
            verbose=verbose,
        )
        log.write(f" -Processed {n_blocks_processed} causal SNPs for h2 calibration", verbose=verbose)
    else:
        V_g_raw_total, n_blocks_processed = _accumulate_V_g_ld_panel_per_chromosome(
            vcf_path=vcf_path,
            df=df,
            beta_raw=beta_raw,
            chromosomes=chromosomes,
            chr_to_indices=chr_to_indices,
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            log=log,
            verbose=verbose,
        )
        log.write(f" -Processed {n_blocks_processed} chromosomes for h2 calibration", verbose=verbose)
    
    if n_blocks_processed == 0:
        raise ValueError("No variants could be processed for genetic variance calculation")
    
    log.write(f" -Raw genetic variance: {V_g_raw_total:.6f}", verbose=verbose)
    
    # Compute rescaling factor
    if V_g_raw_total <= 0:
        log.warning(" -Raw genetic variance is non-positive, using identity scaling", verbose=verbose)
        scale_factor = 1.0
    else:
        scale_factor = np.sqrt(h2 / V_g_raw_total)
    
    log.write(f" -Rescaling factor: {scale_factor:.6f}", verbose=verbose)
    log.write(
        f" -Target h2: {h2:.4f}; achieved h2 (approx): {scale_factor ** 2 * V_g_raw_total:.4f}",
        verbose=verbose,
    )
    
    # Rescale effects
    beta_true = beta_raw * scale_factor

    mu_scale = 1.0
    if trait == "binary" and trait_model == "liability":
        if n_case is None or n_ctrl is None:
            raise ValueError("trait_model='liability' with trait='binary' requires n_case and n_ctrl.")
        mu_scale = _binary_liability_mu_scale(int(n_case), int(n_ctrl))
        log.write(f" -Binary liability mu_scale: {mu_scale:.4f}", verbose=verbose)
    elif trait == "binary" and trait_model == "linear":
        log.write(
            " -Binary trait uses linear Z with case-control N_eff (trait_model='linear')",
            verbose=verbose,
        )

    if block_overlap_bp > 0:
        log.warning(
            " -block_overlap_bp is not yet implemented; noise remains block-local at boundaries",
            verbose=verbose,
        )
    
    # -------------------------------------------------------------------------
    # Phase 3: Generate Z-scores using efficient X^T X approach
    # -------------------------------------------------------------------------
    log.write("Phase 3: Generating Z-scores...", verbose=verbose)

    if effective_null_mode == "iid_far":
        z = _simulate_z_iid_far(
            df=df,
            beta_true=beta_true,
            N_eff=N_eff,
            is_causal=is_causal,
            vcf_path=vcf_path,
            ld_window_bp=effective_ld_window_bp,
            lambda_gc=lambda_gc,
            sigma_strat=sigma_strat,
            mu_scale=mu_scale,
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            rng=rng,
            log=log,
            verbose=verbose,
        )
    else:
        z = _simulate_z_ld_panel_per_chromosome(
            df=df,
            beta_true=beta_true,
            N_eff=N_eff,
            chromosomes=chromosomes,
            chr_to_indices=chr_to_indices,
            pos=pos,
            vcf_path=vcf_path,
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            lambda_gc=lambda_gc,
            sigma_strat=sigma_strat,
            mu_scale=mu_scale,
            rng=rng,
            log=log,
            verbose=verbose,
        )

    log.write(
        f" -Simulation summary: n_variants={m}, n_causal={int(is_causal.sum())}, n_matched={int(np.count_nonzero(z))}",
        verbose=verbose,
    )
    
    # -------------------------------------------------------------------------
    # Phase 4: Convert to summary statistics
    # -------------------------------------------------------------------------
    log.write("Phase 4: Converting to summary statistics...", verbose=verbose)
    se, beta_hat, p, mlog10p = _convert_z_to_sumstats(
        z=z,
        N_eff=N_eff,
        log=log,
        verbose=verbose
    )
    
    # -------------------------------------------------------------------------
    # Phase 5: Assemble output (using Polars)
    # -------------------------------------------------------------------------
    log.write("Phase 5: Assembling output...", verbose=verbose)
    
    # Add all columns using Polars (much faster)
    # Create Series with explicit dtype to avoid casting issues
    out = df.with_columns([
        pl.Series("INFO", info, dtype=pl.Float64),
        pl.Series("N", np.round(N).astype(int), dtype=pl.Int64),
        pl.Series("N_EFF", N_eff, dtype=pl.Float64),
        pl.Series("IS_CAUSAL", is_causal, dtype=pl.Boolean),
        pl.Series("BETA_TRUE", beta_true, dtype=pl.Float64),
        pl.Series("Z", z, dtype=pl.Float64),
        pl.Series("SE", se, dtype=pl.Float64),
        pl.Series("BETA", beta_hat, dtype=pl.Float64),
        pl.Series("P", p, dtype=pl.Float64),
        pl.Series("MLOG10P", mlog10p, dtype=pl.Float64),
    ])
    
    if trait == "binary":
        out = out.with_columns([
            pl.Series("N_CASE", np.full(m, int(n_case), dtype=int), dtype=pl.Int64),
            pl.Series("N_CONTROL", np.full(m, int(n_ctrl), dtype=int), dtype=pl.Int64),
        ])
    
    out = to_pandas(out)

    causal_snp_ids = _extract_causal_snp_ids(
        df=df,
        is_causal=is_causal,
        log=log,
        verbose=verbose
    )
    log.write("Genome-wide simulation completed successfully!", verbose=verbose)
    return out, causal_snp_ids