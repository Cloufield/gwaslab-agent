"""L2 ops: Z-score generation and genetic-variance calibration from reference-panel LD (X^T X model)."""
from __future__ import annotations

from typing import List, Literal, Optional, Tuple, Union

import numpy as np

from gwaslab.common.log import Log
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab.ops.simulate_vcf import (
    _chr_sort_key,
    _get_standardized_genotypes_for_block,
    _get_standardized_genotypes_for_chromosome,
    _make_blocks_by_bp,
)

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import polars as pl


def _compute_V_g_block(X: np.ndarray, beta_block: np.ndarray, n_samples: int) -> float:
    """Raw genetic variance contribution for one block: (1/n) ||X beta||^2."""
    if X.shape[0] == 0 or X.shape[1] == 0:
        return 0.0
    X_beta = X @ beta_block
    return float(np.dot(X_beta, X_beta) / float(n_samples))


def _binary_liability_mu_scale(n_case: int, n_ctrl: int) -> float:
    """Simplified probit liability attenuation on the linear predictor scale."""
    from scipy.stats import norm

    K = float(n_case) / float(n_case + n_ctrl)
    K = np.clip(K, 1e-6, 1.0 - 1e-6)
    z_p = norm.ppf(K)
    denom = norm.pdf(z_p)
    if denom <= 0:
        return 1.0
    return float(np.sqrt((K * (1.0 - K)) / denom))


def _simulate_z_from_panel(
    X: np.ndarray,
    beta: np.ndarray,
    N_eff: np.ndarray,
    *,
    lambda_gc: float = 1.0,
    sigma_strat: float = 0.0,
    rng: np.random.Generator,
    log: Log,
    verbose: bool = True,
    mu_scale: float = 1.0,
) -> np.ndarray:
    """Simulate Z-scores for matched variants using the X^T X LD model."""

    n_samples = X.shape[0]
    N_eff = np.clip(N_eff, 1.0, None)

    X_beta = X @ beta
    R_beta = (X.T @ X_beta) / float(n_samples)
    mu_causal = np.sqrt(N_eff) * R_beta * float(mu_scale)

    u = rng.standard_normal(n_samples)
    epsilon_0 = (X.T @ u) / np.sqrt(float(n_samples))
    epsilon = lambda_gc * epsilon_0

    b_strat = np.zeros_like(mu_causal, dtype=np.float64)
    if sigma_strat > 0.0:
        v = rng.standard_normal(n_samples)
        b_strat = sigma_strat * (X.T @ v) / np.sqrt(float(n_samples))

    z = mu_causal + b_strat + epsilon
    return np.where(np.isfinite(z), z, 0.0).astype(np.float64)


def _calibrate_beta_to_h2(
    beta: np.ndarray,
    X: np.ndarray,
    matched_indices: np.ndarray,
    h2: float,
    *,
    log: Log,
    verbose: bool = True,
) -> Tuple[np.ndarray, float, float]:
    """Rescale beta so (1/n)||X beta||^2 matches target h2 on matched variants."""
    n_samples = X.shape[0]
    beta_m = beta[matched_indices]
    V_g_raw = _compute_V_g_block(X, beta_m, n_samples)
    if V_g_raw <= 0:
        log.warning(" -Non-positive genetic variance; skipping h2 calibration", verbose=verbose)
        return beta, V_g_raw, 1.0
    scale = np.sqrt(h2 / V_g_raw)
    beta_scaled = beta.copy()  # numpy array written in place below
    beta_scaled[matched_indices] = beta_m * scale
    return beta_scaled, V_g_raw, float(scale)


def _global_block_index_bounds(
    chr_indices: np.ndarray,
    start_i: int,
    end_i: int,
    df_height: int,
) -> Tuple[int, int]:
    """Map block-local indices to global dataframe row bounds."""
    global_start = int(chr_indices[start_i])
    if end_i < len(chr_indices):
        global_end = int(chr_indices[end_i])
    else:
        global_end = min(
            int(chr_indices[-1] + 1) if len(chr_indices) > 0 else global_start,
            df_height,
        )
    return global_start, global_end


def _accumulate_V_g_raw_for_chromosomes(
    vcf_path: str,
    df: pl.DataFrame,
    beta_raw: np.ndarray,
    chromosomes: List[Union[int, str]],
    chr_to_indices: dict,
    pos: np.ndarray,
    window_bp: int,
    vcf_chr_dict: Optional[dict],
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    *,
    log: Log,
    verbose: bool = False,
) -> Tuple[float, int]:
    """Sum raw genetic variance across all chromosome blocks (for h2 calibration)."""

    V_g_raw_total = 0.0
    n_blocks_processed = 0

    for chr_val in chromosomes:
        if chr_val not in chr_to_indices:
            continue

        chr_indices = np.array(chr_to_indices[chr_val])
        chr_pos = pos[chr_indices]
        blocks = _make_blocks_by_bp(chr_pos, int(window_bp))

        for start_i, end_i in blocks:
            global_start, global_end = _global_block_index_bounds(
                chr_indices, start_i, end_i, df.height
            )
            X, _, matched_indices = _get_standardized_genotypes_for_block(
                vcf_path=vcf_path,
                variant_df=df,
                start_idx=global_start,
                end_idx=global_end,
                region=None,
                vcf_chr_dict=vcf_chr_dict,
                tabix=tabix,
                mapper=mapper,
                log=log,
                verbose=verbose,
            )
            if X.shape[0] == 0 or X.shape[1] == 0:
                continue

            global_matched = global_start + matched_indices
            beta_block = beta_raw[global_matched]
            V_g_raw_total += _compute_V_g_block(X, beta_block, X.shape[0])
            n_blocks_processed += 1

    return V_g_raw_total, n_blocks_processed



def _accumulate_V_g_from_causal_snps(
    vcf_path: str,
    df: pl.DataFrame,
    beta_raw: np.ndarray,
    is_causal: np.ndarray,
    vcf_chr_dict: Optional[dict],
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    *,
    log: Log,
    verbose: bool = False,
) -> Tuple[float, int]:
    """Sum raw genetic variance using only causal SNP genotypes (sparse mode)."""

    causal_indices = np.where(is_causal)[0]
    if len(causal_indices) == 0:
        return 0.0, 0

    chr_array = df["CHR"].to_numpy()
    pos_array = df["POS"].to_numpy().astype(np.int64)
    chr_to_causals: dict = {}
    for idx in causal_indices:
        chr_val = chr_array[idx]
        if chr_val not in chr_to_causals:
            chr_to_causals[chr_val] = []
        chr_to_causals[chr_val].append(int(idx))

    V_g_raw_total = 0.0
    n_causal_matched = 0
    n_samples = 0

    for chr_val, idx_list in chr_to_causals.items():
        idx_arr = np.array(idx_list, dtype=int)
        start_pos = int(pos_array[idx_arr].min())
        end_pos = int(pos_array[idx_arr].max())

        sub_df = df[idx_arr.tolist()]
        X, _, matched_local = _get_standardized_genotypes_for_block(
            vcf_path=vcf_path,
            variant_df=sub_df,
            start_idx=0,
            end_idx=sub_df.height,
            region=(chr_val, start_pos, end_pos),
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            log=log,
            verbose=verbose,
        )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        n_samples = X.shape[0]
        global_matched = idx_arr[matched_local]
        beta_causal = beta_raw[global_matched]
        V_g_raw_total += _compute_V_g_block(X, beta_causal, n_samples)
        n_causal_matched += len(global_matched)

    return V_g_raw_total, n_causal_matched


def _merge_causal_ld_windows(
    df: pl.DataFrame,
    is_causal: np.ndarray,
    ld_window_bp: int,
) -> List[Tuple[str, int, int]]:
    """Merge overlapping LD windows around causal variants."""
    causal_indices = np.where(is_causal)[0]
    if len(causal_indices) == 0:
        return []

    chr_array = df["CHR"].to_numpy()
    pos_array = df["POS"].to_numpy().astype(np.int64)

    by_chr: dict = {}
    for idx in causal_indices:
        chr_key = str(chr_array[idx])
        pos = int(pos_array[idx])
        start = max(1, pos - int(ld_window_bp))
        end = pos + int(ld_window_bp)
        by_chr.setdefault(chr_key, []).append((start, end))

    merged: List[Tuple[str, int, int]] = []
    for chr_key, intervals in by_chr.items():
        intervals.sort()
        cur_start, cur_end = intervals[0]
        for start, end in intervals[1:]:
            if start <= cur_end:
                cur_end = max(cur_end, end)
            else:
                merged.append((chr_key, cur_start, cur_end))
                cur_start, cur_end = start, end
        merged.append((chr_key, cur_start, cur_end))

    merged.sort(key=lambda x: _chr_sort_key(x[0]))
    return merged


def _build_panel_mask(
    df: pl.DataFrame,
    windows: List[Tuple[str, int, int]],
) -> np.ndarray:
    """Boolean mask for variants inside any causal LD window."""
    import polars as pl
    if len(windows) == 0:
        return np.zeros(df.height, dtype=bool)

    condition = None
    for chr_val, start, end in windows:
        chr_cond = (
            (pl.col("CHR").cast(pl.Utf8) == str(chr_val))
            & (pl.col("POS") >= int(start))
            & (pl.col("POS") <= int(end))
        )
        condition = chr_cond if condition is None else (condition | chr_cond)

    return df.select(condition).to_series().to_numpy()


def _simulate_z_iid_far(
    df: pl.DataFrame,
    beta_true: np.ndarray,
    N_eff: np.ndarray,
    is_causal: np.ndarray,
    vcf_path: str,
    ld_window_bp: int,
    lambda_gc: float,
    sigma_strat: float,
    mu_scale: float,
    vcf_chr_dict: Optional[dict],
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    rng: np.random.Generator,
    *,
    log: Log,
    verbose: bool = True,
) -> np.ndarray:
    """Sparse fast path: i.i.d. null Z genome-wide, LD panel near causals only."""
    import polars as pl

    m = df.height
    z = np.zeros(m, dtype=float)
    windows = _merge_causal_ld_windows(df, is_causal, ld_window_bp)
    panel_mask = _build_panel_mask(df, windows)
    n_null = int((~panel_mask).sum())

    if n_null > 0:
        z[~panel_mask] = rng.standard_normal(n_null) * float(lambda_gc)
        if sigma_strat > 0.0:
            z[~panel_mask] += rng.standard_normal(n_null) * float(sigma_strat)

    log.write(
        f" -iid_far: {n_null} null variants, {int(panel_mask.sum())} panel variants in {len(windows)} LD windows",
        verbose=verbose,
    )

    n_ref_logged = False
    for chr_val, start, end in windows:
        sub_df = (
            df.with_row_index("_row_idx")
            .filter(
                (pl.col("CHR").cast(pl.Utf8) == str(chr_val))
                & (pl.col("POS") >= int(start))
                & (pl.col("POS") <= int(end))
            )
            .sort("POS")
        )
        if sub_df.height == 0:
            continue

        global_indices = sub_df["_row_idx"].to_numpy().astype(int)
        sub_variants = sub_df.drop("_row_idx")

        X, _, matched_local = _get_standardized_genotypes_for_block(
            vcf_path=vcf_path,
            variant_df=sub_variants,
            start_idx=0,
            end_idx=sub_variants.height,
            region=(chr_val, start, end),
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            log=log,
            verbose=False,
        )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        if not n_ref_logged:
            log.write(f" -Reference panel samples (n_ref): {X.shape[0]}", verbose=verbose)
            n_ref_logged = True

        global_matched = global_indices[matched_local]
        z_block = _simulate_z_from_panel(
            X,
            beta_true[global_matched],
            N_eff[global_matched],
            lambda_gc=lambda_gc,
            sigma_strat=sigma_strat,
            rng=rng,
            log=log,
            verbose=False,
            mu_scale=mu_scale,
        )
        z[global_matched] = z_block

    return z


def _simulate_z_ld_panel_per_chromosome(
    df: pl.DataFrame,
    beta_true: np.ndarray,
    N_eff: np.ndarray,
    chromosomes: List[Union[int, str]],
    chr_to_indices: dict,
    pos: np.ndarray,
    vcf_path: str,
    vcf_chr_dict: Optional[dict],
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    lambda_gc: float,
    sigma_strat: float,
    mu_scale: float,
    rng: np.random.Generator,
    *,
    log: Log,
    verbose: bool = True,
) -> np.ndarray:
    """Generate Z-scores with one genotype load per chromosome (ld_panel path)."""

    m = df.height
    z = np.zeros(m, dtype=float)
    n_ref_logged = False

    for chr_val in chromosomes:
        if chr_val not in chr_to_indices:
            continue

        chr_indices = np.array(chr_to_indices[chr_val], dtype=int)
        global_start = int(chr_indices[0])
        global_end = int(chr_indices[-1]) + 1

        X, _, matched_local = _get_standardized_genotypes_for_chromosome(
            vcf_path=vcf_path,
            variant_df=df,
            start_idx=global_start,
            end_idx=global_end,
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            log=log,
            verbose=False,
        )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        if not n_ref_logged:
            log.write(f" -Reference panel samples (n_ref): {X.shape[0]}", verbose=verbose)
            n_ref_logged = True

        global_matched = global_start + matched_local
        z_chr = _simulate_z_from_panel(
            X,
            beta_true[global_matched],
            N_eff[global_matched],
            lambda_gc=lambda_gc,
            sigma_strat=sigma_strat,
            rng=rng,
            log=log,
            verbose=False,
            mu_scale=mu_scale,
        )
        z[global_matched] = z_chr
        log.write(
            f" -Processed chromosome {chr_val}: {len(matched_local)} matched variants",
            verbose=verbose,
        )

    return z


def _accumulate_V_g_ld_panel_per_chromosome(
    vcf_path: str,
    df: pl.DataFrame,
    beta_raw: np.ndarray,
    chromosomes: List[Union[int, str]],
    chr_to_indices: dict,
    vcf_chr_dict: Optional[dict],
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    *,
    log: Log,
    verbose: bool = False,
) -> Tuple[float, int]:
    """Accumulate raw genetic variance with one genotype load per chromosome."""

    V_g_raw_total = 0.0
    n_chr_processed = 0

    for chr_val in chromosomes:
        if chr_val not in chr_to_indices:
            continue

        chr_indices = np.array(chr_to_indices[chr_val], dtype=int)
        global_start = int(chr_indices[0])
        global_end = int(chr_indices[-1]) + 1

        X, _, matched_local = _get_standardized_genotypes_for_chromosome(
            vcf_path=vcf_path,
            variant_df=df,
            start_idx=global_start,
            end_idx=global_end,
            vcf_chr_dict=vcf_chr_dict,
            tabix=tabix,
            mapper=mapper,
            log=log,
            verbose=verbose,
        )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        global_matched = global_start + matched_local
        beta_chr = beta_raw[global_matched]
        V_g_raw_total += _compute_V_g_block(X, beta_chr, X.shape[0])
        n_chr_processed += 1

    return V_g_raw_total, n_chr_processed


def _resolve_null_mode(
    mode: str,
    null_mode: Optional[Literal["ld_panel", "iid_far"]],
) -> Literal["ld_panel", "iid_far"]:
    """Default sparse simulations to iid_far unless explicitly overridden."""
    if null_mode is not None:
        return null_mode
    if mode == "sparse":
        return "iid_far"
    return "ld_panel"

