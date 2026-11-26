"""L2 ops: Z-score generation and genetic-variance calibration from reference-panel LD (X^T X model)."""
from __future__ import annotations

from typing import List, Literal, Optional, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.ops.simulate_vcf import (
    _chr_sort_key,
    _get_standardized_genotypes_for_block,
    _get_standardized_genotypes_for_chromosome,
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


def _binary_liability_mu_scale(n_case: int, n_ctrl: int, prevalence: Optional[float] = None) -> float:
    r"""Factor from a liability-scale effect to the mean case-control Z on the sqrt(N_eff) scale.

    Parameters
    ----------
    n_case, n_ctrl : int
        Numbers of cases and controls.
    prevalence : float, optional
        Population prevalence ``K`` in (0, 1); the sample case fraction when None.

    Returns
    -------
    float
        :math:`\phi(t_K) / (2K(1-K))` with :math:`t_K = \Phi^{-1}(1-K)`.

    Notes
    -----
    Under the liability threshold model with standardized genotype ``x``, per-variant
    liability effect ``b`` and case status ``y = 1[l > t_K]``, ``Cov(x, y) = \phi(t_K) b``.
    Cases and controls ascertained at sample case fraction ``P`` shift the genotype means
    by ``\phi(t_K) b / K`` and ``-\phi(t_K) b / (1-K)``, so the regression (Armitage trend)
    statistic has mean
    :math:`\sqrt{N P(1-P)}\,\phi(t_K) b/(K(1-K)) = \sqrt{N_{eff}}\,b\,\phi(t_K)/(2K(1-K))`
    with ``N_eff = 4/(1/n_case + 1/n_ctrl)``. Valid for small ``b``.
    """
    from scipy.stats import norm

    if prevalence is None:
        K = float(n_case) / float(n_case + n_ctrl)
    else:
        K = float(prevalence)
    if not 0.0 < K < 1.0:
        raise UsageError(f"prevalence must be in (0, 1), got {K}")
    return float(norm.pdf(norm.isf(K)) / (2.0 * K * (1.0 - K)))


def _simulate_z_from_panel(
    X: np.ndarray,
    beta: np.ndarray,
    N_eff: np.ndarray,
    *,
    lambda_gc: float = 1.0,
    sigma_strat: float = 0.0,
    rng: np.random.Generator,
    log: Log,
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
) -> np.ndarray:
    """Sparse fast path: i.i.d. null Z genome-wide, LD panel near causals only.

    Panel-window variants without a VCF match (CHR, POS, REF, ALT) keep Z = 0.
    """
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

        with log.muted():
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
            )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        if not n_ref_logged:
            log.write(f" -Reference panel samples (n_ref): {X.shape[0]}")
            n_ref_logged = True

        global_matched = global_indices[matched_local]
        with log.muted():
            z_block = _simulate_z_from_panel(
                X,
                beta_true[global_matched],
                N_eff[global_matched],
                lambda_gc=lambda_gc,
                sigma_strat=sigma_strat,
                rng=rng,
                log=log,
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
) -> np.ndarray:
    """Generate Z-scores with one genotype load per chromosome (ld_panel path).

    Variants without a VCF match (CHR, POS, REF, ALT) or monomorphic in the panel keep Z = 0.
    """

    m = df.height
    z = np.zeros(m, dtype=float)
    n_ref_logged = False

    for chr_val in chromosomes:
        if chr_val not in chr_to_indices:
            continue

        chr_indices = np.array(chr_to_indices[chr_val], dtype=int)
        global_start = int(chr_indices[0])
        global_end = int(chr_indices[-1]) + 1

        with log.muted():
            X, _, matched_local = _get_standardized_genotypes_for_chromosome(
                vcf_path=vcf_path,
                variant_df=df,
                start_idx=global_start,
                end_idx=global_end,
                vcf_chr_dict=vcf_chr_dict,
                tabix=tabix,
                mapper=mapper,
                log=log,
            )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        if not n_ref_logged:
            log.write(f" -Reference panel samples (n_ref): {X.shape[0]}")
            n_ref_logged = True

        global_matched = global_start + matched_local
        with log.muted():
            z_chr = _simulate_z_from_panel(
                X,
                beta_true[global_matched],
                N_eff[global_matched],
                lambda_gc=lambda_gc,
                sigma_strat=sigma_strat,
                rng=rng,
                log=log,
                mu_scale=mu_scale,
            )
        z[global_matched] = z_chr
        log.write(
            f" -Processed chromosome {chr_val}: {len(matched_local)} matched variants",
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
        )
        if X.shape[0] == 0 or X.shape[1] == 0:
            continue

        global_matched = global_start + matched_local
        beta_chr = beta_raw[global_matched]
        V_g_raw_total += _compute_V_g_block(X, beta_chr, X.shape[0])
        n_chr_processed += 1

    return V_g_raw_total, n_chr_processed


def _simulate_z_region_per_chromosome(
    df: pl.DataFrame,
    beta_true: np.ndarray,
    N_eff: np.ndarray,
    *,
    h2: Optional[float],
    mu_scale: float,
    lambda_gc: float,
    sigma_strat: float,
    vcf_path: str,
    tabix: Optional[bool],
    mapper: ChromosomeMapper,
    rng: np.random.Generator,
    log: Log,
) -> Tuple[np.ndarray, np.ndarray]:
    """Z-scores of a region table, one panel load and one independent draw per chromosome.

    With ``h2``, effects are rescaled once so that ``sum_c (1/n)||X_c beta_c||^2 = h2`` over
    the matched variants. Unmatched or monomorphic variants keep Z = 0.

    Returns
    -------
    tuple of numpy.ndarray
        (Z, possibly rescaled ``beta_true``).
    """
    chrom = np.asarray(df["CHR"].to_numpy(), dtype=str)
    panels = []
    for chr_val in pd.unique(chrom):
        rows = np.flatnonzero(chrom == chr_val)
        X, _, local = _get_standardized_genotypes_for_block(
            vcf_path=vcf_path, variant_df=df[rows], start_idx=0, end_idx=len(rows),
            tabix=tabix, mapper=mapper, log=log,
        )
        if X.shape[0] > 0 and X.shape[1] > 0:
            panels.append((rows[local], X))
    z = np.zeros(df.height, dtype=np.float64)
    if not panels:
        log.warning(" -No variants matched the reference panel; all Z are 0")
        return z, beta_true
    n_matched = sum(len(idx) for idx, _ in panels)
    log.write(f" -Reference panel samples (n_ref): {panels[0][1].shape[0]}")
    log.write(f" -Matched variants in panel: {n_matched}/{df.height}")
    if h2 is not None:
        V_g_raw = sum(_compute_V_g_block(X, beta_true[idx], X.shape[0]) for idx, X in panels)
        if V_g_raw <= 0:
            log.warning(" -Non-positive genetic variance; skipping h2 calibration")
        else:
            scale = float(np.sqrt(h2 / V_g_raw))
            beta_true = beta_true.copy()
            for idx, _ in panels:
                beta_true[idx] = beta_true[idx] * scale
            log.write(f" -Region h2 calibration: V_g_raw={V_g_raw:.6f}, scale={scale:.6f}, target h2={h2:.4f}")
    for idx, X in panels:
        z[idx] = _simulate_z_from_panel(X, beta_true[idx], N_eff[idx], lambda_gc=lambda_gc,
                                        sigma_strat=sigma_strat, rng=rng, log=log, mu_scale=mu_scale)
    return z, beta_true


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
