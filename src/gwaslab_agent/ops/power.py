"""L2 ops for statistical power and the effect sizes that reach a target power."""

from __future__ import annotations

from contextlib import contextmanager
from typing import Optional, Tuple

import pandas as pd

from gwaslab_agent.algorithm.core.power import (
    PowerInputError,
    power_binary,
    power_contour_at_target,
    power_grid_binary,
    power_grid_quantitative,
    power_quantitative,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log


@contextmanager
def power_input_errors():
    """Report invalid numerical inputs using the public GWASLab error type."""
    try:
        yield
    except PowerInputError as exc:
        raise InputError(str(exc)) from exc


@power_input_errors()
def get_power(
    *,
    mode: str = "b",
    genotype_rr: Optional[float] = None,
    genotype_or: Optional[float] = None,
    beta: float = 0.3,
    eaf: float = 0.1,
    n: int = 10000,
    ncase: int = 2000,
    ncontrol: int = 15000,
    prevalence: float = 0.15,
    or_to_rr: Optional[bool] = None,
    daf: float = 0.2,
    sig_level: float = 5e-8,
    vary: float = 1,
    log: Log,
) -> float:
    """Calculate two-sided power for the requested trait and effect model."""
    if mode == "b":
        power = power_binary(
            genotype_rr=genotype_rr, genotype_or=genotype_or, beta=beta,
            daf=daf, ncase=ncase, ncontrol=ncontrol, prevalence=prevalence,
            sig_level=sig_level, use_or_to_rr=or_to_rr,
        )
    elif mode == "q":
        power = power_quantitative(beta, eaf, n, sig_level, vary)
    else:
        raise UsageError(f"mode must be 'b' or 'q', got {mode!r}")
    log.write(f"Expected power: {power}")
    return power


def _contour_table(grid, eafs, betas, target, log):
    pairs = power_contour_at_target(grid, eafs, betas, target)
    log.write(f"Found {len(pairs)} allele frequencies reaching target power {target}")
    return pd.DataFrame(pairs, columns=[0, 1], dtype=float)


@power_input_errors()
def get_beta(
    *,
    mode: str = "q",
    eaf_range: Tuple[float, float] = (0.0001, 0.5),
    beta_range: Tuple[float, float] = (0.0001, 10),
    t: float = 0.8,
    n: Optional[int] = None,
    sig_level: float = 5e-8,
    vary: float = 1,
    log: Log,
    n_matrix: int = 500,
) -> pd.DataFrame:
    """Return the smallest qualifying effect at each frequency for a quantitative trait."""
    if mode != "q":
        raise UsageError("use get_beta_binary for a binary trait")
    grid, eafs, betas = power_grid_quantitative(
        eaf_range, beta_range, n, sig_level, vary, n_matrix,
    )
    return _contour_table(grid, eafs, betas, t, log)


@power_input_errors()
def get_beta_binary(
    *,
    prevalence: Optional[float] = None,
    ncase: Optional[int] = None,
    ncontrol: Optional[int] = None,
    eaf_range: Tuple[float, float] = (0.0001, 0.5),
    beta_range: Tuple[float, float] = (0.0001, 10),
    t: float = 0.8,
    sig_level: float = 5e-8,
    log: Log,
    n_matrix: int = 500,
    or_to_rr: Optional[bool] = None,
) -> pd.DataFrame:
    """Return the smallest qualifying log-OR at each frequency for a binary trait."""
    grid, eafs, betas = power_grid_binary(
        eaf_range, beta_range, ncase, ncontrol, prevalence, sig_level, n_matrix,
        use_or_to_rr=or_to_rr,
    )
    return _contour_table(grid, eafs, betas, t, log)
