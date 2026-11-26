"""QQ plot data: expected against observed -log10(P), and lambda GC (pandas/numpy only).

Expected values are the uniform plotting positions ``-log10((i - 0.5) / n)`` for the
``i``-th smallest P of ``n`` variants (per group when stratified). Inputs are never
modified.
"""

from __future__ import annotations

from typing import Optional, Sequence, Tuple

import numpy as np
import pandas as pd

#: Default minor-allele-frequency bins of the stratified QQ plot (lower, upper].
MAF_BINS: Tuple[Tuple[float, float], ...] = ((0.0, 0.01), (0.01, 0.05), (0.05, 0.25), (0.25, 0.5))


def _expected(n: int) -> np.ndarray:
    r"""Minus log10 of uniform plotting positions, largest first.

    Notes
    -----
    Pair the $i$th smallest P value of a group of $n$ observed
    variants with the expected position

    $$
    x_i=-\log_{10}\!\left(\frac{i-0.5}{n}\right).
    $$

    The positions are $(i-0.5)/n$ for every $n$, small groups included (R's `ppoints`
    switches to $(i-3/8)/(n+1/4)$ for $n \le 10$; GWASLab does not).

    References
    ----------
    [Q–Q plot, plotting positions](https://en.wikipedia.org/wiki/Q%E2%80%93Q_plot): Hazen's
    $(k-0.5)/n$. Hazen, A. (1914). Transactions of the American Society of Civil Engineers, 77, 1539–1669.
    """
    return -np.log10((np.arange(1, n + 1) - 0.5) / n)


def qq_points(mlog10p, maf=None, bins: Sequence[Tuple[float, float]] = MAF_BINS) -> pd.DataFrame:
    """Expected and observed -log10(P), sorted from the most significant down.

    Parameters
    ----------
    mlog10p : array-like
        Observed -log10(P); non-finite values are dropped.
    maf : array-like, optional
        Minor allele frequency per variant (aligned with ``mlog10p``); one group per bin
        of ``bins`` when given (variants outside every bin are dropped).
    bins : sequence of (lower, upper)
        MAF bins, lower bound exclusive (the first bin includes 0).

    Returns
    -------
    DataFrame
        Columns ``expected``, ``observed``, ``group`` (``"all"`` or ``"(lo, hi]"``).
    """
    obs = np.asarray(mlog10p, dtype="float64")
    ok = np.isfinite(obs)
    if maf is None:
        o = np.sort(obs[ok])[::-1]
        return pd.DataFrame({"expected": _expected(o.size), "observed": o, "group": "all"})
    maf = np.asarray(maf, dtype="float64")
    frames = []
    for lo, hi in bins:
        inbin = ok & (maf <= hi) & ((maf > lo) | ((lo == 0) & (maf >= 0)))
        o = np.sort(obs[inbin])[::-1]
        frames.append(pd.DataFrame({"expected": _expected(o.size), "observed": o, "group": f"({lo}, {hi}]"}))
    return pd.concat(frames, ignore_index=True)


def lambda_gc(mlog10p, chrom=None, *, include_xymt: bool = False, species=None) -> float:
    r"""Genomic inflation factor from the median of -log10(P).

    Parameters
    ----------
    mlog10p : array-like
        -log10(P).
    chrom : array-like, optional
        Chromosome numbers; variants on the sex chromosomes and MT of ``species`` (human:
        23, 24, 25) are left out unless ``include_xymt``.
    species : str, optional
        Species whose chromosome numbers are used (``schema.chromosomes``); human by default.

    Returns
    -------
    float
        NaN when no finite value is left.

    Notes
    -----
    $$
    \lambda_{\mathrm{QQ}}=\frac{\operatorname{median}_i\,\Phi^{-1}\!\left(10^{-m_i}/2\right)^2}{F_1^{-1}(0.5)}.
    $$

    The label is `get_gc` in MLOG10P mode at $q=0.5$
    (`algorithm.core.genomic_control.lambda_gc_from_mlog10p`): each $m=-\log_{10}P$
    is converted to its one-degree-of-freedom chi-square from the log tail, and the
    median chi-square is divided by the null median. Every `get_gc` route gives the
    same value for the same variants.

    The QQ plot label equals `get_gc(mode="MLOG10P", include_xymt=False)` on the
    variants the plot draws: duplicated variants (same CHR, POS, EA, NEA) are counted
    once and variants without a valid CHR/POS or P/MLOG10P are left out first. It can
    therefore differ from `get_gc` with its defaults (X, Y and MT included, every row).

    References
    ----------
    [Devlin & Roeder (1999)](https://pubmed.ncbi.nlm.nih.gov/11315092/). Genomic control for association studies. Biometrics, 55(4), 997–1004.
    """
    from gwaslab_agent.algorithm.core.genomic_control import lambda_gc_from_mlog10p

    v = np.asarray(mlog10p, dtype="float64")
    keep = np.isfinite(v)
    if chrom is not None and not include_xymt:
        c = pd.to_numeric(pd.Series(chrom), errors="coerce").to_numpy(dtype="float64")
        from gwaslab_agent.schema.chromosomes import non_autosome_numbers

        keep &= ~np.isin(c, non_autosome_numbers(species))
    if not keep.any():
        return float("nan")
    return lambda_gc_from_mlog10p(v[keep])


def maf_from_eaf(eaf) -> Optional[np.ndarray]:
    """Minor allele frequency ``min(EAF, 1 - EAF)``."""
    e = pd.to_numeric(pd.Series(eaf), errors="coerce").to_numpy(dtype="float64")
    return np.minimum(e, 1 - e)
