"""Trumpet-plot points: significant variants as (MAF, effect of the minor allele), highlights.

pandas/numpy only. Used by :func:`gwaslab_agent.viz.plots.trumpet.plot_trumpet`.
"""

from __future__ import annotations


import numpy as np
import pandas as pd


def trumpet_points(df: pd.DataFrame, *, sig_level: float, mlog10p: str = "MLOG10P", eaf: str = "EAF",
                   beta: str = "BETA") -> pd.DataFrame:
    """Variants with P <= ``sig_level`` (the rule of ``ops.get_lead``), with ``MAF`` and the
    effect of the minor allele.

    Returns
    -------
    DataFrame
        A copy of the significant rows (``MLOG10P``, or ``-log10(P)`` when the frame has
        only ``P``) with ``MAF = min(EAF, 1 - EAF)`` and
        ``BETA_MINOR`` (``BETA`` with the sign flipped where EAF > 0.5). Rows with a
        missing EAF, BETA or MLOG10P are dropped.
    """
    if mlog10p not in df.columns:  # P only: -log10(P)
        from gwaslab_agent.viz.prepare.variants import significance
        df = df.assign(**{mlog10p: significance(df, op_name="plot_trumpet")})
    keep = pd.to_numeric(df[mlog10p], errors="coerce").astype("float64") >= -np.log10(sig_level)
    out = df.loc[keep].dropna(subset=[eaf, beta, mlog10p]).copy()
    e = out[eaf].astype(float)
    out["MAF"] = np.minimum(e, 1 - e)
    out["BETA_MINOR"] = np.where(e > 0.5, -out[beta].astype(float), out[beta].astype(float))
    return out
