"""SNP density (Brisbane plot) data: variants within a window of each variant (pandas/numpy only).

The count uses ``gwaslab_agent.algorithm.density.signal.density_all_variants`` (the same as
``ops.get_density``); the input is not modified and a ``DENSITY`` column already present
is used as is.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab_agent.viz.prepare.manhattan import numeric_chrom_pos


def snp_density(df: pd.DataFrame, window_kb: float, species=None) -> pd.Series:
    """Number of variants within ``window_kb`` on each side of every variant.

    Parameters
    ----------
    df : DataFrame
        ``CHR`` and ``POS`` (and optionally ``DENSITY``, returned unchanged).
    window_kb : float

    Returns
    -------
    Series
        float, aligned with ``df.index``; NaN where CHR or POS is missing.
    """
    if "DENSITY" in df.columns:
        return pd.to_numeric(df["DENSITY"], errors="coerce").astype("float64")
    from gwaslab_agent.algorithm.density.signal import density_all_variants

    coords = numeric_chrom_pos(df, species)
    coords = coords.loc[coords["CHR"].notna() & coords["POS"].notna()]
    out = pd.Series(np.nan, index=df.index, dtype="float64")
    window = int(float(window_kb) * 1000)
    for _, g in coords.groupby("CHR", sort=False):
        g = g.sort_values("POS")
        out.loc[g.index] = density_all_variants(g["POS"].to_numpy(dtype="int64"), window)
    return out
