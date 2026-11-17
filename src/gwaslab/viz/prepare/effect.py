"""Rows of the effect-size (forest-style) plot: one block per variant, one row per study.

pandas/numpy only. Used by :func:`gwaslab.viz.plots.effect.plot_effect`.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError

MAX_VARIANTS = 100


def effect_rows(data: pd.DataFrame, *, label: str, hue: Optional[str] = None, gap: float = 1.0) -> pd.DataFrame:
    """Order variants by CHR/POS (or ``label``) and give each row a y position.

    Parameters
    ----------
    data : DataFrame
        One row per variant (or per variant and study when ``hue`` is set); BETA, SE.
    label : str
        Column naming the variant (tick label); rows with the same label form a block.
    hue : str, optional
        Column separating rows within a block (e.g. ``STUDY``).
    gap : float
        Empty rows between blocks.

    Returns
    -------
    DataFrame
        Input rows with BETA/SE present, plus ``Y`` (top block has the largest Y) and
        ``BLOCK_Y`` (the block centre, where its tick goes).

    Raises
    ------
    InputError
        Missing columns, no rows, or more than :data:`MAX_VARIANTS` variants.
    """
    miss = [c for c in ("BETA", "SE", label) + ((hue,) if hue else ()) if c not in data.columns]
    if miss:
        raise InputError(f"effect plot needs column(s) {', '.join(miss)}")
    df = data.dropna(subset=["BETA", "SE"])
    if df.empty:
        raise InputError("no variant with both BETA and SE to plot")
    n_var = df[label].nunique()
    if n_var > MAX_VARIANTS:
        raise InputError(f"too many variants to plot ({n_var}); the maximum is {MAX_VARIANTS} "
                         "(select some with variant_ids)")
    keys = [c for c in ("CHR", "POS") if c in df.columns] + [label] + ([hue] if hue else [])
    df = df.sort_values(keys, kind="stable").reset_index(drop=True)
    y = 0.0
    ys = np.zeros(len(df))
    centres = {}
    for name, g in df.groupby(label, sort=False):
        start = y
        for p in g.index:
            ys[p] = y
            y += 1
        centres[name] = (start + y - 1) / 2
        y += gap
    df["Y"] = -ys
    df["BLOCK_Y"] = -df[label].map(centres).astype(float)
    return df
