"""Genome-wide points for Manhattan-type panels (Manhattan, Miami, MQQ, SNP density).

pandas/numpy only; every function returns new values and leaves its input unchanged.

- :func:`mlog10p` — the plotted significance: ``MLOG10P``, or ``-log10(P)`` when only ``P``
  exists (a transformation, not QC; the sumstats are not modified).
- :func:`highlight_mask` — variants within a window of the highlighted variant IDs.
- :func:`highlight_groups` — the same, with the index of each highlighted locus (its colour).
- :func:`lead_rows` — lead variants (one per locus) to label.
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.viz.prepare.variants import chrom_numbers, significance

#: Columns searched, in order, for the variant IDs given in ``highlight``.
ID_COLUMNS = ("SNPID", "rsID")


def mlog10p(df: pd.DataFrame, *, op_name: str = "plot") -> pd.Series:
    """``MLOG10P`` as float, or ``-log10(P)`` (:func:`gwaslab_agent.viz.prepare.variants.significance`)."""
    return significance(df, op_name=op_name)


def numeric_chrom_pos(df: pd.DataFrame, species: Optional[str] = None) -> pd.DataFrame:
    """CHR (species chromosome numbers) and POS as numbers; rows that do not convert get NA."""
    return pd.DataFrame({"CHR": chrom_numbers(df["CHR"], species),
                         "POS": pd.to_numeric(df["POS"], errors="coerce")}, index=df.index)


def highlight_mask(points: pd.DataFrame, ids: Optional[Sequence[str]], window_kb: float,
                   id_columns: Sequence[str] = ID_COLUMNS) -> pd.Series:
    """True for variants within ``window_kb`` of any variant in ``ids`` (same chromosome).

    ``points`` needs ``CHR``, ``POS`` and at least one of ``id_columns``. IDs not found
    are ignored.
    """
    mask = pd.Series(False, index=points.index)
    if not ids:
        return mask
    wanted = set(map(str, ids))
    hits = pd.Series(False, index=points.index)
    for col in id_columns:
        if col in points.columns:
            hits |= points[col].astype("string").isin(wanted).fillna(False).astype(bool)
    window = float(window_kb) * 1000
    for chrom, pos in points.loc[hits, ["CHR", "POS"]].itertuples(index=False):
        mask |= (points["CHR"] == chrom) & ((points["POS"] - pos).abs() <= window)
    return mask


def highlight_groups(points: pd.DataFrame, ids: Optional[Sequence[str]], window_kb: float,
                     id_columns: Sequence[str] = ID_COLUMNS) -> pd.Series:
    """Index in ``ids`` of the highlighted locus of every variant (-1: not highlighted).

    Loci are taken in the order of ``ids`` (``highlight.colors`` in that order); a variant
    within ``window_kb`` of several highlighted variants belongs to the first. IDs not
    found are ignored. Without ``CHR``/``POS`` only the named variants are highlighted
    (Manhattan, trumpet).
    """
    group = pd.Series(-1, index=points.index, dtype="int64")
    if not ids:
        return group
    window = float(window_kb) * 1000
    has_pos = {"CHR", "POS"} <= set(points.columns)
    for i, wanted in enumerate(dict.fromkeys(map(str, ids))):
        hits = pd.Series(False, index=points.index)
        for col in id_columns:
            if col in points.columns:
                hits |= (points[col].astype("string") == wanted).fillna(False).astype(bool)
        if not has_pos:
            group[hits & (group < 0)] = i
            continue
        for chrom, pos in points.loc[hits, ["CHR", "POS"]].itertuples(index=False):
            near = (points["CHR"] == chrom) & ((points["POS"] - pos).abs() <= window) & (group < 0)
            group[near] = i
    return group


#: P levels of the marker size steps below the suggestive and significance levels (v4).
SIZE_STEP_P = 5e-4
DEFAULT_SUGGESTIVE = 5e-6


def significance_sizes(y: pd.Series, size: float, scale: float, sig_level: Optional[float],
                       suggestive_level: Optional[float] = None) -> pd.Series:
    """Marker diameter per point: ``size`` growing in three steps to ``size * scale``.

    Steps at P < 5e-4, P < ``suggestive_level`` (5e-6 when omitted) and P < ``sig_level``
    (``y`` is -log10 P), so significant peaks stand out as in v4. ``scale`` 1 keeps one size.
    """
    levels = [SIZE_STEP_P, suggestive_level or DEFAULT_SUGGESTIVE, sig_level or 5e-8]
    steps = sum((y > -np.log10(p)).astype("int64") for p in levels)
    return size * (1.0 + (float(scale) - 1.0) * steps / len(levels))


def lead_rows(points: pd.DataFrame, sig_level: float, window_kb: float) -> pd.DataFrame:
    """Lead variant of each significant locus (largest ``y``; loci split by ``window_kb``).

    Same clustering as ``ops.get_lead``: significant variants (``y >= -log10(sig_level)``)
    closer than ``window_kb`` on a chromosome form one locus.

    Returns
    -------
    DataFrame
        Rows of ``points``, sorted by ``x``.
    """
    threshold = -np.log10(sig_level)
    sig = points.loc[points["y"] >= threshold].sort_values(["CHR", "POS"])
    if sig.empty:
        return sig
    from gwaslab_agent.algorithm.leads.window import cluster_ids_from_positions

    locus = cluster_ids_from_positions(sig["CHR"].to_numpy(), sig["POS"].to_numpy(dtype="float64"),
                                       int(float(window_kb) * 1000))
    best = sig.groupby(locus)["y"].idxmax()
    return points.loc[best.to_numpy()].sort_values("x")
