"""Genome-wide points for Manhattan-type panels (Manhattan, Miami, MQQ, SNP density).

pandas/numpy only; every function returns new values and leaves its input unchanged.

- :func:`mlog10p` — the plotted significance: ``MLOG10P``, or ``-log10(P)`` when only ``P``
  exists (a transformation, not QC; the sumstats are not modified).
- :func:`genome_points` — numeric CHR/POS, genome ``x``, ``y`` and the alternating
  chromosome ``tone`` of every plottable variant.
- :func:`highlight_mask` — variants within a window of the highlighted variant IDs.
- :func:`lead_rows` — lead variants (one per locus) to label.
"""

from __future__ import annotations

from typing import Iterable, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.viz.prepare.genome import chromosome_spans, genome_x

#: Columns searched, in order, for the variant IDs given in ``highlight``.
ID_COLUMNS = ("SNPID", "rsID")


def mlog10p(df: pd.DataFrame, *, op_name: str = "plot") -> pd.Series:
    """``MLOG10P`` as float, or ``-log10(P)`` when the frame has only ``P``.

    Raises
    ------
    InputError
        Neither ``MLOG10P`` nor ``P`` exists (``qc.fill_data`` adds them).
    """
    if "MLOG10P" in df.columns:
        return pd.to_numeric(df["MLOG10P"], errors="coerce").astype("float64")
    if "P" in df.columns:
        p = pd.to_numeric(df["P"], errors="coerce").astype("float64")
        with np.errstate(divide="ignore", invalid="ignore"):
            return -np.log10(p)
    raise InputError(f"{op_name} needs column MLOG10P or P", hint_op="qc.fill_data",
                     hint_command="gwaslab qc fill-data --in IN.gsf --cols MLOG10P --out IN.gsf")


def numeric_chrom_pos(df: pd.DataFrame) -> pd.DataFrame:
    """CHR and POS as numbers (``X``/``Y``/``MT`` -> 23/24/25); rows that do not convert get NA."""
    from gwaslab.ops.filter import chrom_as_number

    return pd.DataFrame({"CHR": chrom_as_number(df["CHR"]),
                         "POS": pd.to_numeric(df["POS"], errors="coerce")}, index=df.index)


def genome_points(df: pd.DataFrame, *, y: Optional[pd.Series] = None,
                  offsets: Optional[Mapping[int, float]] = None,
                  keep_columns: Iterable[str] = (), chrpad: float = 0.02) -> pd.DataFrame:
    """Plottable variants on the genome axis.

    Parameters
    ----------
    df : DataFrame
        Sumstats with ``CHR``, ``POS`` and ``MLOG10P`` or ``P`` (unless ``y`` is given).
    y : Series, optional
        Values on the y axis aligned with ``df``; :func:`mlog10p` by default.
    offsets : mapping, optional
        Shared chromosome offsets (``prepare.genome.chromosome_offsets``) for multi-panel
        figures; computed from ``df`` otherwise.
    keep_columns : iterable of str
        Columns of ``df`` carried over (IDs, the label column).
    chrpad : float
        Gap between chromosomes (fraction of the largest position).

    Returns
    -------
    DataFrame
        Columns ``CHR`` (int), ``POS``, ``x``, ``y``, ``tone`` (0/1) and ``keep_columns``;
        rows with a missing CHR, POS or y are dropped. Index = the rows of ``df``.
    """
    coords = numeric_chrom_pos(df)
    yv = mlog10p(df) if y is None else pd.to_numeric(y, errors="coerce").astype("float64")
    pts = coords.assign(y=yv)
    for col in keep_columns:
        if col in df.columns and col not in pts.columns:
            pts[col] = df[col]
    pts = pts.loc[pts["CHR"].notna() & pts["POS"].notna() & np.isfinite(pts["y"])]
    if pts.empty:
        return pts.assign(x=pd.Series(dtype="float64"), tone=pd.Series(dtype="int64"))
    pts = pts.assign(CHR=pts["CHR"].astype("int64"))
    pts = pts.assign(x=genome_x(pts, chrpad=chrpad, offsets=offsets))
    spans = chromosome_spans(pts["CHR"], pts["x"])
    tone = pd.Series(spans["tone"].to_numpy(), index=spans["CHR"].to_numpy())
    return pts.assign(tone=pts["CHR"].map(tone).astype("int64"))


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
    from gwaslab.algorithm.leads.window import cluster_ids_from_positions

    locus = cluster_ids_from_positions(sig["CHR"].to_numpy(), sig["POS"].to_numpy(dtype="float64"),
                                       int(float(window_kb) * 1000))
    best = sig.groupby(locus)["y"].idxmax()
    return points.loc[best.to_numpy()].sort_values("x")
