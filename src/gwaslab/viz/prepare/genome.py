"""Genome-wide x axis: cumulative positions, chromosome offsets, spans and tick centres.

One implementation of the v4 ``_quick_assign_i_with_rank`` arithmetic (used by mqq,
manhattan, miami, credible sets, heatmap through that wrapper), so every genome-wide
panel of a figure puts a variant at the same x.

Conventions
-----------
- ``CHR`` holds chromosome numbers (QC'd sumstats: X=23, Y=24, MT=25).
- Chromosome ``c`` starts at ``offsets[c]``; a variant's x is ``POS + offsets[CHR]``.
  ``offsets[c] = sum(max POS of chromosomes < c) + (c - 1) * chrpad * max POS``, where a
  chromosome without variants contributes 0 bp but still one pad.
- With a single chromosome x is ``POS`` (no offsets): regional panels keep bp.

Multi-panel figures (Miami, stacked Manhattan) compute ``chromosome_offsets`` once from
all studies and pass ``offsets=`` to :func:`genome_x` for each panel.
"""

from __future__ import annotations

from typing import Dict, Mapping, Optional, Sequence, Union

import numpy as np
import pandas as pd

Frames = Union[pd.DataFrame, Sequence[pd.DataFrame]]


def _as_frames(frames: Frames) -> list:
    return [frames] if isinstance(frames, pd.DataFrame) else list(frames)


def _positions(df: pd.DataFrame, chrom: str, pos: str, use_rank: bool) -> pd.Series:
    """bp, or the dense rank of POS within each chromosome (``use_rank``)."""
    if use_rank:
        return df.groupby(chrom)[pos].rank("dense", ascending=True)
    return df[pos]


def _cumulative_ends(frames: Frames, chrom: str = "CHR", pos: str = "POS", chrpad: float = 0.02,
                     use_rank: bool = False) -> Dict[int, float]:
    """v4 ``posdiccul``: end of chromosome ``i`` (incl. pads) for ``i`` in ``0..max CHR``."""
    frames = _as_frames(frames)
    per_chr: Dict = {}
    max_pos = None
    max_chr = None
    for df in frames:
        p = _positions(df, chrom, pos, use_rank)
        for c, m in p.groupby(df[chrom]).max().items():
            per_chr[c] = max(per_chr.get(c, m), m)
        mp = p.max()
        max_pos = mp if max_pos is None or mp > max_pos else max_pos
        mc = pd.to_numeric(df[chrom], errors="coerce").max(skipna=True)
        if not pd.isna(mc):
            max_chr = int(mc) if max_chr is None else max(max_chr, int(mc))
    if max_chr is None:
        raise ValueError("No valid CHR values available for x-axis assignment.")
    ends = {i: per_chr.get(i, 0) for i in range(max_chr + 1)}
    for i in range(1, max_chr + 1):
        ends[i] = ends[i - 1] + ends[i] + max_pos * chrpad
    return ends


def chromosome_offsets(frames: Frames, chrom: str = "CHR", pos: str = "POS", *, chrpad: float = 0.02,
                       use_rank: bool = False) -> Dict[int, float]:
    """Start of each chromosome on the genome x axis.

    Parameters
    ----------
    frames : DataFrame or sequence of DataFrame
        One study, or every study sharing the axis (the longest chromosome wins).
    chrom, pos : str
        Column names.
    chrpad : float
        Gap between chromosomes as a fraction of the largest position.
    use_rank : bool
        Space variants evenly (dense rank of POS within each chromosome) instead of by bp.

    Returns
    -------
    dict
        ``{chromosome number: offset}`` for ``1..max CHR``.
    """
    ends = _cumulative_ends(frames, chrom, pos, chrpad, use_rank)
    return {c: ends[c - 1] for c in range(1, max(ends) + 1)}


def _row_offsets(df: pd.DataFrame, chrom: str, pos: str, *, chrpad: float, use_rank: bool,
                 drop_chr_start: bool, ends: Optional[Mapping[int, float]]) -> pd.Series:
    """Per-row offset added to the position (v4 ``_ADD``)."""
    chrom_int = pd.to_numeric(df[chrom], errors="coerce").astype("Int64")
    if ends is None:
        ends = _cumulative_ends(df, chrom, pos, chrpad, use_rank)
    add = (chrom_int - 1).map(pd.Series(ends))
    if drop_chr_start:
        mins = _positions(df, chrom, pos, use_rank).groupby(df[chrom]).min().to_dict()
        max_chr = int(chrom_int.max())
        cum_min = {i: mins.get(i, 0) for i in range(max_chr + 1)}
        for i in range(1, max_chr + 1):
            cum_min[i] = cum_min[i - 1] + cum_min[i]
        add = add - (chrom_int - 1).map(pd.Series(cum_min))
    return add


def genome_x(df: pd.DataFrame, chrom: str = "CHR", pos: str = "POS", *, chrpad: float = 0.02,
             use_rank: bool = False, drop_chr_start: bool = False,
             offsets: Optional[Mapping[int, float]] = None) -> pd.Series:
    """Genome x of every row (float, aligned to ``df.index``; ``df`` is not modified).

    Parameters
    ----------
    df : DataFrame
        Needs ``chrom`` and ``pos`` columns.
    chrpad, use_rank : see :func:`chromosome_offsets`.
    drop_chr_start : bool
        Start each chromosome at its first variant instead of at bp 1 (removes the empty
        stretch before the first variant).
    offsets : dict, optional
        Shared offsets from :func:`chromosome_offsets` (multi-panel figures). Computed
        from ``df`` when omitted.

    Returns
    -------
    pandas.Series

    Notes
    -----
    A single-chromosome frame keeps bp only when ``offsets`` is omitted; with shared
    offsets every panel of a figure uses them, whatever chromosomes it holds.
    """
    positions = _positions(df, chrom, pos, use_rank)
    if offsets is None and df[chrom].nunique() == 1:
        return positions.astype("float64")
    ends = None if offsets is None else {c - 1: v for c, v in offsets.items()}
    add = _row_offsets(df, chrom, pos, chrpad=chrpad, use_rank=use_rank,
                       drop_chr_start=drop_chr_start, ends=ends)
    return (positions + add).astype("float64")


def chromosome_ticks(chrom: pd.Series, x: pd.Series) -> pd.Series:
    """Tick position of each chromosome: midpoint of its first and last variant.

    Returns
    -------
    pandas.Series
        Indexed by chromosome, sorted.
    """
    return x.groupby(chrom).agg(lambda v: (v.min() + v.max()) / 2)


def chromosome_spans(chrom: pd.Series, x: pd.Series) -> pd.DataFrame:
    """First and last x of each chromosome, its tick centre, and an alternating index.

    Returns
    -------
    pandas.DataFrame
        Columns ``CHR``, ``start``, ``end``, ``centre``, ``tone`` (0/1 alternating, for
        ``chromosome.colors``).
    """
    g = x.groupby(chrom)
    spans = pd.DataFrame({"start": g.min(), "end": g.max()})
    spans["centre"] = (spans["start"] + spans["end"]) / 2
    spans.index.name = "CHR"
    spans = spans.reset_index()
    spans["tone"] = np.arange(len(spans)) % 2
    return spans


def merge_spans(spans: Sequence[pd.DataFrame]) -> pd.DataFrame:
    """Chromosome spans covering every panel of a figure that shares one genome x axis.

    Parameters
    ----------
    spans : sequence of DataFrame
        :func:`chromosome_spans` of each panel (same offsets).

    Returns
    -------
    pandas.DataFrame
        ``CHR``, ``start`` (smallest), ``end`` (largest), ``centre`` and ``tone``, sorted by
        chromosome.
    """
    frames = [s for s in spans if len(s)]
    if not frames:
        return pd.DataFrame({"CHR": pd.Series(dtype="int64"), "start": pd.Series(dtype="float64"),
                             "end": pd.Series(dtype="float64"), "centre": pd.Series(dtype="float64"),
                             "tone": pd.Series(dtype="int64")})
    both = pd.concat(frames, ignore_index=True)
    out = both.groupby("CHR").agg(start=("start", "min"), end=("end", "max")).sort_index()
    out["centre"] = (out["start"] + out["end"]) / 2
    out = out.reset_index()
    out["tone"] = np.arange(len(out)) % 2
    return out
