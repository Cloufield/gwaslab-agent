"""Plot-ready phenogram data: chromosome sizes, centromeres and bands from a cytoband table,
the grid of chromosomes, and lead variants placed on it (ARCHITECTURE.md §3 L3 viz).

pandas/numpy only. Positions are in Mb, drawn downwards (``y = -Mb``) from the top of each
chromosome.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

AUTOSOMES = [str(i) for i in range(1, 23)]
SEX = ["X", "Y"]
_NUMBER_TO_NAME = {23: "X", 24: "Y", 25: "MT"}


def chrom_name(value) -> str:
    """Chromosome name without ``chr`` (``1``..``22``, ``X``, ``Y``) from a number or a name."""
    if isinstance(value, (int, np.integer)) or (isinstance(value, float) and float(value).is_integer()):
        n = int(value)
        return _NUMBER_TO_NAME.get(n, str(n))
    text = str(value).strip()
    text = text[3:] if text.lower().startswith("chr") else text
    if text.isdigit():
        return _NUMBER_TO_NAME.get(int(text), text)
    return text.upper()


def chromosome_table(cytobands: pd.DataFrame, *, include_sex_chr: bool = False) -> pd.DataFrame:
    """One row per chromosome: ``chrom, size, cen_start, cen_end`` (bp), in karyotype order.

    ``cytobands`` has ``CHR, START, END, STAIN`` (``gwaslab.io.formats.tracks.read_cytobands``).
    The centromere is the extent of the ``acen`` bands (44-46% of the length when absent).
    """
    names = cytobands["CHR"].map(chrom_name)
    wanted = AUTOSOMES + (SEX if include_sex_chr else [])
    rows = []
    for name in wanted:
        bands = cytobands.loc[names == name]
        if len(bands) == 0:
            continue
        size = float(bands["END"].max())
        acen = bands.loc[bands["STAIN"] == "acen"]
        cen = (float(acen["START"].min()), float(acen["END"].max())) if len(acen) else (0.44 * size, 0.46 * size)
        rows.append({"chrom": name, "size": size, "cen_start": cen[0], "cen_end": cen[1]})
    return pd.DataFrame(rows, columns=["chrom", "size", "cen_start", "cen_end"])


def chromosome_bands(cytobands: pd.DataFrame, chrom: str) -> pd.DataFrame:
    """Bands of one chromosome: ``START, END, STAIN`` (bp)."""
    return cytobands.loc[cytobands["CHR"].map(chrom_name) == chrom, ["START", "END", "STAIN"]].reset_index(drop=True)


def grid_positions(chromosomes: pd.DataFrame, ncols: int) -> pd.DataFrame:
    """``chromosomes`` with ``row`` and ``col`` (karyotype order, ``ncols`` per row)."""
    out = chromosomes.reset_index(drop=True).copy()
    out["row"] = np.arange(len(out)) // ncols
    out["col"] = np.arange(len(out)) % ncols
    return out


def spread_positions(y: Sequence[float], min_gap: float, lo: float = -np.inf, hi: float = np.inf) -> np.ndarray:
    """Move 1-D label positions apart by at least ``min_gap``, staying in ``[lo, hi]``.

    Labels keep their order; each moves as little as a forward then a backward pass
    allows. When ``[lo, hi]`` is too short for all labels, they are spaced evenly in it.

    Returns
    -------
    numpy.ndarray
        New positions, in input order.
    """
    y = np.asarray(y, dtype=float)
    n = len(y)
    if n == 0:
        return y
    order = np.argsort(y, kind="stable")
    v = np.clip(y[order], lo, hi)
    if np.isfinite(lo) and np.isfinite(hi) and (n - 1) * min_gap > hi - lo:
        v = np.linspace(lo, hi, n) if n > 1 else np.array([(lo + hi) / 2])
    else:
        for i in range(1, n):
            v[i] = max(v[i], v[i - 1] + min_gap)
        if v[-1] > hi:
            v[-1] = hi
            for i in range(n - 2, -1, -1):
                v[i] = min(v[i], v[i + 1] - min_gap)
    out = np.empty(n)
    out[order] = v
    return out


def phenogram_hits(variants: pd.DataFrame, grid: pd.DataFrame, *, label_col: Optional[str] = None,
                   group_col: Optional[str] = None, chrom_col: str = "CHR", pos_col: str = "POS") -> pd.DataFrame:
    """Place variants on the chromosome grid.

    Returns
    -------
    pandas.DataFrame
        ``chrom, row, col, pos, y`` (``-Mb``), ``label`` (str or ""), ``group`` (str or
        "") and ``group_index`` (order of first appearance of the group; 0 without
        groups). Variants on chromosomes not drawn are dropped.
    """
    cols = ["chrom", "row", "col", "pos", "y", "label", "group", "group_index"]
    if variants is None or len(variants) == 0:
        return pd.DataFrame(columns=cols)
    df = pd.DataFrame({"chrom": variants[chrom_col].map(chrom_name), "pos": variants[pos_col].astype(float)})
    df["label"] = variants[label_col].fillna("").astype("string").to_numpy() if label_col else ""
    df["group"] = variants[group_col].fillna("").astype("string").to_numpy() if group_col else ""
    df = df.merge(grid[["chrom", "row", "col"]], on="chrom", how="inner")
    df["y"] = -df["pos"] / 1e6
    groups = list(dict.fromkeys(df["group"]))
    df["group_index"] = df["group"].map({g: i for i, g in enumerate(groups)}).astype(int)
    return df.sort_values(["row", "col", "pos"]).reset_index(drop=True)[cols]


def place_labels(hits: pd.DataFrame, min_gap: float, ylims: Dict[int, Tuple[float, float]]) -> pd.DataFrame:
    """Add ``label_y``: label positions of each chromosome spread ``min_gap`` apart (data units).

    ``ylims`` maps a grid row to its ``(bottom, top)``. Hits without a label keep
    ``label_y = y``.
    """
    out = hits.copy()
    out["label_y"] = out["y"].astype(float)
    labelled = out["label"] != ""
    for (row, _col), idx in out.loc[labelled].groupby(["row", "col"]).groups.items():
        lo, hi = ylims[int(row)]
        out.loc[idx, "label_y"] = spread_positions(out.loc[idx, "y"].to_numpy(), min_gap, lo, hi)
    return out


def marker_slots(hits: pd.DataFrame, tol: float) -> pd.Series:
    """Horizontal slot per hit: hits of one chromosome within ``tol`` of a previous one shift right."""
    slots = pd.Series(0, index=hits.index, dtype=int)
    for _, idx in hits.groupby(["row", "col"]).groups.items():
        sub = hits.loc[idx].sort_values("y", ascending=False)
        anchor, k = None, 0
        for i, y in zip(sub.index, sub["y"]):
            if anchor is not None and abs(anchor - y) <= tol:
                k += 1
            else:
                anchor, k = y, 0
            slots[i] = k
    return slots


#: Left margin of a chromosome inside its grid column (column units).
CHROM_OFFSET = 0.06


def chromosome_x(col: int) -> float:
    """Left edge of the chromosome in grid column ``col``."""
    return col + CHROM_OFFSET


def hit_coordinates(hits: pd.DataFrame, *, chrom_width: float, marker_step: float, gap: float) -> pd.DataFrame:
    """Add x coordinates of the ``phenogram_marks`` layer (column units).

    ``x0..x1`` spans the chromosome; the marker sits ``gap`` right of it, shifted by
    ``slot x marker_step`` (``marker_slots``) when variants are close; the label starts
    ``gap`` right of the furthest marker of its chromosome.
    """
    out = hits.copy()
    x = out["col"].astype(float) + CHROM_OFFSET
    slot = out["slot"] if "slot" in out.columns else 0
    out["x0"] = x
    out["x1"] = x + chrom_width
    out["xm"] = out["x1"] + gap + marker_step / 2 + slot * marker_step
    last = out.groupby(["row", "col"])["xm"].transform("max")
    out["xl"] = last + marker_step / 2 + gap
    return out


__all__ = [
    "CHROM_OFFSET", "chrom_name", "chromosome_bands", "chromosome_table", "chromosome_x", "grid_positions",
    "hit_coordinates", "marker_slots", "phenogram_hits", "place_labels", "spread_positions",
]
