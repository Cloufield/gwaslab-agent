"""Plot-ready phenogram data: chromosome sizes, centromeres and bands from a cytoband table,
the grid of chromosomes, and lead variants placed on it (ARCHITECTURE.md §3 L3 viz).

pandas/numpy only. Positions are in Mb, drawn downwards (``y = -Mb``) from the top of each
chromosome.
"""

from __future__ import annotations

import re
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.viz.prepare.label_positions import spread_intervals

DEFAULT_SPECIES = "homo sapiens"


@lru_cache(maxsize=None)
def _karyotype(species: Optional[str]) -> Tuple[Tuple[str, ...], Tuple[str, ...], Dict[int, str]]:
    """Autosomes, sex chromosomes and number -> name (sex chromosomes and MT) of a species."""
    from gwaslab_agent.schema.chromosomes import Chromosomes

    chroms = Chromosomes(species or DEFAULT_SPECIES)
    numbers = chroms.xymt_numbers()
    to_name = dict(zip(numbers[:len(chroms.sex_chromosomes)], chroms.sex_chromosomes))
    if chroms.mitochondrial:
        to_name[numbers[2]] = chroms.mitochondrial
    return tuple(chroms.autosomes), tuple(chroms.sex_chromosomes), to_name


def chrom_name(value, species: Optional[str] = None) -> str:
    """Chromosome name without ``chr`` from a number or a name, numbered as for ``species``
    (human: ``1``..``22``, ``X``=23, ``Y``=24, ``MT``=25; chicken: ``Z``=29, ``W``=30)."""
    to_name = _karyotype(species)[2]
    if isinstance(value, (int, np.integer)) or (isinstance(value, float) and float(value).is_integer()):
        n = int(value)
        return to_name.get(n, str(n))
    text = str(value).strip()
    text = text[3:] if text.lower().startswith("chr") else text
    if text.isdigit():
        return to_name.get(int(text), text)
    return text.upper()


def chromosome_table(cytobands: pd.DataFrame, *, include_sex_chr: bool = False,
                     species: Optional[str] = None) -> pd.DataFrame:
    """One row per chromosome: ``chrom, size, cen_start, cen_end`` (bp), in karyotype order
    (the autosomes of ``species``, then its sex chromosomes with ``include_sex_chr``).

    ``cytobands`` has ``CHR, START, END, STAIN`` (``gwaslab_agent.io.formats.tracks.read_cytobands``).
    The centromere is the extent of the ``acen`` bands (44-46% of the length when absent).
    """
    autosomes, sex, _ = _karyotype(species)
    names = cytobands["CHR"].map(lambda v: chrom_name(v, species))
    wanted = list(autosomes) + (list(sex) if include_sex_chr else [])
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


def chromosome_bands(cytobands: pd.DataFrame, chrom: str, species: Optional[str] = None) -> pd.DataFrame:
    """Bands of one chromosome: ``START, END, STAIN`` (bp)."""
    names = cytobands["CHR"].map(lambda v: chrom_name(v, species))
    return cytobands.loc[names == chrom, ["START", "END", "STAIN"]].reset_index(drop=True)


def grid_positions(chromosomes: pd.DataFrame, ncols: int) -> pd.DataFrame:
    """``chromosomes`` with ``row`` and ``col`` (karyotype order, ``ncols`` per row)."""
    out = chromosomes.reset_index(drop=True).copy()
    out["row"] = np.arange(len(out)) // ncols
    out["col"] = np.arange(len(out)) % ncols
    return out


def phenogram_hits(variants: pd.DataFrame, grid: pd.DataFrame, *, label_col: Optional[str] = None,
                   shape_col: Optional[str] = None, color_col: Optional[str] = None, chrom_col: str = "CHR",
                   pos_col: str = "POS", species: Optional[str] = None) -> pd.DataFrame:
    """Place variants on the chromosome grid.

    Returns
    -------
    pandas.DataFrame
        ``chrom, row, col, pos, y`` (``-Mb``), ``label`` (``label_col``, ``CHR:POS`` where
        it is missing; "" without ``label_col``), ``shape`` and
        ``color`` (values of ``shape_col`` / ``color_col``, or "") with ``shape_index`` and
        ``color_index`` (order of first appearance; 0 without the column). Variants on
        chromosomes not drawn are dropped.
    """
    cols = ["chrom", "row", "col", "pos", "y", "label", "shape", "shape_index", "color", "color_index"]
    if variants is None or len(variants) == 0:
        return pd.DataFrame(columns=cols)
    df = pd.DataFrame({"chrom": variants[chrom_col].map(lambda v: chrom_name(v, species)),
                       "pos": variants[pos_col].astype(float)})
    if label_col:  # a missing label falls back to CHR:POS, as in the other plots
        from gwaslab_agent.viz.prepare.labels import chr_pos

        text = variants[label_col].astype("string").str.strip().replace("", pd.NA)
        fallback = chr_pos(pd.DataFrame({"CHR": variants[chrom_col], "POS": variants[pos_col]}))
        df["label"] = text.fillna(fallback).fillna("").to_numpy()
    else:
        df["label"] = ""
    for key, col in (("shape", shape_col), ("color", color_col)):
        df[key] = variants[col].fillna("").astype("string").to_numpy() if col else ""
    df = df.merge(grid[["chrom", "row", "col"]], on="chrom", how="inner")
    df["y"] = -df["pos"] / 1e6
    for key in ("shape", "color"):
        order = list(dict.fromkeys(df[key]))
        df[f"{key}_index"] = df[key].map({g: i for i, g in enumerate(order)}).astype(int)
    return df.sort_values(["row", "col", "pos"]).reset_index(drop=True)[cols]


def phenogram_blocks(hits: pd.DataFrame, merge_bp: float = 0.0) -> pd.DataFrame:
    """Add ``block``: variants of one chromosome drawn as one annotation block.

    Neighbouring variants (by position) share a block when they carry the same label, or
    when at least one is unlabelled and they are at most ``merge_bp`` apart. Variants with
    different labels never share one. A block gets one label and one marker per group, so
    a locus found for several traits is written once.
    """
    out = hits.copy()
    out["block"] = pd.Series(dtype=int)
    if len(out) == 0:
        return out.astype({"block": int})
    block, ids = -1, []
    prev_key, prev_pos, prev_label = None, None, ""
    for r in out.sort_values(["row", "col", "pos"]).itertuples():
        key, label = (r.row, r.col), str(r.label)
        same = key == prev_key and (
            (label != "" and label == prev_label)
            or ((label == "" or prev_label == "") and r.pos - prev_pos <= merge_bp))
        if not same:
            block += 1
            prev_label = label
        elif label != "":
            prev_label = label
        ids.append((r.Index, block))
        prev_key, prev_pos = key, r.pos
    for i, b in ids:
        out.loc[i, "block"] = b
    return out.astype({"block": int})


def block_table(hits: pd.DataFrame) -> pd.DataFrame:
    """One row per block (``phenogram_blocks``): ``block, chrom, row, col, y`` (mean of
    its variants), ``label`` (first non-empty) and ``groups`` (sorted tuple of the
    ``(shape_index, color_index)`` pairs of its variants: one marker each)."""
    rows = []
    for b, sub in hits.groupby("block", sort=True):
        labels = [str(v) for v in sub["label"] if str(v) != ""]
        rows.append({"block": int(b), "chrom": sub["chrom"].iloc[0], "row": int(sub["row"].iloc[0]),
                     "col": int(sub["col"].iloc[0]), "y": float(sub["y"].mean()),
                     "label": labels[0] if labels else "",
                     "groups": tuple(sorted(set(zip(sub["shape_index"].astype(int), sub["color_index"].astype(int)))))})
    return pd.DataFrame(rows, columns=["block", "chrom", "row", "col", "y", "label", "groups"])


def wrap_label(text: str, max_chars: int) -> str:
    """Break a label at commas, semicolons or spaces into lines of at most ``max_chars``
    (a single longer word keeps its own line). ``max_chars <= 0`` keeps one line."""
    text = str(text)
    if max_chars <= 0 or len(text) <= max_chars:
        return text
    parts = [p for p in re.split(r"(?<=[,;])|\s+", text) if p]
    lines: List[str] = []
    for part in parts:
        if lines and len(lines[-1]) + len(part) <= max_chars:
            lines[-1] += part
        else:
            lines.append(part)
    return "\n".join(line.strip() for line in lines)


def choose_ncols(need: Sequence[float], available: float, max_cols: int) -> int:
    """Most chromosomes per row (at most ``max_cols``) whose rows fit ``available``.

    ``need`` is the width each chromosome needs (chromosome, leaders and labels), in
    karyotype order.
    """
    need = np.asarray(need, dtype=float)
    for n in range(max(1, min(max_cols, len(need))), 0, -1):
        if all(need[i:i + n].sum() <= available for i in range(0, len(need), n)):
            return n
    return 1


def column_x(grid: pd.DataFrame, need: Sequence[float], available: float, ncols: int) -> np.ndarray:
    """Left edge of each chromosome (same units as ``need``), in ``grid`` order.

    When every chromosome fits an equal slot of ``available / ncols`` the columns line up
    across rows; otherwise a row gives each chromosome its need plus an equal share of
    the space left, so chromosomes without labels stay evenly spaced.
    """
    need = np.asarray(need, dtype=float)
    slot = available / ncols
    x = np.zeros(len(grid))
    rows = grid["row"].to_numpy()
    for row in np.unique(rows):
        idx = np.flatnonzero(rows == row)
        if (need[idx] <= slot + 1e-9).all():
            x[idx] = np.arange(len(idx)) * slot
        else:
            widths = _fill_widths(need[idx], available)
            x[idx] = np.concatenate([[0.0], np.cumsum(widths[:-1])])
    return x


def _fill_widths(need: np.ndarray, available: float) -> np.ndarray:
    """Widths summing to ``available`` (when it is enough): each at least its ``need``,
    the narrow ones raised to one common width (water filling)."""
    order = np.sort(need)[::-1]
    level = available / len(need)
    for k in range(len(order)):  # the k widest keep their need; the rest share what is left
        level = (available - order[:k].sum()) / (len(order) - k)
        if order[k] <= level:
            break
    return np.maximum(need, level)


def stack_blocks(blocks: pd.DataFrame, heights: Sequence[float], gap: float,
                 ylims: Dict[int, Tuple[float, float]]) -> np.ndarray:
    """Centre ``y`` of each block: blocks of one chromosome do not overlap and stay in the
    row's ``(bottom, top)`` (``ylims``), as close to their variants as possible."""
    heights = np.asarray(heights, dtype=float)
    out = blocks["y"].to_numpy(float).copy()
    for (row, _col), idx in blocks.groupby(["row", "col"]).indices.items():
        lo, hi = ylims[int(row)]
        out[idx] = spread_intervals(out[idx], heights[idx], gap, lo, hi)
    return out


def stack_overflow(blocks: pd.DataFrame, heights: Sequence[float], gap: float,
                   ylims: Dict[int, Tuple[float, float]]) -> float:
    """Largest ratio of a chromosome's stacked block height to its row height (> 1: the
    blocks do not fit without overlapping)."""
    if len(blocks) == 0:
        return 0.0
    need = blocks.assign(h=np.asarray(heights, dtype=float) + gap).groupby(["row", "col"])["h"].sum()
    return float(max(v / (ylims[int(r)][1] - ylims[int(r)][0]) for (r, _c), v in need.items()))


__all__ = [
    "block_table", "chrom_name", "choose_ncols", "chromosome_bands", "chromosome_table", "column_x",
    "grid_positions", "phenogram_blocks", "phenogram_hits", "stack_blocks", "stack_overflow", "wrap_label",
]
