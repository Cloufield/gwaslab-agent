"""Plot-ready LD block: an r2 matrix over the variants of a region (ARCHITECTURE.md §3 L3 viz).

The op computes LD (``gwaslab_agent.ops.ld.get_ld_matrix_from_vcf``) for the variants found in
the reference panel; :func:`ld_block_data` places those values on the grid of all region
variants (NaN where a variant has no LD) and :func:`triangle_mesh` gives the 45-degree
rotated cell corners drawn by the ``ld_block`` / ``contact_map`` layers. pandas/numpy only.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence, Tuple

import numpy as np
import pandas as pd


@dataclass
class LDBlock:
    """An LD matrix ready to draw.

    Attributes
    ----------
    r2 : numpy.ndarray
        ``n x n`` symmetric matrix, NaN for pairs without LD.
    pos : numpy.ndarray
        bp position of each variant (increasing).
    xspan : tuple of float
        ``(start, end)`` bp the triangle spans (the panel's x domain).
    highlight : numpy.ndarray
        bool per variant; highlighted variants get coloured connectors.
    ids : list of str
        Variant ids (for labels and tests).
    """

    r2: np.ndarray
    pos: np.ndarray
    xspan: Tuple[float, float]
    highlight: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=bool))
    ids: list = field(default_factory=list)

    def __post_init__(self) -> None:
        self.r2 = np.asarray(self.r2, dtype=float)
        self.pos = np.asarray(self.pos, dtype=float)
        n = len(self.pos)
        if self.r2.shape != (n, n):
            raise ValueError(f"r2 must be {n} x {n} for {n} positions, got {self.r2.shape}")
        if len(self.highlight) == 0:
            self.highlight = np.zeros(n, dtype=bool)
        self.highlight = np.asarray(self.highlight, dtype=bool)

    @property
    def n(self) -> int:
        return len(self.pos)


def ld_block_data(region_variants: pd.DataFrame, matched: pd.DataFrame, ld: np.ndarray, *,
                  xspan: Tuple[float, float], highlight: Optional[Sequence[str]] = None,
                  id_col: str = "SNPID", pos_col: str = "POS") -> LDBlock:
    """Place the LD of ``matched`` variants on the grid of all ``region_variants``.

    Parameters
    ----------
    region_variants : pandas.DataFrame
        All variants of the region (``POS``, ``SNPID``).
    matched : pandas.DataFrame
        Variants found in the reference panel, in the order of ``ld`` rows.
    ld : numpy.ndarray
        r2 between ``matched`` variants.
    xspan : tuple of float
        bp span of the drawn triangle.
    highlight : sequence of str, optional
        Variant ids to highlight.
    """
    region_variants = region_variants.sort_values(pos_col).drop_duplicates(pos_col)
    pos = region_variants[pos_col].to_numpy(dtype=float)
    index = {int(p): i for i, p in enumerate(pos)}
    ld = np.asarray(ld, dtype=float)
    rows = [index.get(int(p), -1) for p in matched[pos_col].to_numpy()[: ld.shape[0]]]
    keep = np.array([i for i, r in enumerate(rows) if r >= 0], dtype=int)
    grid = np.array([rows[i] for i in keep], dtype=int)
    r2 = np.full((len(pos), len(pos)), np.nan)
    if len(keep):
        r2[np.ix_(grid, grid)] = ld[np.ix_(keep, keep)]
    ids = region_variants[id_col].astype("string").tolist() if id_col in region_variants.columns else []
    hl = np.isin(ids, list(highlight)) if (highlight and ids) else np.zeros(len(pos), dtype=bool)
    return LDBlock(r2=r2, pos=pos, xspan=(float(xspan[0]), float(xspan[1])), highlight=hl, ids=ids)


def thin_ld_block(block: LDBlock, max_variants: Optional[int]) -> LDBlock:
    """At most ``max_variants`` variants, evenly spaced by rank; highlighted variants are kept.

    A wide region holds thousands of variants: one cell each makes the triangle unreadable
    (v4 has the same problem). ``None`` or a count at or above ``block.n`` returns ``block``.

    Parameters
    ----------
    block : LDBlock
    max_variants : int, optional

    Returns
    -------
    LDBlock
        The kept variants in position order; ``xspan`` unchanged.
    """
    if max_variants is None or block.n <= max_variants:
        return block
    keep = np.zeros(block.n, dtype=bool)
    keep[np.unique(np.round(np.linspace(0, block.n - 1, int(max_variants))).astype(int))] = True
    keep |= block.highlight
    idx = np.flatnonzero(keep)
    ids = [block.ids[i] for i in idx] if block.ids else []
    return LDBlock(r2=block.r2[np.ix_(idx, idx)], pos=block.pos[idx], xspan=block.xspan,
                   highlight=block.highlight[idx], ids=ids)


def triangle_mesh(edges_x: np.ndarray, edges_y: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Corners of the upper-triangle cells rotated 45 degrees, pointing down.

    For cell edges ``e`` (length n+1), corner ``(i, j)`` goes to
    ``u = (e_i + e_j) / 2`` and ``v = -(e_j - e_i) / 2``: the diagonal lies on ``v = 0``
    and pair ``(i, j)`` sits ``(e_j - e_i) / 2`` below it.

    Returns
    -------
    U, V : numpy.ndarray
        ``(n+1) x (n+1)`` corner coordinates for ``pcolormesh``.
    """
    ey = edges_x if edges_y is None else edges_y
    X, Y = np.meshgrid(np.asarray(edges_x, float), np.asarray(ey, float), indexing="ij")
    return (X + Y) / 2.0, -(Y - X) / 2.0


def rank_edges(n: int, xspan: Tuple[float, float]) -> np.ndarray:
    """n+1 equally spaced cell edges over ``xspan`` (one cell per variant, rank order)."""
    return np.linspace(xspan[0], xspan[1], n + 1)


def upper_triangle(values: np.ndarray) -> np.ma.MaskedArray:
    """``values`` with the lower triangle masked (diagonal kept)."""
    values = np.asarray(values, dtype=float)
    return np.ma.array(values, mask=np.tril(np.ones(values.shape, dtype=bool), k=-1))


#: Height of the connector band between the variant positions and the triangle, as a
#: fraction of the triangle depth.
CONNECTOR_BAND = 0.25


def ld_block_frame(xspan: Tuple[float, float]) -> Tuple[float, float, float]:
    """y of the triangle tip, of the position baseline and of the top of the panel.

    The triangle hangs below ``y = 0`` (depth = half the x span); variant positions sit
    on a baseline ``CONNECTOR_BAND`` x depth above it.
    """
    depth = (xspan[1] - xspan[0]) / 2.0
    bar = CONNECTOR_BAND * depth
    return -depth, bar, bar * 1.15
