"""SNP annotations for partitioned LD scores: interval overlap and binning of continuous values.

The orchestration (reading BED, gene-set and PLINK files, writing ``.annot`` files) lives in
``gwaslab_agent.analysis.ldscore``.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike, NDArray


def interval_overlap_counts(positions: ArrayLike, starts: ArrayLike, ends: ArrayLike) -> NDArray[np.int64]:
    """Count the BED intervals that contain each 1-based position.

Parameters
----------
positions : array_like
    1-based base-pair positions on one chromosome, in any order.
starts, ends : array_like
    BED intervals on the same chromosome: 0-based start and exclusive end, ``start <= end``.

Returns
-------
numpy.ndarray
    ``counts[i] = #{k : starts[k] < positions[i] <= ends[k]}``.

Notes
-----
A SNP at 1-based position ``p`` is the BED interval ``[p - 1, p)``, which overlaps
``[s, e)`` exactly when ``s < p <= e``, the test of ``bedtools intersect`` used by LDSC
``make_annot.py``. Since ``e < p`` implies ``s < p``, the count is
``#{s < p} - #{e < p}``, two binary searches per position.
"""
    positions = np.asarray(positions, dtype=np.int64)
    starts = np.asarray(starts, dtype=np.int64)
    ends = np.asarray(ends, dtype=np.int64)
    if starts.shape != ends.shape or starts.ndim != 1:
        raise ValueError("starts and ends must be one-dimensional and of equal length")
    if np.any(starts > ends):
        raise ValueError("every interval must have start <= end")
    before = np.searchsorted(np.sort(starts), positions, side="left")
    ended = np.searchsorted(np.sort(ends), positions, side="left")
    return (before - ended).astype(np.int64)


def widen_intervals(starts: ArrayLike, ends: ArrayLike, window_bp: int) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    """Return BED intervals of 1-based inclusive regions widened by a window on both sides.

Parameters
----------
starts, ends : array_like
    1-based inclusive regions, such as gene transcription start and end.
window_bp : int
    Base pairs added on each side; the start is not moved below 1.

Returns
-------
tuple of numpy.ndarray
    0-based BED starts and exclusive ends: ``max(1, start - window) - 1`` and ``end + window``.

Notes
-----
This is the gene-set interval of LDSC ``make_annot.py --windowsize`` (Finucane et al. 2018).

References
----------
Finucane, H. K., et al. (2018). Heritability enrichment of specifically expressed genes
identifies disease-relevant tissues and cell types. Nature Genetics, 50(4), 621-629.
"""
    if window_bp < 0:
        raise ValueError("window_bp must be non-negative")
    starts = np.asarray(starts, dtype=np.int64)
    ends = np.asarray(ends, dtype=np.int64)
    return np.maximum(1, starts - window_bp) - 1, ends + window_bp


def cts_bin_edges(values: ArrayLike, breaks: Sequence[float]) -> tuple[NDArray[np.float64], list[str]]:
    """Return the bin edges and labels LDSC ``--cts-bin`` uses for one continuous variable.

Parameters
----------
values : array_like
    The variable over all SNPs to be binned.
breaks : sequence of float
    Interior break points.

Returns
-------
edges : numpy.ndarray
    Sorted edges; bin ``b`` holds values in ``(edges[b], edges[b + 1]]``.
labels : list of str
    ``<lower>_<upper>`` per bin, with the outermost edges named ``min`` and ``max``.

Notes
-----
As LDSC 1.0.1: when every break is at most the largest value, ``max + 1`` is added as the
top edge, and when every break is at least the smallest value, ``min - 1`` is added as the
bottom edge. Break labels use Python's ``str`` of the float. Values outside the outer edges
fall in no bin; :func:`cts_bin_index` rejects them.
"""
    values = np.asarray(values, dtype=float)
    if values.size == 0 or not np.all(np.isfinite(values)):
        raise ValueError("values must be finite and non-empty")
    cut = sorted(float(b) for b in breaks)
    if not cut:
        raise ValueError("give at least one break")
    vmax, vmin = float(values.max()), float(values.min())
    if all(b >= vmax for b in cut) or all(b <= vmin for b in cut):
        raise ValueError("all breaks lie outside the range of the variable")
    names: list[float | str] = list(cut)
    if all(b <= vmax for b in cut):
        names.append(vmax)
        cut.append(vmax + 1)
    if all(b >= vmin for b in cut):
        names.append(vmin)
        cut.append(vmin - 1)
    names = sorted(names)
    cut.sort()
    names[0], names[-1] = "min", "max"
    text = [str(x) for x in names]
    labels = [f"{text[i]}_{text[i + 1]}" for i in range(len(cut) - 1)]
    return np.asarray(cut, dtype=float), labels


def cts_bin_index(values: ArrayLike, edges: ArrayLike) -> NDArray[np.int64]:
    """Return the bin of each value for edges from :func:`cts_bin_edges`.

Parameters
----------
values : array_like
    Values to bin.
edges : array_like
    Sorted bin edges; bins are right-closed, ``(edges[b], edges[b + 1]]``.

Returns
-------
numpy.ndarray
    Bin index per value, from 0 to ``len(edges) - 2``.
"""
    values = np.asarray(values, dtype=float)
    edges = np.asarray(edges, dtype=float)
    index = np.searchsorted(edges, values, side="left") - 1
    outside = (index < 0) | (index > len(edges) - 2) | ~np.isfinite(values)
    if np.any(outside):
        raise ValueError(f"{int(outside.sum())} values lie outside the bin edges")
    return index.astype(np.int64)


def cts_annotation(indices: Sequence[ArrayLike], n_bins: Sequence[int]) -> NDArray[np.int64]:
    """Return the one-hot SNP-by-bin matrix of the cross classification of several binned variables.

Parameters
----------
indices : sequence of array_like
    Bin index of each SNP, one array per variable (from :func:`cts_bin_index`).
n_bins : sequence of int
    Number of bins of each variable.

Returns
-------
numpy.ndarray
    SNP-by-cell matrix with one 1 per row. Cells are ordered with the first variable
    varying slowest, the column order of LDSC ``--cts-bin``; empty cells are kept.
"""
    if len(indices) != len(n_bins) or not indices:
        raise ValueError("give one index array and one bin count per variable")
    cell = np.zeros(len(np.asarray(indices[0])), dtype=np.int64)
    for index, size in zip(indices, n_bins):
        index = np.asarray(index, dtype=np.int64)
        if index.shape != cell.shape:
            raise ValueError("index arrays must have equal length")
        cell = cell * int(size) + index
    out = np.zeros((len(cell), int(np.prod(n_bins))), dtype=np.int64)
    out[np.arange(len(cell)), cell] = 1
    return out


__all__: list[str] = [
    "cts_annotation",
    "cts_bin_edges",
    "cts_bin_index",
    "interval_overlap_counts",
    "widen_intervals",
]
