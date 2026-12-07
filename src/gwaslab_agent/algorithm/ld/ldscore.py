"""LD scores from reference-panel hardcalls (Bulik-Sullivan et al. 2015).

The orchestration (reading PLINK files, annotations, writing LDSC files) lives in
``gwaslab_agent.analysis.ldscore``.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

#: Chunk size of the LDSC 1.0.1 ``--l2`` loop, whose windows ``ldsc_window_lefts`` reproduces.
LDSC_CHUNK_SIZE = 50
#: MAF threshold of the ``.M_5_50`` SNP count.
M_5_50_MAF = 0.05


def window_lefts(coords: ArrayLike, max_dist: float) -> NDArray[np.int64]:
    """Return the leftmost SNP inside each SNP's LD window.

Parameters
----------
coords : array_like
    Sorted SNP coordinates on one chromosome (SNP index, base pair or centimorgan).
max_dist : float
    Window half-width in the units of ``coords``.

Returns
-------
numpy.ndarray
    ``lefts[j] = min{k : coords[j] - coords[k] <= max_dist}``.

Notes
-----
SNPs ``i < j`` are in each other's window exactly when ``i >= lefts[j]``, that is when
``|coords[j] - coords[i]| <= max_dist``, the window of LDSC ``--ld-wind-*``.
"""
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 1:
        raise ValueError("coords must be one-dimensional")
    if np.any(np.diff(coords) < 0):
        raise ValueError("coords must be sorted in increasing order")
    if not max_dist >= 0:
        raise ValueError("max_dist must be non-negative")
    return np.searchsorted(coords, coords - max_dist, side="left").astype(np.int64)


def ldsc_window_lefts(lefts: ArrayLike, chunk_size: int = LDSC_CHUNK_SIZE) -> NDArray[np.int64]:
    """Return the effective window lefts of the chunked LDSC 1.0.1 ``--l2`` loop.

Parameters
----------
lefts : array_like
    Exact window lefts from :func:`window_lefts`.
chunk_size : int
    LDSC ``--chunk-size`` (default 50).

Returns
-------
numpy.ndarray
    Lefts such that ``ld_scores`` sums the same SNP pairs as LDSC.

Notes
-----
LDSC processes SNPs in chunks of ``c`` and pairs every SNP of the chunk starting at
``s`` with SNPs from ``c * floor(lefts[s] / c)`` onwards, so pairs up to ``2c - 2`` SNPs
outside the window are counted. All pairs among the first ``b0`` SNPs are counted, where
``b0`` is the first SNP whose window excludes SNP 0, rounded up to a multiple of ``c``.
The result therefore depends on ``chunk_size``; ``chunk_size=1`` gives the exact window.
"""
    lefts = np.asarray(lefts, dtype=np.int64)
    if chunk_size < 1:
        raise ValueError("chunk_size must be positive")
    m = len(lefts)
    out = np.zeros(m, dtype=np.int64)
    first = np.flatnonzero(lefts > 0)
    b0 = -(-int(first[0] if first.size else m) // chunk_size) * chunk_size
    if b0 >= m:
        return out
    starts = (np.arange(b0, m) // chunk_size) * chunk_size
    out[b0:] = (lefts[starts] // chunk_size) * chunk_size
    return out


def hardcall_maf(counts: ArrayLike) -> NDArray[np.float64]:
    """Return the minor allele frequency among called samples.

Parameters
----------
counts : array_like
    Counts of hardcalls 0, 1, 2 and missing, one row per variant.

Returns
-------
numpy.ndarray
    MAF per variant; 0 where no sample is called.
"""
    counts = np.asarray(counts, dtype=float)
    called = counts[:, :3].sum(axis=1)
    freq = np.divide(counts[:, 1] + 2 * counts[:, 2], 2 * called,
                     out=np.zeros(len(counts)), where=called > 0)
    return np.minimum(freq, 1 - freq)


def ldscore_snp_filter(counts: ArrayLike, maf_min: float = 0.0) -> NDArray[np.bool_]:
    """Select SNPs that enter the LD score calculation.

Parameters
----------
counts : array_like
    Counts of hardcalls 0, 1, 2 and missing, one row per variant.
maf_min : float
    Keep SNPs with MAF strictly above this value (LDSC ``--maf``; 0 drops monomorphic SNPs).

Returns
-------
numpy.ndarray
    Boolean mask of kept SNPs.

Notes
-----
As LDSC, SNPs whose samples are all heterozygous or missing are also dropped.
"""
    counts = np.asarray(counts)
    n = counts[:, :4].sum(axis=1)
    het_or_missing = counts[:, 1] + counts[:, 3]
    return (hardcall_maf(counts) > maf_min) & (het_or_missing < n)


def standardize_hardcalls(calls: ArrayLike, dtype: type = np.float64) -> NDArray:
    """Standardize hardcalls to mean 0 and variance 1 per variant.

Parameters
----------
calls : array_like
    Variant-by-sample allele counts with missing calls encoded as negative values.
dtype : type
    Floating dtype of the result.

Returns
-------
numpy.ndarray
    Variant-by-sample matrix. Missing calls are set to the variant mean before scaling,
    the variance divides by the number of samples, and constant variants are left
    centered (scale 1), as in LDSC.
"""
    calls = np.asarray(calls)
    missing = calls < 0
    x = calls.astype(dtype)
    x[missing] = 0
    called = np.maximum(calls.shape[1] - missing.sum(axis=1), 1)
    x -= (x.sum(axis=1) / called).astype(dtype)[:, None]
    x[missing] = 0
    sd = np.sqrt(np.einsum("ij,ij->i", x, x) / calls.shape[1]).astype(dtype)
    sd[sd == 0] = 1
    x /= sd[:, None]
    return x


def unbiased_r2(r: NDArray, n_samples: int) -> NDArray:
    """Return the bias-corrected squared correlation ``r^2 - (1 - r^2) / (n - 2)``.

Parameters
----------
r : numpy.ndarray
    Sample Pearson correlations, modified in place.
n_samples : int
    Number of samples behind ``r``.

Returns
-------
numpy.ndarray
    ``r`` holding the corrected values.

References
----------
Bulik-Sullivan, B. K., et al. (2015). LD Score regression distinguishes confounding from
polygenicity in genome-wide association studies. Nature Genetics, 47(3), 291-295.
"""
    denom = n_samples - 2 if n_samples > 2 else n_samples
    np.square(r, out=r)
    r *= 1 + 1 / denom
    r -= 1 / denom
    return r


def ld_scores(
    read_block: Callable[[int, int], NDArray],
    lefts: ArrayLike,
    annot: ArrayLike | None,
    n_samples: int,
    *,
    targets: ArrayLike | None = None,
    chunk_size: int = 512,
    dtype: type = np.float64,
    path: Literal["auto", "dense", "targeted"] = "auto",
) -> NDArray[np.float64]:
    """Compute partitioned LD scores ``L2[j, k] = sum_i r2_ij * annot[i, k]`` over a window.

Parameters
----------
read_block : callable
    ``read_block(start, stop)`` returns standardized genotypes of SNPs ``start..stop-1``
    as a variant-by-sample array (see :func:`standardize_hardcalls`). Called on
    consecutive ranges in increasing order.
lefts : array_like
    Non-decreasing window lefts: SNPs ``i <= j`` are paired when ``i >= lefts[j]``
    (:func:`window_lefts`, or :func:`ldsc_window_lefts` to reproduce LDSC).
annot : array_like or None
    SNP-by-annotation matrix; ``None`` for a single all-ones annotation.
n_samples : int
    Number of samples in each block.
targets : array_like of bool, optional
    SNPs whose LD scores are needed; others are returned as NaN. All SNPs by default.
chunk_size : int
    SNPs (dense path) or target SNPs (targeted path) per matrix product. The result
    does not depend on it.
dtype : type
    Floating dtype of the correlation products. ``read_block`` should return this dtype.
path : {'auto', 'dense', 'targeted'}
    ``dense`` correlates every pair in the window once and adds it to both SNPs.
    ``targeted`` correlates only target SNPs with the SNPs that carry a nonzero
    annotation. ``auto`` takes the one with fewer SNP pairs; both give the same scores.

Returns
-------
numpy.ndarray
    LD scores, one row per SNP and one column per annotation.

Notes
-----
``r2_ij`` is the unbiased estimator of :func:`unbiased_r2` and includes ``i = j``. The
targeted path pays off when LD scores are reported for a subset of the SNPs (for example
HapMap 3 SNPs of a sequenced panel) or when annotations are sparse (gene-set
annotations of LDSC-SEG).

References
----------
Bulik-Sullivan, B. K., et al. (2015). LD Score regression distinguishes confounding from
polygenicity in genome-wide association studies. Nature Genetics, 47(3), 291-295.

Finucane, H. K., et al. (2015). Partitioning heritability by functional annotation using
genome-wide association summary statistics. Nature Genetics, 47(11), 1228-1235.
"""
    lefts = np.asarray(lefts, dtype=np.int64)
    m = len(lefts)
    if chunk_size < 1:
        raise ValueError("chunk_size must be positive")
    if m and (np.any(np.diff(lefts) < 0) or np.any(lefts > np.arange(m)) or lefts[0] < 0):
        raise ValueError("lefts must be non-decreasing with 0 <= lefts[j] <= j")
    annot = np.ones((m, 1)) if annot is None else np.asarray(annot, dtype=float)
    if annot.ndim != 2 or annot.shape[0] != m:
        raise ValueError("annot must have one row per SNP")
    if not np.all(np.isfinite(annot)):
        raise ValueError("annot must be finite")
    targets = np.ones(m, dtype=bool) if targets is None else np.asarray(targets, dtype=bool)
    if targets.shape != (m,):
        raise ValueError("targets must have one entry per SNP")
    if path not in ("auto", "dense", "targeted"):
        raise ValueError("path must be 'auto', 'dense' or 'targeted'")
    sources = np.any(annot != 0, axis=1)
    if path == "auto":
        dense, targeted = pair_counts(lefts, targets, sources)
        path = "targeted" if targeted < dense else "dense"
    annot_d = annot.astype(dtype, copy=False)
    if path == "dense":
        scores = _dense(read_block, lefts, annot_d, sources, n_samples, chunk_size, dtype)
    else:
        scores = _targeted(read_block, lefts, annot_d, targets, sources, n_samples, chunk_size, dtype)
    scores[~targets] = np.nan
    return scores


def window_rights(lefts: ArrayLike) -> NDArray[np.int64]:
    """Return one past the rightmost SNP inside each SNP's window.

Parameters
----------
lefts : array_like
    Non-decreasing window lefts as taken by :func:`ld_scores`.

Returns
-------
numpy.ndarray
    ``rights[j] = #{k : lefts[k] <= j}``: SNPs ``k > j`` are paired with ``j`` when ``k < rights[j]``.
"""
    lefts = np.asarray(lefts, dtype=np.int64)
    return np.searchsorted(lefts, np.arange(len(lefts)), side="right").astype(np.int64)


def pair_counts(lefts: ArrayLike, targets: ArrayLike, sources: ArrayLike) -> tuple[int, int]:
    """Count the SNP pairs that the dense and the targeted paths of :func:`ld_scores` correlate.

Parameters
----------
lefts : array_like
    Non-decreasing window lefts.
targets, sources : array_like of bool
    SNPs whose scores are needed, and SNPs with a nonzero annotation.

Returns
-------
tuple of int
    Pairs of the dense path (each window pair once, ranges without sources skipped) and
    of the targeted path (each target with the sources in its window).
"""
    lefts = np.asarray(lefts, dtype=np.int64)
    m = len(lefts)
    index = np.arange(m)
    with_source = np.concatenate(([0], np.cumsum(np.asarray(sources, dtype=np.int64))))
    # Dense: SNP j pairs with lefts[j]..j, unless no source is in that range.
    dense = int(np.sum((index - lefts + 1)[with_source[index + 1] > with_source[lefts]]))
    rights = window_rights(lefts)
    targets = np.asarray(targets, dtype=bool)
    targeted = int(np.sum((with_source[rights] - with_source[lefts])[targets]))
    return dense, targeted


def _r2(left: NDArray, right: NDArray, n_samples: int) -> NDArray:
    return unbiased_r2(left @ (right.T / n_samples), n_samples)


def _dense(read_block, lefts, annot, sources, n_samples, chunk_size, dtype):
    m = len(lefts)
    # Rows with a nonzero annotation before each index, to skip all-zero ranges.
    nonzero = np.concatenate(([0], np.cumsum(sources)))
    scores = np.zeros((m, annot.shape[1]), dtype=np.float64)
    # Standardized genotypes of SNPs buffer_start..start-1, where buffer_start = lefts[start].
    buffer = np.empty((0, n_samples), dtype=dtype)
    buffer_start = 0
    for start in range(0, m, chunk_size):
        stop = min(start + chunk_size, m)
        block = _read(read_block, start, stop, n_samples, dtype)
        block_lefts = lefts[start:stop]
        left = int(block_lefts[0])
        if nonzero[stop] - nonzero[left] > 0:
            _add_within(scores, annot, block, block_lefts, start, n_samples)
            if left < start:
                _add_across(scores, annot, buffer, block, block_lefts, left, start, n_samples)
        # Keep the SNPs that the next block's windows reach: rows next_left..stop-1.
        next_left = int(lefts[stop]) if stop < m else stop
        buffer = np.concatenate((buffer[next_left - buffer_start:], block[max(next_left - start, 0):]))
        buffer_start = next_left
    return scores


def _targeted(read_block, lefts, annot, targets, sources, n_samples, chunk_size, dtype):
    m = len(lefts)
    rights = window_rights(lefts)
    scores = np.zeros((m, annot.shape[1]), dtype=np.float64)
    target_index = np.flatnonzero(targets)
    # Standardized genotypes of SNPs buffer_start..buffer_stop-1, read forwards as needed.
    buffer = np.empty((0, n_samples), dtype=dtype)
    buffer_start = buffer_stop = 0
    for first in range(0, len(target_index), chunk_size):
        rows = target_index[first:first + chunk_size]
        lo, hi = int(lefts[rows[0]]), int(rights[rows[-1]])
        if hi > buffer_stop:
            fresh = _read(read_block, buffer_stop, hi, n_samples, dtype)
            buffer = np.concatenate((buffer[max(lo - buffer_start, 0):], fresh[max(lo - buffer_stop, 0):]))
            buffer_start, buffer_stop = max(lo, buffer_start), hi
        else:
            buffer = buffer[lo - buffer_start:]
            buffer_start = lo
        cols = lo + np.flatnonzero(sources[lo:hi])
        if len(cols) == 0:
            continue
        r = _r2(buffer[rows - buffer_start], buffer[cols - buffer_start], n_samples)
        r *= (cols[None, :] >= lefts[rows][:, None]) & (cols[None, :] < rights[rows][:, None])
        scores[rows] = r @ annot[cols]
    return scores


def _read(read_block, start, stop, n_samples, dtype):
    block = np.asarray(read_block(start, stop), dtype=dtype)
    if block.shape != (stop - start, n_samples):
        raise ValueError(f"read_block({start}, {stop}) returned shape {block.shape}")
    return block


def _add_within(scores, annot, block, block_lefts, start, n_samples):
    r = _r2(block, block, n_samples)
    if block_lefts[-1] > start:
        index = np.arange(start, start + len(block))
        inside = index[:, None] >= block_lefts[None, :]
        r *= inside & inside.T
    scores[start:start + len(block)] += r @ annot[start:start + len(block)]


def _add_across(scores, annot, left_block, block, block_lefts, left, start, n_samples):
    r = _r2(left_block, block, n_samples)
    edge = int(block_lefts[-1]) - left
    if edge > 0:
        rows = np.arange(left, left + min(edge, len(left_block)))
        r[:len(rows)] *= rows[:, None] >= block_lefts[None, :]
    scores[left:start] += r @ annot[start:start + len(block)]
    scores[start:start + len(block)] += r.T @ annot[left:start]


__all__: list[str] = [
    "LDSC_CHUNK_SIZE",
    "M_5_50_MAF",
    "hardcall_maf",
    "ld_scores",
    "ldsc_window_lefts",
    "ldscore_snp_filter",
    "pair_counts",
    "standardize_hardcalls",
    "unbiased_r2",
    "window_lefts",
    "window_rights",
]
