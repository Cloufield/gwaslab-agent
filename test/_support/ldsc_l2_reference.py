"""Python 3 port of the LDSC 1.0.1 ``--l2`` calculation, used as an independent test oracle.

Ported from bulik/ldsc ``ldscore/ldscore.py`` at commit 2fdeeb3 (GPL-3.0), keeping the
original control flow: ``getBlockLefts``, ``__corSumVarBlocks__`` with the unbiased L2
function, the per-SNP standardization loop of ``PlinkBEDFile.nextSNPs`` and the SNP filter of
``__filter_snps_maf__`` (expressed on genotype calls instead of BED bit counts).
"""

from __future__ import annotations

import numpy as np


def get_block_lefts(coords, max_dist):
    m = len(coords)
    j = 0
    block_left = np.zeros(m)
    for i in range(m):
        while j < m and abs(coords[j] - coords[i]) > max_dist:
            j += 1
        block_left[i] = j
    return block_left


def standardize(calls):
    """``nextSNPs``: calls are samples x SNPs with missing coded 9."""
    x = np.array(calls, dtype="float64")
    y = np.zeros(x.shape)
    for j in range(x.shape[1]):
        newsnp = x[:, j]
        ii = newsnp != 9
        avg = np.mean(newsnp[ii])
        newsnp[np.logical_not(ii)] = avg
        denom = np.std(newsnp)
        if denom == 0:
            denom = 1
        y[:, j] = (newsnp - avg) / denom
    return y


def snp_filter(calls, maf_min=0.0):
    """``__filter_snps_maf__``: calls are samples x SNPs with missing coded 9."""
    n = calls.shape[0]
    keep, freq = [], []
    for j in range(calls.shape[1]):
        col = calls[:, j]
        n_nomiss = np.sum(col != 9)
        hom2, het, miss = np.sum(col == 2), np.sum(col == 1), np.sum(col == 9)
        f = (2 * hom2 + het) / (2 * n_nomiss) if n_nomiss > 0 else 0
        if min(f, 1 - f) > maf_min and het + miss < n:
            keep.append(j)
            freq.append(f)
    return np.array(keep, dtype=int), np.array(freq)


def cor_sum_var_blocks(x, block_left, c, annot=None):
    """``__corSumVarBlocks__`` with ``func = __l2_unbiased__``; ``x`` is standardized samples x SNPs."""
    n, m = x.shape
    position = [0]

    def snp_getter(b):
        start = position[0]
        position[0] += b
        return x[:, start:start + b]

    def func(r):
        denom = n - 2 if n > 2 else n
        sq = np.square(r)
        return sq - (1 - sq) / denom

    block_sizes = np.array(np.arange(m) - block_left)
    block_sizes = np.ceil(block_sizes / c) * c
    annot = np.ones((m, 1)) if annot is None else annot
    cor_sum = np.zeros((m, annot.shape[1]))
    b = np.nonzero(block_left > 0)
    b = b[0][0] if np.any(b) else m
    b = int(np.ceil(b / c) * c)
    if b > m:
        c = 1
        b = m
    l_a = 0
    a = snp_getter(b)
    for l_b in range(0, b, c):
        bb = a[:, l_b:l_b + c]
        r = func(np.dot(a.T, bb / n))
        cor_sum[l_a:l_a + b, :] += np.dot(r, annot[l_b:l_b + c, :])
    b0 = b
    md = int(c * np.floor(m / c))
    end = md + 1 if md != m else md
    for l_b in range(b0, end, c):
        old_b = b
        b = int(block_sizes[l_b])
        if l_b > b0 and b > 0:
            a = np.hstack((a[:, old_b - b + c:old_b], bb))
            l_a += old_b - b + c
        elif l_b == b0 and b > 0:
            a = a[:, b0 - b:b0]
            l_a = b0 - b
        elif b == 0:
            a = np.array(()).reshape((n, 0))
            l_a = l_b
        if l_b == md:
            c = m - md
        bb = snp_getter(c)
        if np.all(annot[l_a:l_a + b, :] == 0) and np.all(annot[l_b:l_b + c, :] == 0):
            continue
        r = func(np.dot(a.T, bb / n))
        cor_sum[l_a:l_a + b, :] += np.dot(r, annot[l_b:l_b + c, :])
        cor_sum[l_b:l_b + c, :] += np.dot(annot[l_a:l_a + b, :].T, r).T
        cor_sum[l_b:l_b + c, :] += np.dot(func(np.dot(bb.T, bb / n)), annot[l_b:l_b + c, :])
    return cor_sum


def brute_force_l2(x, coords, max_dist, annot=None):
    """Exact-window L2 from the full correlation matrix; ``x`` is standardized samples x SNPs."""
    n, m = x.shape
    annot = np.ones((m, 1)) if annot is None else annot
    r = x.T @ x / n
    r2 = np.square(r) - (1 - np.square(r)) / (n - 2)
    coords = np.asarray(coords, dtype=float)
    return (r2 * (np.abs(coords[:, None] - coords[None, :]) <= max_dist)) @ annot


def write_bed(prefix, calls, chrom, ids, pos, cm=None):
    """Write a BED fileset; ``calls`` is SNPs x samples A1 counts with negative = missing."""
    from pathlib import Path

    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    calls = np.asarray(calls)
    n_variants, n_samples = calls.shape
    code = np.array([3, 2, 0], dtype=np.uint8)[np.clip(calls, 0, 2)]
    code[calls < 0] = 1
    code = np.pad(code, ((0, 0), (0, -n_samples % 4)))
    packed = np.bitwise_or.reduce(code.reshape(n_variants, -1, 4) << np.array([0, 2, 4, 6], dtype=np.uint8), axis=2)
    prefix.with_name(prefix.name + ".bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())
    cm = np.zeros(n_variants) if cm is None else cm
    chrom = np.broadcast_to(np.asarray(chrom), (n_variants,))
    prefix.with_name(prefix.name + ".bim").write_text("".join(
        f"{c}\t{i}\t{g}\t{p}\tA\tG\n" for c, i, g, p in zip(chrom, ids, cm, pos)))
    prefix.with_name(prefix.name + ".fam").write_text("".join(f"f{i} s{i} 0 0 0 -9\n" for i in range(n_samples)))


def annot_sort_key(s):
    """``ldsc.py annot_sort_key``: order --cts-bin columns by their lower bin edges."""
    if isinstance(s, tuple):
        return [float(x.split("_")[0]) if x.split("_")[0] != "min" else -float("inf") for x in s]
    s = s.split("_")[0]
    return float("-inf") if s == "min" else float(s)


def cts_bin(vecs, breaks, names):
    """The ``--cts-bin`` block of ``ldsc.py ldscore`` (pd.cut + crosstab); returns (matrix, colnames)."""
    from itertools import product

    import pandas as pd

    cts_levs, full_labs = [], []
    for vec, brk in zip(vecs, breaks):
        max_cts, min_cts = np.max(vec), np.min(vec)
        cut_breaks = list(brk)
        name_breaks = list(cut_breaks)
        if np.all(np.array(cut_breaks) >= max_cts) or np.all(np.array(cut_breaks) <= min_cts):
            raise ValueError("All breaks lie outside the range of the cts variable.")
        if np.all(np.array(cut_breaks) <= max_cts):
            name_breaks.append(max_cts)
            cut_breaks.append(max_cts + 1)
        if np.all(np.array(cut_breaks) >= min_cts):
            name_breaks.append(min_cts)
            cut_breaks.append(min_cts - 1)
        name_breaks.sort()
        cut_breaks.sort()
        name_breaks[0], name_breaks[-1] = "min", "max"
        name_breaks = [str(x) for x in name_breaks]
        labs = [name_breaks[i] + "_" + name_breaks[i + 1] for i in range(len(cut_breaks) - 1)]
        cts_levs.append(pd.Series(pd.cut(vec, bins=cut_breaks, labels=labs)))
        full_labs.append(labs)
    annot = pd.concat(cts_levs, axis=1)
    annot.columns = names
    annot = pd.crosstab(annot.index, [annot[i] for i in annot.columns], dropna=False, colnames=annot.columns)
    keys = list(product(*full_labs)) if len(names) > 1 else full_labs[0]
    for x in keys:
        if x not in annot.columns:
            annot[x] = 0
    annot = annot[sorted(annot.columns, key=annot_sort_key)]
    if len(names) > 1:
        cols = ["_".join(names[i] + "_" + b for i, b in enumerate(c)) for c in annot.columns]
    else:
        cols = [names[0] + "_" + b for b in annot.columns]
    return np.asarray(annot), cols


def make_annot(chrom, bp, intervals, merge=True):
    """``make_annot.py`` intent, SNP by SNP: count BED intervals ``(chrom, start, end)`` with start < bp <= end."""
    counts = np.array([sum(1 for c, s, e in intervals if c == ch and s < p <= e) for ch, p in zip(chrom, bp)])
    return (counts > 0).astype(int) if merge else counts


def gene_set_intervals(genes, coords, windowsize):
    """``make_annot.py gene_set_to_bed`` before merging: ``coords`` maps GENE to (CHR, START, END)."""
    out = []
    for g in genes:
        if g in coords:
            c, s, e = coords[g]
            out.append((str(c).replace("chr", ""), max(1, s - windowsize) - 1, e + windowsize))
    return out
