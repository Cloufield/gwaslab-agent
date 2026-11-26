"""Greedy LD clumping over packed variant-by-founder arrays."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from gwaslab_agent.algorithm.population import _clump_kernel


def hardcall_stride(sample_count, *, phased=True):
    """Return the number of packed 64-bit words per variant.

    Parameters
    ----------
    sample_count : int
        Number of founders in each variant row.
    phased : bool
        Reserve two additional bit planes for phase information.
    """
    return ((sample_count + 63) // 64) * (5 if phased else 3)


def pack_clump_calls(counts, phase, output):
    """Pack genotype counts and phase into the supplied output array.

    Parameters
    ----------
    counts : numpy.ndarray
        Variant-by-founder hard calls with negative entries for missing calls.
    phase : numpy.ndarray or None
        Phase codes aligned to the hard calls, when available.
    output : numpy.ndarray
        Preallocated uint64 variant rows with the matching stride.
    """
    _clump_kernel.pack(counts, phase, output)


def assign_clumps(packed, haplotypes, dosage_rows, chromosomes, positions, scores, *,
                  sample_count, p1, radius, r2, threads):
    r"""Return the lead row for each member and -1 for unassigned rows.

    Parameters
    ----------
    packed : numpy.ndarray
        Packed founder hard calls in reference variant order.
    haplotypes, dosage_rows : numpy.ndarray or None
        Optional haplotype dosages and lookup of their rows in the reference.
    chromosomes, positions, scores : numpy.ndarray
        Chromosome codes, base-pair positions and minus-log10 P in reference order.
    sample_count : int
        Number of reference founders.
    p1 : float
        Inclusive index threshold on the minus-log10 P scale.
    radius : int
        Maximum distance to the index variant in base pairs, inclusive.
        The clumping ops pass ``ceil(kb * 1000) - 1``.
    r2 : float
        Exclusive lower bound on squared LD.
    threads : int
        Number of workers available for independent groups.

    Notes
    -----
    Visit eligible leads in descending significance, keeping reference
    order for ties. An unassigned variant $j$ joins index variant $i$
    when the pair satisfies all three conditions below.

    $$
    c_j=c_i,\qquad |x_j-x_i|\le d,\qquad r_{ij}^2>t.
    $$

    Distances $x_j$ and $d$ are in base pairs. The clumping ops set
    $d=\lceil 1000\,k\rceil-1$ for a window of $k$ kb, so for integer
    positions the window is $|x_j-x_i|<1000\,k$, as in PLINK 2: with
    $k=1$, a variant 999 bp away is inside and one 1000 bp away is
    outside. The first qualifying
    index variant owns the member. Use phased haplotype information
    when available and estimate unknown phase from the founder calls.

    References
    ----------
    [PLINK 2 clumping](https://www.cog-genomics.org/plink/2.0/postproc#clump).
    """
    owners = np.full(len(positions), -1, dtype=np.int64)
    breaks = np.flatnonzero((chromosomes[1:] != chromosomes[:-1]) | (np.diff(positions) > radius)) + 1
    bounds = np.concatenate(([0], breaks, [len(positions)]))

    def assign_groups(worker):
        """Assign the groups scheduled for one worker.

        Parameters
        ----------
        worker : int
            Zero-based worker index.
        """
        for group in range(worker, len(bounds) - 1, workers):
            start, end = bounds[group:group + 2]
            candidates = np.flatnonzero(scores[start:end] >= p1) + start
            if not len(candidates):
                continue
            if end - start == 1:
                owners[start] = start
                continue
            # Equal scores keep the input reference order.
            rank = candidates[np.argsort(-scores[candidates], kind="stable")].astype(np.int64, copy=False)
            _clump_kernel.assign(packed, haplotypes, dosage_rows, positions, rank, owners,
                                 sample_count, int(start), int(end), radius, r2)

    workers = min(threads, len(bounds) - 1)
    if workers == 1:
        assign_groups(0)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(assign_groups, range(workers)))
    return owners
