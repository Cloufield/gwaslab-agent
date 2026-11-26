"""Deterministic window ownership and phased LD in the compiled kernel."""

import numpy as np

from gwaslab_agent.algorithm.population.clumping import (
    assign_clumps,
    hardcall_stride,
    pack_clump_calls,
)


def test_greedy_clumps_keep_reference_ties_and_chromosome_boundaries():
    calls = np.tile(np.array([0, 1, 2, -9], dtype=np.int8), (7, 17))
    packed = np.empty((len(calls), hardcall_stride(calls.shape[1])), dtype=np.uint64)
    pack_clump_calls(calls, None, packed)
    chromosomes = np.array([1, 1, 1, 1, 1, 2, 2], dtype=np.int64)
    positions = np.array([10, 14, 17, 23, 25, 1, 4], dtype=np.int64)
    scores = np.array([3, 4, 0, 3, 3, 4, 0])
    for threads in (1, 4):
        owners = assign_clumps(packed, None, None, chromosomes, positions, scores,
                              sample_count=calls.shape[1], p1=3, radius=6, r2=0.5, threads=threads)
        np.testing.assert_array_equal(owners, [1, 1, 1, 3, 3, 5, 5])


def test_phase_resolves_ld_between_double_heterozygotes():
    samples = 65
    counts = np.ones((2, samples), dtype=np.int8)
    counts[:, -1] = -9
    packed = np.empty((2, hardcall_stride(samples)), dtype=np.uint64)
    coordinates = np.array([10, 11], dtype=np.int64)
    chromosomes = np.array([1, 1], dtype=np.int64)
    scores = np.array([3, 2])
    phase = np.ones_like(counts)
    phase[1, :32] = -1
    for orientation, expected in ((phase, [0, 1]), (None, [0, 0])):
        pack_clump_calls(counts, orientation, packed)
        owners = assign_clumps(packed, None, None, chromosomes, coordinates, scores,
                              sample_count=samples, p1=2, radius=1, r2=0.5, threads=1)
        np.testing.assert_array_equal(owners, expected)
