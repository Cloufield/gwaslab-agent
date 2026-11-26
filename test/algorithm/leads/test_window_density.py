"""Correctness of ``algorithm/leads/window`` and ``algorithm/density/signal`` (ARCHITECTURE.md §5.7, L0).

Oracles are naive loops over every pair, compared on random sorted inputs.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support.hypothesis_budget import examples

from gwaslab_agent.algorithm.density.signal import density_all_variants, density_from_signals, density_summary
from gwaslab_agent.algorithm.leads.window import cluster_ids_from_positions

PROPS = settings(max_examples=examples(200), deadline=None)
positions = st.lists(st.integers(min_value=1, max_value=2_000), min_size=0, max_size=60).map(sorted)
windows = st.integers(min_value=0, max_value=500)


@st.composite
def chrom_pos(draw):
    rows = draw(st.lists(st.tuples(st.integers(1, 3), st.integers(1, 2_000)), max_size=60))
    rows.sort()
    return np.array([r[0] for r in rows], dtype=np.int64), np.array([r[1] for r in rows], dtype=np.int64)


def clusters_oracle(chrom, pos, window):
    out, cid = [], -1
    for i in range(len(pos)):
        if i == 0 or chrom[i] != chrom[i - 1] or pos[i] - pos[i - 1] > window:
            cid += 1
        out.append(cid)
    return out


@PROPS
@given(chrom_pos(), windows)
def test_clusters_match_naive_walk(cp, window):
    chrom, pos = cp
    assert cluster_ids_from_positions(chrom, pos, window).tolist() == clusters_oracle(chrom, pos, window)


@PROPS
@given(chrom_pos(), windows)
def test_clusters_never_span_chromosomes(cp, window):
    chrom, pos = cp
    ids = cluster_ids_from_positions(chrom, pos, window)
    for cid in set(ids.tolist()):
        assert len(set(chrom[ids == cid].tolist())) == 1


def test_window_edge_is_inclusive():
    """A gap equal to the window joins; one more base pair splits."""
    chrom = np.array([1, 1, 1])
    assert cluster_ids_from_positions(chrom, np.array([0, 500, 1001]), 500).tolist() == [0, 0, 1]


def test_cluster_inputs():
    assert cluster_ids_from_positions(np.array([]), np.array([]), 10).tolist() == []
    with pytest.raises(ValueError, match="NaN"):
        cluster_ids_from_positions(np.array([1, 1]), np.array([1.0, np.nan]), 10)


@PROPS
@given(positions, windows)
def test_density_counts_neighbours_within_window(pos, window):
    pos = np.array(pos, dtype=np.int64)
    want = [sum(1 for j in range(len(pos)) if j != i and abs(pos[j] - pos[i]) <= window) for i in range(len(pos))]
    assert density_all_variants(pos, window).tolist() == want


@PROPS
@given(positions, positions, windows)
def test_density_from_signals_counts_signals_within_window(all_pos, sig_pos, window):
    all_pos = np.array(all_pos, dtype=np.int64)
    want = [sum(1 for s in sig_pos if abs(s - p) <= window) for p in all_pos]
    assert density_from_signals(all_pos, np.array(sig_pos, dtype=np.int64), window).tolist() == want


def test_density_summary():
    s = density_summary(np.array([1, 5, 3, np.nan, 5]))
    assert s == {"mean": pytest.approx(3.5), "median": pytest.approx(4.0), "std": pytest.approx(np.std([1, 5, 3, 5])),
                 "max": 5.0, "max_index": 1}
    assert density_summary(np.array([2]))["std"] == 0.0
    # max_index refers to the input array, including positions of NaN values.
    assert density_summary(np.array([np.nan, 1, 5]))["max_index"] == 2
    assert density_summary(np.array([np.nan, np.inf, 0, 3, np.nan, 7, 2]))["max_index"] == 5
    assert density_summary(np.array([np.nan, 4, np.nan, 4]))["max_index"] == 1
    empty = density_summary(np.array([]))
    assert empty["max_index"] == -1 and math.isnan(empty["mean"])
