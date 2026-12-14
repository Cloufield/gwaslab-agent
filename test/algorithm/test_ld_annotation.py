"""Interval overlap and cts binning of LDSC annotations against ports of the upstream code."""

from __future__ import annotations

import numpy as np
import pytest
from _support.ldsc_l2_reference import cts_bin, make_annot

from gwaslab_agent.algorithm.ld.annotation import (
    cts_annotation,
    cts_bin_edges,
    cts_bin_index,
    interval_overlap_counts,
    widen_intervals,
)


def test_overlap_counts_match_snp_by_snp_intersection():
    rng = np.random.default_rng(11)
    starts = rng.integers(0, 5000, 300)
    ends = starts + rng.integers(0, 200, 300)  # includes empty intervals
    pos = np.concatenate([rng.integers(1, 5300, 500), starts, starts + 1, ends, ends + 1])
    expected = make_annot(["1"] * len(pos), pos, [("1", s, e) for s, e in zip(starts, ends)], merge=False)
    assert np.array_equal(interval_overlap_counts(pos, starts, ends), expected)


def test_bed_boundaries_are_half_open():
    # [10, 20) holds 1-based positions 11..20.
    got = interval_overlap_counts([10, 11, 20, 21], [10], [20])
    assert got.tolist() == [0, 1, 1, 0]
    assert interval_overlap_counts([5], [], []).tolist() == [0]
    with pytest.raises(ValueError, match="start <= end"):
        interval_overlap_counts([5], [10], [9])


def test_widen_intervals_clips_at_one():
    starts, ends = widen_intervals([50, 1_000_000], [100, 1_000_500], 100_000)
    assert starts.tolist() == [0, 899_999]
    assert ends.tolist() == [100_100, 1_100_500]


@pytest.mark.parametrize("breaks", [[0.1, 0.25], [-1.0, 0.0, 0.5], [0.3]])
def test_cts_bins_match_ldsc_for_one_variable(breaks):
    values = np.random.default_rng(3).normal(0.2, 0.3, 400)
    expected, names = cts_bin([values], [breaks], ["MAF"])
    edges, labels = cts_bin_edges(values, breaks)
    got = cts_annotation([cts_bin_index(values, edges)], [len(labels)])
    assert ["MAF_" + b for b in labels] == names
    assert np.array_equal(got, expected)


def test_cts_bins_match_ldsc_for_two_variables():
    rng = np.random.default_rng(5)
    a, b = rng.uniform(0, 0.5, 600), rng.normal(0, 1, 600)
    a[:5] = 0.1  # values on a break fall in the lower bin
    breaks = [[0.1, 0.2, 0.3], [-0.5, 0.5]]
    expected, names = cts_bin([a, b], breaks, ["MAF", "BSTAT"])
    edges = [cts_bin_edges(v, br) for v, br in zip((a, b), breaks)]
    got = cts_annotation([cts_bin_index(v, e) for v, (e, _) in zip((a, b), edges)], [len(lab) for _, lab in edges])
    ours = ["_".join(c) for c in ([f"MAF_{x}", f"BSTAT_{y}"] for x in edges[0][1] for y in edges[1][1])]
    assert ours == names
    assert np.array_equal(got, expected)
    assert np.all(got.sum(axis=1) == 1)


def test_cts_edge_cases():
    values = np.array([0.0, 0.5, 1.0])
    with pytest.raises(ValueError, match="outside the range"):
        cts_bin_edges(values, [2.0, 3.0])
    # A break above the maximum becomes the top edge, named max.
    edges, labels = cts_bin_edges(values, [0.5, 2.0])
    assert labels == ["min_0.5", "0.5_max"]
    assert cts_bin_index(values, edges).tolist() == [0, 0, 1]
    with pytest.raises(ValueError, match="outside the bin edges"):
        cts_bin_index([5.0], edges)
