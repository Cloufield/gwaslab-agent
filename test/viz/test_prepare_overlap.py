"""Lead-locus overlap (``viz.prepare.overlap``): merging leads into loci and counting intersections."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.prepare.overlap import lead_overlap, merge_lead_loci


def _leads(*rows):
    return pd.DataFrame(rows, columns=["CHR", "POS"])


LEADS = {
    "A": _leads((1, 1_000_000), (2, 3_000_000), (3, 9_000_000)),
    "B": _leads((1, 1_400_000), (2, 3_000_000), (3, 20_000_000)),
    "C": _leads((1, 1_800_000), (3, 30_000_000)),
}


def test_merge_by_window_and_chromosome():
    loci = merge_lead_loci(LEADS, window_kb=500)
    # chromosome 1: 1.0, 1.4, 1.8 Mb chain into one locus (gaps of 400 kb)
    assert loci.loc[loci["CHR"] == 1, "LOCUS"].nunique() == 1
    assert loci.groupby("LOCUS")["STUDY"].apply(lambda s: "".join(sorted(s))).tolist() == ["ABC", "AB", "A", "B", "C"]
    # the same positions on another chromosome never merge
    other = merge_lead_loci({"A": _leads((1, 100)), "B": _leads((2, 100))}, window_kb=500)
    assert other["LOCUS"].tolist() == [0, 1]


def test_window_boundary_is_inclusive():
    leads = {"A": _leads((1, 0)), "B": _leads((1, 500_000)), "C": _leads((1, 1_000_001))}
    assert merge_lead_loci(leads, window_kb=500)["LOCUS"].tolist() == [0, 0, 1]
    assert merge_lead_loci(leads, window_kb=100)["LOCUS"].tolist() == [0, 1, 2]


def test_intersections_counted_once_and_sorted():
    ov = lead_overlap(LEADS, window_kb=500)
    assert ov.studies == ["A", "B", "C"]
    # loci: {A,B,C} chr1, {A,B} chr2, {A}, {B}, {C} chr3; ties: fewer studies first, then study order
    assert ov.matrix.astype(int).tolist() == [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 1, 1]]
    assert ov.size.tolist() == [1, 1, 1, 1, 1]
    assert ov.set_size.tolist() == [3, 3, 2]
    assert ov.size.sum() == ov.loci["LOCUS"].nunique()
    # with a smaller window chromosome 1 splits into three single-study loci
    small = lead_overlap(LEADS, window_kb=100)
    assert small.size.tolist() == [2, 2, 2, 1]
    assert small.matrix.astype(int).tolist()[-1] == [1, 1, 0]


def test_larger_intersection_first_and_empty_study_kept():
    leads = {"A": _leads((1, 10), (2, 10), (3, 10)), "B": _leads((1, 20), (2, 20)), "C": _leads()}
    ov = lead_overlap(leads, window_kb=1, studies=["A", "B", "C"])
    assert ov.size.tolist() == [2, 1]
    assert ov.matrix.astype(int).tolist() == [[1, 1, 0], [1, 0, 0]]
    assert ov.set_size.tolist() == [3, 2, 0]


def test_no_leads():
    ov = lead_overlap({"A": _leads(), "B": _leads()})
    assert ov.matrix.shape == (0, 2) and ov.size.size == 0 and ov.set_size.tolist() == [0, 0]


def test_missing_position_column():
    with pytest.raises(InputError, match="leads of A"):
        merge_lead_loci({"A": pd.DataFrame({"CHR": [1]})})
