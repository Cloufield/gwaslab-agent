"""prepare.variants (one input clean-up) and coords (one x axis per figure); quick tier."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords import Coordinate, GenomeCoord, RegionCoord
from gwaslab_agent.viz.prepare.region import region_panel
from gwaslab_agent.viz.prepare.variants import chrom_numbers, chromosome_names, plottable, region_rows


def _df(**cols):
    base = {"CHR": [1, 1, 2, 2], "POS": [100, 200, 50, 80], "EA": ["A", "A", "C", "C"],
            "NEA": ["G", "G", "T", "T"], "P": [0.5, 1e-9, 0.2, 0.3], "SNPID": ["a", "b", "c", "d"]}
    base.update(cols)
    return pd.DataFrame(base)


# --------------------------------------------------------------------------- plottable

def test_p_zero_kept_at_top_and_noted():
    res = plottable(_df(P=[0.0, 1e-9, 0.2, 0.0]))
    assert len(res.frame) == 4
    assert res.frame["y"].tolist()[0] == pytest.approx(9.0) and res.frame["y"].tolist()[3] == pytest.approx(9.0)
    assert any("P = 0" in n and "qc.fill_data" in n and ": 2" in n for n in res.notes)


def test_mlog10p_inf_and_all_p_zero():
    res = plottable(_df().assign(MLOG10P=[np.inf, 3.0, 1.0, 2.0]))
    assert res.frame["y"].max() == 3.0 and any("MLOG10P = inf" in n for n in res.notes)
    assert plottable(_df(P=[0.0] * 4)).frame["y"].eq(324.0).all()


def test_invalid_rows_dropped_and_noted():
    res = plottable(_df(P=[np.nan, 1.5, 0.2, 0.3], CHR=[1, 1, None, 2]))
    assert res.frame["SNPID"].tolist() == ["d"]
    assert any("CHR/POS" in n for n in res.notes) and any("P/MLOG10P" in n and ": 2" in n for n in res.notes)


def test_duplicates_drawn_once_most_significant_kept():
    df = pd.concat([_df(), _df().iloc[[1]].assign(P=1e-3, SNPID="b2")], ignore_index=True)
    res = plottable(df)
    assert res.frame["SNPID"].tolist() == ["a", "b", "c", "d"]
    assert any("Duplicated" in n and ": 1 " in n for n in res.notes)
    # multi-allelic: same position, other alleles -> kept
    multi = pd.concat([_df(), _df().iloc[[1]].assign(EA="T", SNPID="b3")], ignore_index=True)
    assert len(plottable(multi).frame) == 5


def test_text_chromosomes_and_species():
    s = pd.Series(["chr1", "X", "chrX", "mt", "Z", None])
    assert chrom_numbers(s).tolist()[:4] == [1, 23, 23, 25] and pd.isna(chrom_numbers(s)[4])
    assert chrom_numbers(pd.Series(["Z", "W"]), "chicken").tolist() == [29, 30]
    assert chrom_numbers(pd.Series(["1", "2"], dtype="category")).tolist() == [1, 2]
    assert chromosome_names([1, 23, 25]) == {1: "1", 23: "X", 25: "MT"}
    assert chromosome_names([29], "chicken") == {29: "Z"}


def test_qq_without_positions_and_input_unchanged():
    df = pd.DataFrame({"P": [0.1, 0.0, np.nan]})
    res = plottable(df, positions=False)
    assert res.frame["y"].tolist() == pytest.approx([1.0, 1.0])
    assert df["P"].isna().sum() == 1 and "y" not in df


def test_needs_p_or_mlog10p():
    with pytest.raises(InputError):
        plottable(pd.DataFrame({"CHR": [1], "POS": [1]}))


# --------------------------------------------------------------------------- regional

def test_region_rows_text_chr_and_p_only():
    df = _df(CHR=["chr7", "chr7", "chr7", "chr8"], POS=[100, 300, 200, 150])
    res = region_rows(df, (7, 100, 250))
    assert res.frame["POS"].tolist() == [100, 200] and res.frame["CHR"].tolist() == [7, 7]
    log = Log()
    w = region_panel(df, (7, 1, 1000), log=log)
    assert w["MLOG10P"].max() == pytest.approx(9.0) and w.loc[w["LEAD"], "SNPID"].tolist() == ["b"]


def test_region_duplicate_of_lead_not_under_it():
    df = pd.concat([_df(), _df().iloc[[1]]], ignore_index=True)
    w = region_panel(df, (1, 1, 1000))
    assert (w["POS"] == 200).sum() == 1


def test_region_empty_message():
    with pytest.raises(InputError, match="valid P/MLOG10P"):
        region_panel(_df(), (5, 1, 10))


# --------------------------------------------------------------------------- coords

def test_genome_coord_covers_every_study():
    a = plottable(_df()).frame
    b = plottable(_df(CHR=[2, 2, 3, 3], POS=[10, 500, 7, 900])).frame
    coord = GenomeCoord.from_frames(a, b)
    assert coord.spans["CHR"].tolist() == [1, 2, 3] and coord.spans["tone"].tolist() == [0, 1, 0]
    xb = coord.x(b)
    lo, hi = coord.xlim()
    assert lo < coord.x(a).min() and xb.max() < hi
    # same x for the same variant whatever study it comes from
    assert coord.x(pd.DataFrame({"CHR": [2], "POS": [50]})).iloc[0] == coord.x(a).iloc[2]
    assert isinstance(coord, Coordinate) and isinstance(RegionCoord(1, 0, 10), Coordinate)


def test_genome_coord_single_chromosome_keeps_bp():
    rows = plottable(_df(CHR=[7] * 4)).frame
    assert GenomeCoord.from_frames(rows).x(rows).tolist() == [100.0, 200.0, 50.0, 80.0]
    assert len(GenomeCoord.from_frames().spans) == 0


def test_coords_decorate():
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib.figure import Figure

    ax = Figure().add_subplot()
    coord = GenomeCoord.from_frames(plottable(_df(CHR=[1, 1, 23, 23])).frame)
    coord.decorate(ax, fontsize=7)
    assert [t.get_text() for t in ax.get_xticklabels()] == ["1", "X"] and ax.get_xlabel() == "Chromosome"
    ax2 = Figure().add_subplot()
    RegionCoord(23, 1_000_000, 2_000_000).decorate(ax2)
    assert ax2.get_xlabel() == "Chromosome X (Mb)" and ax2.get_xlim() == (1e6, 2e6)
    assert RegionCoord(0, 0, 1).label() == "Position (Mb)"
    assert RegionCoord(29, 0, 1, species="chicken").label() == "Chromosome Z (Mb)"


def test_chr_zero_negative_and_unknown_dropped():
    # CHR 0 / negative / beyond the species map are not chromosomes: dropped with the CHR/POS note
    res = plottable(_df(CHR=[0, -3, 1, 999]))
    assert res.frame["SNPID"].tolist() == ["c"]
    assert any("CHR/POS" in n and ": 3" in n for n in res.notes)


def test_chr1_offset_zero_with_chr_zero_rows():
    from gwaslab_agent.viz.prepare.genome import chromosome_offsets

    df = pd.DataFrame({"CHR": [0, 1, 1, 2], "POS": [5000, 100, 200, 80]})
    # rows with CHR >= 1 only: max POS 200, pad 0.02 * 200 = 4 -> chr2 at 200 + 4
    assert chromosome_offsets(df) == {1: 0, 2: 204.0}
