"""gwaslab_agent.viz.prepare.tracks / ld_block / phenogram: plot-ready tables on values (§8 step 8b.2)."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.io.formats.tracks import TrackData
from gwaslab_agent.viz.prepare.bundles import JunctionBundle, OverlayBundle, TrackBundle
from gwaslab_agent.viz.prepare.ld_block import (
    LDBlock,
    ld_block_data,
    ld_block_frame,
    rank_edges,
    triangle_mesh,
    upper_triangle,
)
from gwaslab_agent.viz.prepare.phenogram import (
    block_table,
    choose_ncols,
    chrom_name,
    chromosome_table,
    column_x,
    grid_positions,
    phenogram_blocks,
    phenogram_hits,
    stack_blocks,
    stack_overflow,
    wrap_label,
)
from gwaslab_agent.viz.prepare.label_positions import spread_intervals, spread_positions
from gwaslab_agent.viz.prepare.tracks import (
    arcs_table,
    bundle_signal,
    chromatin_rows,
    chromosome_label,
    features_table,
    junction_arcs,
    overlay_signal,
    region_ticks,
    stack_rows,
    track_features,
    track_signal,
)

REGION = (7, 1000, 2000)


def test_stack_rows_no_overlap_on_a_row():
    rows = stack_rows([0, 50, 120, 10], [100, 110, 200, 20], pad=5)
    assert list(rows) == [0, 1, 0, 1]  # (10, 20) opens row 1, (50, 110) fits after it
    rows = stack_rows([0, 50], [10, 60], pad=50)  # pad keeps room for names
    assert list(rows) == [0, 1]


def test_gtf_features_with_exons_and_highlight():
    gtf = pd.DataFrame({
        "seqname": ["7", "7", "7", "7", "8"],
        "feature": ["gene", "exon", "gene", "exon", "gene"],
        "start": [1100, 1100, 1150, 1700, 1100],
        "end": [1300, 1150, 1800, 1750, 1300],
        "strand": ["+", "+", "-", "-", "+"],
        "gene_name": ["A", "A", "B", "B", "C"],
    })
    t = track_features(TrackData("gtf", "x.gtf", table=gtf), REGION, highlight_positions=[1200])
    feats = t[t.kind == "feature"].set_index("name")
    assert set(feats.index) == {"A", "B"}  # C is on chromosome 8
    assert feats.loc["A", "row"] != feats.loc["B", "row"]  # overlapping genes stacked
    assert feats.loc["A", "highlight"] and feats.loc["B", "highlight"]
    parts = t[t.kind == "part"]
    assert len(parts) == 2 and set(parts.name) == {"A", "B"}
    assert (parts.set_index("name")["row"] == feats["row"]).all()


def test_bed_features_converted_to_one_based():
    bed = pd.DataFrame({"chrom": ["chr7", "chr7", "chr1"], "chromStart": [999, 1500, 1000],
                        "chromEnd": [1100, 1600, 1100], "name": ["a", "", "c"]})
    t = track_features(TrackData("bed", "x.bed", table=bed), REGION)
    assert list(t["start"]) == [1000.0, 1501.0] and list(t["end"]) == [1100.0, 1600.0]
    assert t["name"].iloc[0] == "a" and t["name"].iloc[1].startswith("feature_")


def test_features_table_empty():
    t = features_table(pd.DataFrame(columns=["name", "start", "end"]))
    assert len(t) == 0 and "row" in t.columns


def test_signal_from_bigwig_and_bundles():
    track = TrackData("bigwig", "x.bw", values=np.array([1.0, np.nan, 3.0, 4.0]), start_0based=998)
    sig = track_signal(track, (7, 1000, 1002))
    assert list(sig["x"]) == [1001.0, 1002.0] and list(sig["value"]) == [3.0, 4.0]  # 999 outside, NaN dropped
    meta = pd.DataFrame({"name": ["rna"], "strand": ["+"]})
    tb = TrackBundle(values=np.arange(10, dtype=float), metadata=meta, resolution=100, region=(7, 1000, 2000))
    b = bundle_signal(tb, 0, (7, 1000, 1500))
    assert b["x"].iloc[0] == 1050.0 and b["x"].max() <= 1500
    ov = overlay_signal(OverlayBundle(tracks={"REF": tb, "ALT": tb}, region=(7, 1000, 2000)), 0)
    assert list(dict.fromkeys(ov["series"])) == ["REF", "ALT"]


def test_arcs_table_cis_region_heights_scores():
    bedpe = pd.DataFrame({
        "chrom1": ["chr7", "7", "7", "7"], "chromStart1": [999, 1099, 1099, 5000],
        "chromEnd1": [1009, 1109, 1109, 5010],
        "chrom2": ["chr7", "7", "8", "7"], "chromStart2": [1499, 1299, 1299, 6000],
        "chromEnd2": [1509, 1309, 1309, 6010], "score": [10.0, 30.0, 50.0, 1.0],
    })
    t = arcs_table(bedpe, REGION, score_col="score")
    assert len(t) == 2  # trans and out-of-region dropped
    assert t["height"].max() == 1.0 and 0 < t["height"].min() < 1
    assert list(t["score"]) == [0.0, 1.0] and list(t["raw_score"]) == [10.0, 30.0]
    assert t["start1"].iloc[0] == 1000.0
    assert arcs_table(bedpe, REGION, score_col="score", min_score=20)["raw_score"].tolist() == [30.0]
    auto = arcs_table(bedpe, REGION)  # numeric score column: used by default
    assert list(auto["raw_score"]) == [10.0, 30.0] and auto.attrs["score_col"] == "score"
    for off in (None, "none"):
        assert arcs_table(bedpe, REGION, score_col=off)["score"].isna().all()
    text = arcs_table(bedpe.assign(score="."), REGION)  # "." scores: uniform colour
    assert text["score"].isna().all() and text.attrs["score_col"] is None
    with pytest.raises(ValueError, match="nope"):
        arcs_table(bedpe, REGION, score_col="nope")


def test_junction_arcs_filter_and_height():
    jb = JunctionBundle(junctions=pd.DataFrame({"donor": [1100, 1200, 1300], "acceptor": [1400, 1500, 1600],
                                                "strand": ["+", "+", "-"], "value": [10.0, 0.1, 5.0]}),
                        values=np.array([1.0]), metadata=pd.DataFrame({"name": ["j"]}), region=REGION)
    t = junction_arcs(jb, strand="+", region=REGION)
    assert len(t) == 1 and t["height"].iloc[0] == 1.0  # 0.1 < 5% of max dropped


def test_chromatin_rows_clipped():
    a = pd.DataFrame({"START": [900, 1500], "END": [1100, 2500], "STATE_i": [1, 7]})
    b = pd.DataFrame({"START": [1200], "END": [1300], "STATE_i": [15]})
    t = chromatin_rows([a, b], REGION)
    assert list(t["row"]) == [0, 0, 1]
    assert t["start"].min() == 1000 and t["end"].max() == 2000


def test_region_axis_labels():
    ticks, labels = region_ticks((7, 1_000_000, 3_000_000))
    assert ticks[0] == 1_000_000 and labels[0] == "1.00" and len(ticks) == 5
    assert chromosome_label((7, 1, 2)) == "Chromosome 7 (Mb)"
    assert chromosome_label((23, 1, 2)) == "Chromosome X (Mb)"
    assert chromosome_label((0, 1, 2)) == "Position (Mb)"


# --------------------------------------------------------------------------- LD block

def test_ld_block_data_places_matched_variants():
    region = pd.DataFrame({"POS": [300, 100, 200, 400], "SNPID": ["c", "a", "b", "d"]})
    matched = pd.DataFrame({"POS": [100, 300]})
    ld = np.array([[1.0, 0.5], [0.5, 1.0]])
    blk = ld_block_data(region, matched, ld, xspan=(0, 500), highlight=["c"])
    assert list(blk.pos) == [100, 200, 300, 400] and blk.ids == ["a", "b", "c", "d"]
    assert blk.r2[0, 2] == 0.5 and blk.r2[2, 0] == 0.5 and np.isnan(blk.r2[1, 1])
    assert list(blk.highlight) == [False, False, True, False]
    with pytest.raises(ValueError):
        LDBlock(r2=np.zeros((2, 3)), pos=[1, 2], xspan=(0, 1))


def test_triangle_geometry():
    edges = rank_edges(4, (0, 400))
    assert list(edges) == [0, 100, 200, 300, 400]
    U, V = triangle_mesh(edges)
    assert U.shape == (5, 5) and V[0, 0] == 0 and V[0, 4] == -200  # far pair hangs half the span below
    assert U[0, 4] == 200
    m = upper_triangle(np.ones((3, 3)))
    assert m.mask[1, 0] and not m.mask[0, 1] and not m.mask[1, 1]
    bottom, bar, top = ld_block_frame((0, 400))
    assert bottom == -200 and 0 < bar < top


# --------------------------------------------------------------------------- phenogram

CYTO = pd.DataFrame({
    "CHR": ["chr1", "chr1", "chr1", "chr2", "chr2", "chrX", "chr6_alt"],
    "START": [0, 100, 150, 0, 100, 0, 0], "END": [100, 150, 300, 100, 200, 150, 10],
    "ARM": ["p1", "p11", "q1", "p1", "q1", "p1", "p1"],
    "STAIN": ["gneg", "acen", "gpos50", "gneg", "gpos25", "gneg", "gneg"],
})


def test_chromosome_table_and_names():
    t = chromosome_table(CYTO)
    assert list(t["chrom"]) == ["1", "2"]
    assert t.set_index("chrom").loc["1", "size"] == 300
    assert tuple(t.set_index("chrom").loc["1", ["cen_start", "cen_end"]]) == (100, 150)
    assert t.set_index("chrom").loc["2", "cen_start"] == pytest.approx(0.44 * 200)  # no acen band
    assert list(chromosome_table(CYTO, include_sex_chr=True)["chrom"]) == ["1", "2", "X"]
    assert [chrom_name(v) for v in (1, 23, "chrX", "chr7", "x", 7.0)] == ["1", "X", "X", "7", "X", "7"]


def test_spread_positions_min_gap_order_and_bounds():
    y = np.array([0.0, 0.1, 0.15, 5.0])
    out = spread_positions(y, 1.0, lo=-10, hi=10)
    assert np.all(np.diff(out) >= 1.0 - 1e-12) and out[3] == 5.0
    assert out[1] == pytest.approx(np.mean(y[:3]))  # an overlapping cluster centres on its wanted mean
    out = spread_positions([5.0, 0.0, 0.1], 1.0)  # any order in, input order out
    assert out[0] == 5.0 and out[2] - out[1] == pytest.approx(1.0)
    out = spread_positions([9.5, 9.6], 1.0, lo=0, hi=10)  # pushed back below hi
    assert out[1] == 10 and out[0] == 9.0
    out = spread_positions([1, 1, 1, 1], 1.0, lo=0, hi=2)  # does not fit: spaced evenly
    assert list(out) == [0, 2 / 3, 4 / 3, 2]


def test_spread_intervals_sizes_order_bounds():
    out = spread_intervals([0.0, 0.1, 5.0], [1.0, 2.0, 1.0], gap=0.5, lo=-10, hi=10)
    assert out[1] - out[0] >= 1.5 + 0.5 - 1e-12 and out[2] == 5.0  # half sizes + gap apart
    assert np.mean(out[:2]) == pytest.approx(0.05)  # pushed apart around their mean
    out = spread_intervals([9.9, 9.95], 1.0, lo=0, hi=10)  # edges stay below hi
    assert out[1] == pytest.approx(9.5) and out[0] == pytest.approx(8.5)
    out = spread_intervals([1, 1, 1], 2.0, lo=0, hi=3)  # does not fit: spacing shrinks evenly
    assert list(out) == pytest.approx([1.0, 1.5, 2.0])
    assert list(spread_intervals([3.0, 1.0], 0.1)) == [3.0, 1.0]  # far apart: unchanged


def test_phenogram_hits_blocks_and_stacking():
    grid = grid_positions(chromosome_table(CYTO, include_sex_chr=True), ncols=2)
    assert list(grid["row"]) == [0, 0, 1] and list(grid["col"]) == [0, 1, 0]
    v = pd.DataFrame({"CHR": [1, 1, 1, 1, 23, 5], "POS": [1e6, 1.1e6, 1.2e6, 9e6, 2e6, 1e6],
                      "GENE": ["A", "A", None, "B", "C", "D"], "TRAIT": ["t1", "t2", "t2", "t1", "t1", "t1"]})
    hits = phenogram_hits(v, grid, label_col="GENE", shape_col="TRAIT", color_col="TRAIT")
    assert list(hits["chrom"]) == ["1", "1", "1", "1", "X"]  # chr5 not drawn
    assert list(hits["shape_index"]) == list(hits["color_index"]) == [0, 1, 1, 0, 0] and hits["y"].iloc[0] == -1.0
    assert hits["label"].iloc[2] == "1:1200000"  # missing label: CHR:POS
    hits = phenogram_blocks(hits, merge_bp=150e3)
    assert list(hits["block"]) == [0, 0, 1, 2, 3]  # same label; another label; B far; X
    blocks = block_table(hits)
    assert list(blocks["label"]) == ["A", "1:1200000", "B", "C"] and blocks["groups"].iloc[0] == ((0, 0), (1, 1))
    assert blocks["y"].iloc[0] == pytest.approx(-1.05)
    unlabelled = phenogram_blocks(hits.assign(label=["A", "A", "", "B", "C"]), merge_bp=150e3)
    assert list(unlabelled["block"]) == [0, 0, 0, 1, 2]  # an unlabelled neighbour joins the block
    assert phenogram_blocks(hits.assign(label=["A", "Z", "", "", ""]), 150e3)["block"].tolist()[:2] == [0, 1]
    ylims = {0: (-10.0, 0.5), 1: (-10.0, 0.5)}
    two = pd.DataFrame({"row": [0, 0], "col": [0, 0], "y": [-1.0, -1.1]})
    yb = stack_blocks(two, [1.0, 1.0], 0.2, ylims)
    assert abs(yb[0] - yb[1]) == pytest.approx(1.2) and yb.mean() == pytest.approx(-1.05)
    assert stack_overflow(two, [1.0, 1.0], 0.2, ylims) == pytest.approx(2.4 / 10.5)
    assert len(phenogram_hits(None, grid)) == 0
    # shape and colour from two columns: one marker per (shape, colour) pair
    two_cols = phenogram_hits(v.assign(SRC=["a", "a", "b", "b", "a", "a"]), grid, shape_col="TRAIT", color_col="SRC")
    assert list(zip(two_cols["shape_index"], two_cols["color_index"])) == [(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)]


def test_phenogram_wrap_and_columns():
    assert wrap_label("AP3S2,C15orf38-AP3S2", 10) == "AP3S2,\nC15orf38-AP3S2"
    assert wrap_label("FTO", 10) == "FTO" and wrap_label("A,B,C", 0) == "A,B,C"
    assert choose_ncols([10, 10, 10, 10], 25, 12) == 2 and choose_ncols([10, 10], 100, 12) == 2
    grid = grid_positions(pd.DataFrame({"chrom": list("abcd")}), 2)
    assert list(column_x(grid, [10, 10, 10, 10], 40, 2)) == [0, 20, 0, 20]  # fit: aligned slots
    grid3 = grid_positions(pd.DataFrame({"chrom": list("abc")}), 3)
    x = column_x(grid3, [30, 5, 5], 50, 3)  # the wide one keeps its need, the others share the rest
    assert list(x) == pytest.approx([0, 30, 40])
