"""8b.2 genome-wide plots: prepare (values), layers (artists), one smoke render per op.

plot_manhattan, plot_qq, plot_mqq, plot_snp_density, plot_miami; v4 image snapshots are
not a baseline, so renders are checked on artist properties (fonts, sizes, palette).
"""

from xml.etree import ElementTree

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_hex
from matplotlib.figure import Figure
from PIL import Image

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.viz.layers import get_layer, list_layers
from gwaslab_agent.viz.layers.highlight import highlight
from gwaslab_agent.viz.layers.labels import labels, side_labels
from gwaslab_agent.viz.prepare.label_positions import spread_positions
from gwaslab_agent.viz.layers.scatter import scatter
from gwaslab_agent.viz.layers.thresholds import diagonal, thresholds
from gwaslab_agent.viz.coords import GenomeCoord
from gwaslab_agent.viz.layout.save import save_figure
from gwaslab_agent.viz.prepare.density import snp_density
from gwaslab_agent.viz.prepare.genome import chromosome_spans
from gwaslab_agent.viz.prepare.manhattan import highlight_mask, lead_rows, mlog10p
from gwaslab_agent.viz.prepare.variants import plottable
from gwaslab_agent.viz.prepare.qq import lambda_gc, qq_points
from gwaslab_agent.viz.themes import resolve_style, style_context

DEFAULT = resolve_style("gwaslab")


def _sumstats(seed=0, n_per_chr=400, chroms=(1, 2, 3, 23)):
    rng = np.random.default_rng(seed)
    frames = []
    for c in chroms:
        pos = np.sort(rng.choice(np.arange(1, 50_000_000), n_per_chr, replace=False))
        p = rng.uniform(size=n_per_chr)
        if c in (2, 23):
            p[n_per_chr // 2] = 1e-20
            p[n_per_chr // 2 + 1] = 1e-12
        frames.append(pd.DataFrame({"CHR": c, "POS": pos, "P": p, "EAF": rng.uniform(0.01, 0.99, n_per_chr)}))
    df = pd.concat(frames, ignore_index=True)
    df["SNPID"] = df["CHR"].astype(str) + ":" + df["POS"].astype(str)
    df["NAME"] = "gene" + df["CHR"].astype(str)
    return df


# --------------------------------------------------------------------------- prepare


def test_mlog10p_prefers_mlog10p_then_p():
    df = pd.DataFrame({"P": [0.1, 1e-8]})
    assert mlog10p(df).tolist() == pytest.approx([1.0, 8.0])
    assert mlog10p(df.assign(MLOG10P=[3.0, 4.0])).tolist() == [3.0, 4.0]
    with pytest.raises(InputError) as err:
        mlog10p(pd.DataFrame({"BETA": [1.0]}))
    assert err.value.hint_op == "qc.fill_data"


def _points(df):
    rows = plottable(df).frame
    return GenomeCoord.from_frames(rows).place(rows)


def test_genome_points_drops_invalid_and_alternates_tone():
    df = pd.DataFrame({"CHR": ["1", "1", "2", "X", None], "POS": [10, 20, 5, 7, 1],
                       "P": [0.5, 0.01, 0.2, 0.3, 0.1]})
    pts = _points(df)
    assert len(pts) == 4 and pts["CHR"].tolist() == [1, 1, 2, 23]
    assert pts["tone"].tolist() == [0, 0, 1, 0]
    assert (np.diff(pts["x"].to_numpy()) > 0).all()
    assert "CHR" in df and df["CHR"].tolist()[0] == "1"  # input unchanged


def test_highlight_mask_window():
    pts = pd.DataFrame({"CHR": [1, 1, 1, 2], "POS": [1000, 1500, 9000, 1200], "SNPID": ["a", "b", "c", "d"]})
    assert highlight_mask(pts, ["a"], 1).tolist() == [True, True, False, False]
    assert highlight_mask(pts, ["zz"], 1).tolist() == [False] * 4
    assert highlight_mask(pts, None, 1).tolist() == [False] * 4


def test_lead_rows_one_per_locus():
    pts = pd.DataFrame({"CHR": [1, 1, 1, 2], "POS": [100, 200, 900_000, 50],
                        "y": [9.0, 12.0, 8.0, 3.0], "x": [1.0, 2.0, 3.0, 4.0]})
    leads = lead_rows(pts, 5e-8, 500)
    assert leads["POS"].tolist() == [200, 900_000]


def test_qq_points_and_lambda():
    rng = np.random.default_rng(1)
    y = -np.log10(rng.uniform(size=2000))
    pts = qq_points(y)
    assert len(pts) == 2000 and (np.diff(pts["observed"]) <= 0).all()
    assert pts["expected"].iloc[0] == pytest.approx(-np.log10(0.5 / 2000))
    assert lambda_gc(y) == pytest.approx(1.0, abs=0.1)
    strat = qq_points(y, maf=rng.uniform(0, 0.5, 2000))
    assert strat["group"].nunique() == 4
    chrom = np.r_[np.ones(1000), np.full(1000, 23)]
    assert lambda_gc(np.r_[y[:1000], np.full(1000, 10.0)], chrom) == pytest.approx(lambda_gc(y[:1000]))


def test_snp_density_counts_neighbours():
    df = pd.DataFrame({"CHR": [1, 1, 1, 2], "POS": [100, 150, 10_000, 100]})
    assert snp_density(df, 1).tolist() == [1, 1, 0, 0]
    assert snp_density(df.assign(DENSITY=[5, 6, 7, 8]), 1).tolist() == [5, 6, 7, 8]


def test_spread_positions_keeps_gap_and_bounds():
    out = spread_positions([5, 5, 5, 20], 2, 0, 21)
    assert out.tolist() == pytest.approx([3, 5, 7, 20])
    assert (np.diff(spread_positions([0, 0, 0, 0], 1, 0, 10)) >= 1 - 1e-9).all()
    assert spread_positions([0, 0], 1, 0, 10)[0] >= 0
    assert spread_positions([9.9, 10], 1, 0, 10)[-1] <= 10


# --------------------------------------------------------------------------- layers


def _ax(style=DEFAULT):
    fig = Figure(figsize=(4, 2))
    return fig, fig.add_subplot()


def test_layers_registered():
    assert {"scatter", "thresholds", "diagonal", "highlight", "labels", "corner_text"} <= set(list_layers())
    assert get_layer("scatter") is scatter


def test_scatter_layer_colours_size_rasterised():
    fig, ax = _ax()
    data = pd.DataFrame({"x": [1, 2, 3], "y": [1, 2, 3], "tone": [0, 1, 0]})
    scatter(ax, data, DEFAULT.section("scatter"), colors=DEFAULT["chromosome.colors"], hue="tone")
    (coll,) = ax.collections
    assert [to_hex(c).upper() for c in coll.get_facecolors()] == [
        DEFAULT["chromosome.colors"][i].upper() for i in (0, 1, 0)]
    assert coll.get_sizes()[0] == DEFAULT["scatter.size"] ** 2
    assert coll.get_rasterized()


def test_thresholds_and_diagonal():
    fig, ax = _ax()
    thresholds(ax, [7.3], DEFAULT.section("thresholds"), suggestive=[5.0])
    diagonal(ax, 4.0, DEFAULT.section("thresholds"))
    sig, sugg, diag = ax.lines
    assert sig.get_ydata()[0] == 7.3 and sig.get_linestyle() == "--"
    assert sugg.get_linestyle() == ":"
    assert to_hex(sig.get_color()).upper() == DEFAULT["thresholds.color"].upper()
    assert sig.get_linewidth() == DEFAULT["thresholds.linewidth"]
    assert list(diag.get_xdata()) == [0, 4.0]


def test_highlight_layer_uses_highlight_colours():
    fig, ax = _ax()
    highlight(ax, pd.DataFrame({"x": [1, 2], "y": [3, 4]}), DEFAULT.section("highlight"))
    (coll,) = ax.collections
    assert to_hex(coll.get_facecolors()[0]).upper() == DEFAULT["highlight.colors"][0].upper()


def _text_boxes(ax):
    from matplotlib.text import Annotation, Text

    ax.figure.draw_without_rendering()  # annotations take their offsets at draw time
    # the text only (an Annotation's own extent includes its arrow)
    return [Text.get_window_extent(t) for t in ax.texts if isinstance(t, Annotation)]


def test_side_labels_free_slots_and_sides():
    fig, ax = _ax()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 10)
    # three points almost on top of each other: labels stack instead of overlapping
    data = pd.DataFrame({"x": [20.0, 20.1, 20.2, 90.0], "y": [5.0, 5.05, 4.95, 5.0],
                         "label": ["A", "B", "C", "D"]})
    assert side_labels(ax, data, DEFAULT.section("labels")) == 4
    boxes = _text_boxes(ax)
    assert not any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[i + 1:])
    by_text = {t.get_text(): t for t in ax.texts}
    # "auto": right of the point, left near the right edge
    assert by_text["A"].get_ha() == "left" and by_text["D"].get_ha() == "right"
    assert by_text["A"].arrow_patch is not None
    # a column of sides; the first labels.max rows only
    capped = resolve_style("gwaslab", {"labels.max": 1})
    fig, ax = _ax()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 10)
    side_labels(ax, data.assign(S="left"), capped.section("labels"), side="S")
    assert [(t.get_text(), t.get_ha()) for t in ax.texts] == [("A", "right")]


def test_side_labels_avoid_legend_and_drop_without_room():
    fig, ax = _ax()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 10)
    ax.plot([0, 1], [0, 1], label="a long legend entry")
    leg = ax.legend(loc="upper right")
    side_labels(ax, pd.DataFrame({"x": [60.0], "y": [9.5], "label": ["A"]}), DEFAULT.section("labels"))
    assert not _text_boxes(ax)[0].overlaps(leg.get_window_extent())
    # more labels than lines in a tiny axes: the rest are left out
    fig, ax = _ax()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 10)
    many = pd.DataFrame({"x": [50.0] * 30, "y": [5.0] * 30, "label": [f"v{i}" for i in range(30)]})
    drawn = side_labels(ax, many, DEFAULT.section("labels"))
    assert 0 < drawn < 30 and len(ax.texts) == drawn


def test_labels_layer_no_overlap_and_style():
    fig, ax = _ax()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 10)
    data = pd.DataFrame({"x": [50.0, 50.1, 50.2], "y": [8.0, 9.0, 7.0], "label": ["A", "B", "C"]})
    labels(ax, data, DEFAULT.section("labels"), y_text=10)
    assert [t.get_text() for t in ax.texts] == ["A", "B", "C"]
    xs = [t.get_position()[0] for t in ax.texts]
    assert min(np.diff(xs)) > 0.5
    t = ax.texts[0]
    assert t.get_fontsize() == DEFAULT["labels.fontsize"] and t.get_rotation() == DEFAULT["labels.rotation"]
    from matplotlib.patches import FancyArrowPatch
    arrows = [p for p in ax.patches if isinstance(p, FancyArrowPatch)]
    assert len(arrows) == 3 and arrows[0].get_arrowstyle().__class__.__name__ == "CurveFilledB"
    # leader stops short of both the label row (y=10) and the point (y=8): v4 gaps
    ys = arrows[0]._path_original.vertices[:, 1]
    assert ys[0] < 10 and ys[-1] > 8.0
    capped = resolve_style("gwaslab", {"labels.max": 1})
    fig, ax = _ax()
    ax.set_xlim(0, 100)
    labels(ax, data, capped.section("labels"), y_text=10)
    assert [t.get_text() for t in ax.texts] == ["B"]


def test_genome_axis_ticks_and_names():
    fig, ax = _ax()
    GenomeCoord.from_frames(plottable(_sumstats()).frame).decorate(ax, fontsize=7)
    assert [t.get_text() for t in ax.get_xticklabels()] == ["1", "2", "3", "X"]
    assert ax.get_xlabel() == "Chromosome"


# --------------------------------------------------------------------------- ops


@pytest.fixture(scope="module")
def sumstats():
    return gl.Sumstats(_sumstats(), fmt="gwaslab", verbose=False)


def _check_style(fig, width):
    style = resolve_style("gwaslab", {"figure.width": width})
    w_mm = fig.get_size_inches()[0] * 25.4
    assert w_mm == pytest.approx({"single": 89.0, "double": 183.0}[width])
    for ax in fig.axes:
        for tick in ax.get_yticklabels():
            assert tick.get_fontsize() == style["font.size"]
            assert tick.get_fontfamily()[0] in style["font.family"] + ["sans-serif"]
        if ax.get_ylabel():
            assert ax.yaxis.label.get_fontsize() == style["font.label_size"]


@pytest.mark.parametrize("width", ["single", "double"])
def test_plot_manhattan_render(sumstats, width):
    fig = sumstats.plot_manhattan(anno="NAME", highlight=["2:" + str(sumstats.data.loc[400, "POS"])],
                                  style_overrides={"figure.width": width}, verbose=False)
    assert isinstance(fig, Figure)
    _check_style(fig, width)
    ax = fig.axes[0]
    colours = {to_hex(c).upper() for c in ax.collections[0].get_facecolors()}
    assert colours == {c.upper() for c in DEFAULT["chromosome.colors"]}
    assert sorted(t.get_text() for t in ax.texts) == ["gene2", "gene23"]


@pytest.mark.parametrize("width", ["single", "double"])
def test_plot_qq_render(sumstats, width):
    fig = sumstats.plot_qq(stratified=True, style_overrides={"figure.width": width}, verbose=False)
    _check_style(fig, width)
    ax = fig.axes[0]
    used = [to_hex(c.get_facecolors()[0]).upper() for c in ax.collections]
    # MAF bins, rare to common, in qq.maf_colors (GWASLab v4)
    assert used == [c.upper() for c in DEFAULT["qq.maf_colors"][:len(used)]]
    assert any("GC" in t.get_text() for t in ax.texts)


@pytest.mark.parametrize("width", ["single", "double"])
def test_plot_mqq_render(sumstats, width):
    fig = sumstats.plot_mqq(style_overrides={"figure.width": width}, verbose=False)
    _check_style(fig, width)
    man, qq = fig.axes
    assert man.get_ylim() == qq.get_ylim()


@pytest.mark.parametrize("width", ["single", "double"])
def test_plot_snp_density_render(sumstats, width):
    fig = sumstats.plot_snp_density(window_kb=500, style_overrides={"figure.width": width}, verbose=False)
    _check_style(fig, width)


@pytest.mark.parametrize("width", ["single", "double"])
@pytest.mark.parametrize("skip", [0, 3])
def test_plot_miami_render(width, skip, tmp_path):
    s1 = gl.Sumstats(_sumstats(1), fmt="gwaslab", verbose=False)
    s2 = gl.Sumstats(_sumstats(2, chroms=(1, 2, 3, 4)), fmt="gwaslab", verbose=False)
    multi = gl.SumstatsMulti([s1, s2], names=["a", "b"], verbose=False)
    overrides = {"figure.width": width, "axes.skip": skip}
    fig = multi.plot_miami(per_study={"b": {"highlight": ["1:1"]}}, style_overrides=overrides,
                           verbose=False)
    _check_style(fig, width)
    top, bottom = fig.axes
    assert bottom.yaxis_inverted() and not top.yaxis_inverted()
    assert top.get_xlim() == bottom.get_xlim()
    assert top.spines["bottom"].get_visible() and bottom.spines["top"].get_visible()
    assert top.get_xticks() == pytest.approx(bottom.get_xticks())
    canvas = FigureCanvasAgg(fig)
    expected = ["1", "2", "3", "4", "X"]
    for height_scale in (1, 1.5):
        width_in, height_in = fig.get_size_inches()
        fig.set_size_inches(width_in, height_in * height_scale)
        canvas.draw()
        assert [label.get_text() for label in top.get_xticklabels()] == expected
        assert bottom.get_xticklabels() == []
        y_mid = (top.bbox.ymin + bottom.bbox.ymax) / 2
        for upper, lower in zip(top.xaxis.get_major_ticks(), bottom.xaxis.get_major_ticks(), strict=True):
            assert upper.tick1line.get_visible() and lower.tick2line.get_visible()
            assert not upper.tick2line.get_visible() and not lower.tick1line.get_visible()
            assert upper.tick1line.get_markersize() == lower.tick2line.get_markersize()
            assert upper.tick1line.get_markeredgewidth() == lower.tick2line.get_markeredgewidth()
            assert upper.get_tickdir() == lower.get_tickdir()
            bbox = upper.label1.get_window_extent(canvas.get_renderer())
            x_tick = top.get_xaxis_transform().transform((upper.get_loc(), 0))[0]
            assert (bbox.x0 + bbox.x1) / 2 == pytest.approx(x_tick, abs=0.01)
            assert (bbox.y0 + bbox.y1) / 2 == pytest.approx(y_mid, abs=0.01)

    style = resolve_style("gwaslab", overrides)
    with Image.open(save_figure(fig, tmp_path / "miami.png", style)) as png:
        assert png.format == "PNG"
        png.verify()
    svg = ElementTree.parse(save_figure(fig, tmp_path / "miami.svg", style))
    texts = svg.findall(".//{http://www.w3.org/2000/svg}text")
    chromosome_y = next(label.get("y") for label in texts if label.text == "X")
    assert [label.text for label in texts if label.get("y") == chromosome_y] == expected

    with pytest.raises(UsageError):
        multi.plot_miami(per_study={"c": {"highlight": ["x"]}}, verbose=False)
    with pytest.raises(UsageError, match="cannot differ by study"):
        multi.plot_miami(per_study={"a": {"style": "gwaslab"}}, verbose=False)


def test_font_override_and_thinning(sumstats):
    fig = sumstats.plot_manhattan(style_overrides={"font.size": 12}, verbose=False)
    assert fig.axes[0].get_yticklabels()[0].get_fontsize() == 12
    thin = sumstats.plot_manhattan(style_overrides={"thinning.x_bins": 10, "thinning.y_bins": 2},
                                   verbose=False)
    assert len(thin.axes[0].collections[0].get_offsets()) < len(sumstats.data)


def test_style_context_does_not_leak(sumstats):
    before = matplotlib.rcParams["font.size"]
    with style_context("gwaslab", {"font.size": 12}):
        pass
    sumstats.plot_mqq(style_overrides={"font.size": 12}, verbose=False)
    assert matplotlib.rcParams["font.size"] == before


def test_thresholds_extra_levels(sumstats):
    fig = sumstats.plot_manhattan(style_overrides={"thresholds.extra_levels": [1e-5], "thresholds.extra_color": "#CB132D"},
                                  verbose=False)
    ys = {round(line.get_ydata()[0], 6): to_hex(line.get_color()).upper() for line in fig.axes[0].lines
          if len(set(line.get_ydata())) == 1}
    assert ys[5.0] == "#CB132D"
    assert ys[round(-np.log10(5e-8), 6)] == to_hex(DEFAULT["thresholds.color"]).upper()


def test_miami_halves_fit_their_own_study():
    s1 = gl.Sumstats(_sumstats(1), fmt="gwaslab", verbose=False)
    df2 = _sumstats(2)
    df2["P"] = np.maximum(df2["P"], 1e-3)  # a weak second study
    s2 = gl.Sumstats(df2, fmt="gwaslab", verbose=False)
    multi = gl.SumstatsMulti([s1, s2], names=["a", "b"], verbose=False)
    shared = multi.plot_miami(verbose=False).axes
    own = multi.plot_miami(style_overrides={"miami.shared_ylim": False}, verbose=False).axes
    assert sorted(shared[0].get_ylim()) == sorted(shared[1].get_ylim())
    assert max(own[1].get_ylim()) < max(own[0].get_ylim())


def test_qq_maf_edges(sumstats):
    fig = sumstats.plot_qq(stratified=True, style_overrides={"qq.maf_edges": [0, 0.1, 0.5]}, verbose=False)
    assert len([c for c in fig.axes[0].collections if len(c.get_offsets())]) <= 2
    with pytest.raises(UsageError, match="maf_edges"):
        sumstats.plot_qq(stratified=True, style_overrides={"qq.maf_edges": [0.2, 0.1]}, verbose=False)


def test_snp_density_guides_and_shading(sumstats):
    fig = sumstats.plot_snp_density(window_kb=500, style_overrides={
        "density.mean_line": True, "density.median_line": True, "density.color_by_density": True,
        "density.levels": 3}, verbose=False)
    ax = fig.axes[0]
    assert len([line for line in ax.lines if len(set(line.get_ydata())) == 1]) == 2
    colours = {to_hex(c) for col in ax.collections for c in col.get_facecolors()}
    assert not colours & {c.lower() for c in DEFAULT["chromosome.colors"]}
