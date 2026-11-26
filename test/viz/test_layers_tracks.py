"""Track, arc, LD-block, chromatin and ideogram layers on artist properties (§8 step 8b.2)."""

import numpy as np
import pandas as pd
import pytest
from matplotlib.collections import LineCollection, PatchCollection, PathCollection, QuadMesh
from matplotlib.colors import same_color, to_rgb, to_rgba
from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch, PathPatch, Polygon, Rectangle

from gwaslab_agent.viz.layers import get_layer, list_layers
from gwaslab_agent.viz.layers.arcs import arcs, ld_bin_index, ld_links
from gwaslab_agent.viz.layers.chromatin import chromatin
from gwaslab_agent.viz.layers.ideogram import ideogram, phenogram_marks
from gwaslab_agent.viz.layers.ld_block import contact_map, ld_block, ld_block_positions, ld_colormap
from gwaslab_agent.viz.layers.signal_track import feature_track, signal_track, variant_lines
from gwaslab_agent.viz.prepare.ld_block import LDBlock
from gwaslab_agent.viz.themes import resolve_style

STYLE = resolve_style()


def _ax():
    return Figure().add_subplot()


def test_layers_registered_with_sections():
    for name, section in [("signal_track", "tracks"), ("feature_track", "tracks"), ("variant_lines", "tracks"),
                          ("arcs", "arcs"), ("ld_links", "ld"), ("ld_block", "ld"),
                          ("ld_block_positions", "ld_block"), ("contact_map", "contact"),
                          ("chromatin", "chromatin"), ("ideogram", "ideogram"), ("phenogram_marks", "phenogram")]:
        assert name in list_layers()
        assert get_layer(name).default_section == section


def test_signal_track_single_and_series_colours():
    ax = _ax()
    data = pd.DataFrame({"x": [1, 2, 3], "value": [0.0, 2.0, 1.0], "series": ""})
    signal_track(ax, data, STYLE.section("tracks"), ylabel="ATAC")
    assert len(ax.lines) == 1 and same_color(ax.lines[0].get_color(), STYLE["tracks.color"])
    assert ax.lines[0].get_linewidth() == STYLE["tracks.linewidth"]
    assert len(ax.collections) == 1  # filled area
    assert ax.get_ylabel() == "ATAC" and ax.get_ylim() == (0.0, 2.0)
    ax = _ax()
    two = pd.concat([data.assign(series="REF"), data.assign(series="ALT")])
    signal_track(ax, two, STYLE.section("tracks"))
    colors = STYLE["tracks.series_colors"]
    assert [same_color(l.get_color(), c) for l, c in zip(ax.lines, colors)] == [True, True]
    assert [a.get_gid() for a in ax.artists] == ["gl-key:series"]
    ax = _ax()
    signal_track(ax, data, {**STYLE.section("tracks"), "fill_alpha": 0})
    assert len(ax.collections) == 0


def test_feature_track_lines_boxes_labels_highlight():
    ax = _ax()
    data = pd.DataFrame({
        "name": ["A", "B", "A"], "start": [100.0, 300.0, 120.0], "end": [200.0, 400.0, 150.0],
        "strand": ["+", "-", "+"], "kind": ["feature", "feature", "part"], "row": [0, 1, 0],
        "highlight": [True, False, True]})
    sec = STYLE.section("tracks")
    feature_track(ax, data, sec)
    lines = [c for c in ax.collections if isinstance(c, LineCollection)]
    boxes = [c for c in ax.collections if isinstance(c, PatchCollection)]
    assert len(lines) == 1 and len(lines[0].get_segments()) == 1  # A has exons: a line
    assert same_color(lines[0].get_colors()[0], sec["highlight_color"])
    assert len(boxes[0].get_paths()) == 2  # B (no parts) as a box + A's exon
    texts = {t.get_text(): t for t in ax.texts}
    assert set(texts) == {"A →", "← B"}
    assert texts["A →"].get_fontsize() == sec["fontsize"] and texts["A →"].get_fontstyle() == "italic"
    assert ax.get_ylim()[0] <= -(sec["min_rows"] - 1)
    ax = _ax()
    feature_track(ax, data.iloc[:0], sec)  # empty
    assert not ax.collections


def test_feature_names_follow_colour_and_stay_inside():
    """genes and feature_track share draw_features: names in the feature colour, inside the axes."""
    from gwaslab_agent.viz.layers.genes import genes, row_height_pt

    data = pd.DataFrame({
        "name": ["A", "B", "C"], "start": [100.0, 300.0, 500.0], "end": [200.0, 400.0, 600.0],
        "strand": ["+", "-", "+"], "kind": "feature", "row": [0, 1, 2],
        "highlight": [True, False, False]})
    sec = {**STYLE.section("tracks"), "label_color": None}
    for draw, frame, section in [
        (feature_track, data, sec),
        (genes, data.rename(columns={"highlight": "HIGHLIGHT"}).assign(feature="gene").drop(columns="kind"),
         {**STYLE.section("genes"), "label_color": None}),
    ]:
        fig = Figure(figsize=(4, 1.5))
        ax = fig.add_subplot()
        ax.set_xlim(0, 700)
        draw(ax, frame, section)
        texts = {t.get_text(): t for t in ax.texts}
        assert same_color(texts["A →"].get_color(), section["highlight_color"])
        if section.get("label_color") is None:
            assert same_color(texts["← B"].get_color(), section["color"])
        box = ax.get_window_extent()
        for t in ax.texts:
            tb = t.get_window_extent()
            assert tb.y0 >= box.y0 - 0.5 and tb.y1 <= box.y1 + 0.5, t.get_text()
    assert row_height_pt(10) > 10


def test_variant_lines():
    ax = _ax()
    variant_lines(ax, [10, 20], STYLE.section("tracks"))
    assert len(ax.lines) == 2 and ax.lines[0].get_linestyle() == "--"
    assert same_color(ax.lines[0].get_color(), STYLE["tracks.variant_color"])


def test_arcs_patches_and_score_colours():
    ax = _ax()
    data = pd.DataFrame({"start1": [100.0, 150.0], "end1": [110.0, 160.0], "start2": [500.0, 300.0],
                         "end2": [510.0, 310.0], "height": [1.0, 0.4], "score": [np.nan, np.nan]})
    arcs(ax, data, STYLE.section("arcs"))
    patches = [p for p in ax.patches if isinstance(p, PathPatch)]
    assert len(patches) == 6  # band + 2 outlines per arc
    assert same_color(patches[0].get_facecolor()[:3], to_rgba(STYLE["arcs.color"])[:3])
    assert patches[0].get_alpha() == STYLE["arcs.alpha"]
    # Bezier control points at height / 0.75: the outer arc peaks at the arc height
    assert patches[1].get_path().vertices[1][1] == pytest.approx(1.0 / 0.75)
    ax = _ax()
    arcs(ax, data.assign(score=[0.0, 1.0]), STYLE.section("arcs"))
    import matplotlib
    cmap = matplotlib.colormaps[STYLE["arcs.cmap"]]
    # outlines carry arcs.outline_alpha: compare RGB
    assert to_rgb(ax.patches[1].get_edgecolor()) == pytest.approx(to_rgb(cmap(0.0)))
    assert to_rgb(ax.patches[4].get_edgecolor()) == pytest.approx(to_rgb(cmap(1.0)))


def test_ld_links_bins_and_alpha():
    assert list(ld_bin_index(np.array([0.1, 0.2, 0.5, 1.0, np.nan]), [0.2, 0.4, 0.6, 0.8, 1.0])) == [0, 0, 2, 4, -1]
    ax = _ax()
    data = pd.DataFrame({"x1": [0, 0], "y1": [1, 1], "x2": [5, 6], "y2": [2, 3], "r2": [0.9, 0.3]})
    sec = STYLE.section("ld")
    ld_links(ax, data, sec)
    lc = ax.collections[0]
    rgba = lc.get_colors()
    assert same_color(rgba[0][:3], to_rgba(sec["colors"][4])[:3]) and rgba[0][3] == pytest.approx(sec["link_alpha"] * 0.9)
    assert same_color(rgba[1][:3], to_rgba(sec["colors"][1])[:3])


def test_ld_block_triangle_colours_and_positions():
    r2 = np.array([[1.0, 0.1, np.nan], [0.1, 1.0, 0.5], [np.nan, 0.5, 1.0]])
    blk = LDBlock(r2=r2, pos=[100, 150, 400], xspan=(0, 600), highlight=[False, True, False])
    ax = _ax()
    ld_block(ax, blk, STYLE.section("ld"))
    mesh = [c for c in ax.collections if isinstance(c, QuadMesh)][0]
    cmap, norm = ld_colormap(STYLE.section("ld"))
    values = mesh.get_array().compressed()  # upper triangle only: 6 cells
    assert len(values) == 6
    face = mesh.to_rgba(values)
    colors = {tuple(np.round(f, 4)) for f in face}
    expect = {tuple(np.round(to_rgba(c), 4)) for c in (STYLE["ld.colors"][4], STYLE["ld.colors"][0],
                                                         STYLE["ld.colors"][2], STYLE["ld.missing_color"])}
    assert colors == expect
    ld_block_positions(ax, blk, STYLE.section("ld_block"))
    connectors = ax.collections[-1]
    segs = connectors.get_segments()
    assert len(segs) == 3
    assert same_color(connectors.get_colors()[-1], STYLE["ld_block.highlight_color"])  # highlighted drawn last
    assert segs[-1][0][0] == 150 and segs[-1][1][0] == 300  # position -> centre of cell 2 of 3 over 0..600
    assert ax.get_ylim()[0] == -300


def test_contact_map_triangle():
    ax = _ax()
    contact_map(ax, {"values": np.eye(4), "edges": np.arange(5) * 100.0}, STYLE.section("contact"))
    mesh = ax.collections[0]
    assert isinstance(mesh, QuadMesh) and len(mesh.get_array().compressed()) == 10
    assert ax.get_ylim() == (-200.0, 0.0)


def test_chromatin_state_colours_and_labels():
    ax = _ax()
    data = pd.DataFrame({"row": [0, 1], "start": [100.0, 200.0], "end": [150.0, 300.0], "state": [1, 15]})
    chromatin(ax, data, STYLE.section("chromatin"), labels=["E098", "E099"])
    face = ax.collections[0].get_facecolors()
    assert same_color(face[0], STYLE["chromatin.colors"][0]) and same_color(face[1], STYLE["chromatin.colors"][14])
    assert [t.get_text() for t in ax.get_yticklabels()] == ["E098", "E099"]


def test_ideogram_bands_centromere_outline():
    ax = _ax()
    ax.set_xlim(0, 2)
    ax.set_ylim(-3, 0.5)
    bands = pd.DataFrame({"START": [0, 1e6, 1.5e6], "END": [1e6, 1.5e6, 3e6], "STAIN": ["gpos50", "acen", "gneg"]})
    sec = STYLE.section("ideogram")
    ideogram(ax, bands, sec, x=0.1, size=3e6, centromere=(1e6, 1.5e6), name="7")
    arms = [p for p in ax.patches if isinstance(p, FancyBboxPatch)]
    rects = [p for p in ax.patches if isinstance(p, Rectangle) and not isinstance(p, FancyBboxPatch)]
    cen = [p for p in ax.patches if isinstance(p, Polygon)]
    assert len(arms) == 2 and len(cen) == 2
    assert arms[0].get_linewidth() == sec["outline_width"] and same_color(arms[0].get_edgecolor(), sec["outline_color"])
    stains = dict(zip(sec["stains"], sec["stain_colors"]))
    assert any(same_color(r.get_facecolor(), stains["gpos50"]) for r in rects)
    assert all(r.get_clip_path() is not None for r in rects)
    assert ax.texts[0].get_text() == "7" and ax.texts[0].get_fontsize() == sec["fontsize"]
    with pytest.raises(Exception, match="stain_colors"):
        ideogram(_ax(), bands, {**sec, "stain_colors": sec["stain_colors"][:2]}, x=0, size=3e6,
                 centromere=(1e6, 1.5e6))


def test_phenogram_marks_groups_labels_leaders():
    ax = _ax()
    data = pd.DataFrame({"x0": [0.0, 0.0, 0.0], "x1": [6.0, 6.0, 6.0], "xb": [13.0, 13.0, 13.0],
                         "y": [-1.0, -1.2, -3.0], "yb": [-1.1, -1.1, -3.0], "block": [0, 0, 1],
                         "label": ["A", "A", ""], "groups": [((0, 0), (1, 1)), ((0, 0), (1, 1)), ((2, 2),)]})
    sec = STYLE.section("phenogram")
    phenogram_marks(ax, data, sec)
    lcs = [c for c in ax.collections if isinstance(c, LineCollection)]
    assert len(lcs[0].get_segments()) == 3 and len(lcs[1].get_segments()) == 3  # a bar and a leader per variant
    assert same_color(lcs[0].get_colors()[0], sec["line_color"]) and same_color(lcs[1].get_colors()[0], sec["leader_color"])
    assert tuple(lcs[1].get_segments()[0][-1]) == (13.0, -1.1)  # leaders end at the block
    sc = [c for c in ax.collections if isinstance(c, PathCollection)]
    assert len(sc) == 3  # one marker per group in a block, one shape/colour per group
    assert same_color(sc[0].get_facecolors()[0], sec["colors"][0]) and sc[0].get_sizes()[0] == pytest.approx(sec["marker_size"] ** 2)
    xs = sorted(float(c.get_offsets()[0][0]) for c in sc[:2])
    assert xs[1] - xs[0] == pytest.approx(sec["marker_size"] + sec["marker_gap"])
    assert [t.get_text() for t in ax.texts] == ["A"] and ax.texts[0].get_fontsize() == sec["fontsize"]
    assert ax.texts[0].get_position()[0] > xs[1]  # label after the markers
