"""gl.plot_panels (YAML layouts), gl.plot_track, gl.plot_arc, gl.plot_ld_block,
Sumstats.plot_ld_block and Sumstats.plot_phenogram (§8 step 8b.2)."""

import os
import sys
from xml.etree import ElementTree

import numpy as np
import pandas as pd
import pytest
import yaml
from matplotlib.colors import same_color, to_hex

import gwaslab_agent as gl
from gwaslab_agent.viz.layers.legend import find_keys
from gwaslab_agent.api.panels import register_panel_loader  # noqa: F401  (public extension point)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.viz.layers import register_layer
from gwaslab_agent.viz.themes import resolve_style

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "fixtures"))
from panel_demo_fixtures import setup_demo  # noqa: E402

REGION = "7:126253550-128253550"
MM = 25.4
SVG = {"svg": "http://www.w3.org/2000/svg"}


@pytest.fixture(scope="module")
def demo():
    return setup_demo()


def _check_fonts(fig, style):
    """Every text uses the theme's font families; tick labels font.size, axis labels font.label_size."""
    ax = fig.axes[-1]
    for t in ax.get_xticklabels():
        assert t.get_fontsize() == style["font.size"]
        assert t.get_fontfamily() == [*style["font.family"], "sans-serif"]
    assert ax.xaxis.label.get_fontsize() == style["font.label_size"]


@pytest.mark.parametrize("width,mm", [("single", 89), ("double", 183)])
def test_plot_track_gtf_widths_fonts_palette(demo, width, mm):
    fig = gl.plot_track(demo["gtf"], region=REGION, highlight=[126520000],
                        style_overrides={"figure.width": width}, verbose=False)
    style = resolve_style(overrides={"figure.width": width})
    assert fig.get_figwidth() * MM == pytest.approx(mm)
    _check_fonts(fig, style)
    ax = fig.axes[0]
    assert ax.get_xlim() == (126253550, 128253550)
    assert ax.xaxis.label.get_text() == "Chromosome 7 (Mb)"
    boxes = ax.collections[0]
    face = boxes.get_facecolors()
    assert same_color(face[0], style["tracks.highlight_color"])  # DEMOGENE1 contains the position
    assert same_color(face[1], style["tracks.color"])
    assert {t.get_text() for t in ax.texts} == {"DEMOGENE1 →", "← DEMOGENE2"}
    assert all(t.get_fontsize() == style["tracks.fontsize"] for t in ax.texts)


def test_plot_arc_score_colourbar_and_out(demo, tmp_path):
    out = tmp_path / "arc.pdf"
    fig = gl.plot_arc(demo["bedpe"], region=REGION, score_col="score", out=out, verbose=False)
    assert out.exists() and out.stat().st_size > 0
    ax = fig.axes[0]
    assert len(ax.patches) == 3 * 2  # two loops
    cax = ax.child_axes[0]  # colour bar inset, named on its left
    assert cax.get_ylabel() == "score"
    assert ax.get_ylim()[1] > 1.05  # a band above the arcs holds the bar
    assert len([t for t in cax.get_xticks() if cax.get_xlim()[0] <= t <= cax.get_xlim()[1]]) <= 3
    auto = gl.plot_arc(demo["bedpe"], region=REGION, verbose=False)  # a numeric score column: coloured
    assert auto.axes[0].child_axes and auto.axes[0].child_axes[0].get_ylabel() == "score"
    fig = gl.plot_arc(demo["bedpe"], region=REGION, score_col=None, verbose=False)
    assert not fig.axes[0].child_axes and fig.axes[0].get_ylim()[1] == pytest.approx(1.05)
    edge = fig.axes[0].patches[1].get_edgecolor()
    assert same_color(edge[:3], resolve_style()["arcs.color"]) and edge[3] == resolve_style()["arcs.outline_alpha"]


def test_plot_track_size_overrides(demo):
    big = {"figure.width": "double", "font.size": 12, "font.label_size": 14, "tracks.fontsize": 11}
    fig = gl.plot_track(demo["gtf"], region=REGION, style_overrides=big, verbose=False)
    style = resolve_style(overrides=big)
    assert fig.get_figwidth() * MM == pytest.approx(183)
    _check_fonts(fig, style)
    assert all(t.get_fontsize() == style["tracks.fontsize"] for t in fig.axes[0].texts)


def _layout(demo):
    return {
        "region": REGION,
        "figure": {"width": "double"},  # height ratios: 1 per track, 3 for the LD triangle
        "variants": [126520000],
        "panels": [
            {"title": "Genes", "layers": [{"layer": "feature_track", "file": demo["gtf"]}]},
            {"title": "Loops", "layers": [{"layer": "arcs", "file": demo["bedpe"], "score": "score"}]},
            {"layers": [{"layer": "chromatin", "files": [demo["chromatin_bed"]], "labels": ["E098"]}]},
            {"layers": [{"layer": "ld_block", "vcf": demo["vcf"]}]},
        ],
    }


@pytest.mark.parametrize("ext", ["png", "svg"])
def test_plot_panels_from_yaml_file(demo, tmp_path, ext):
    path = tmp_path / "layout.yaml"
    path.write_text(yaml.safe_dump(_layout(demo)))
    out = tmp_path / f"panels.{ext}"
    fig = gl.plot_panels(path, data={"sumstats": gl.Sumstats(demo["sumstats"], verbose=False)}, out=out,
                         verbose=False)
    assert out.exists()
    if ext == "svg":
        svg = ElementTree.parse(out)
        assert svg.findall(".//svg:path", SVG)
        assert {"Genes", "Loops"} <= {t.text for t in svg.findall(".//svg:text", SVG)}
    axes = fig.axes
    assert len(axes) == 4
    assert fig.get_figwidth() * MM == pytest.approx(183)
    heights = [a.get_position().height for a in axes]
    assert heights[3] == pytest.approx(3 * heights[0], rel=0.01)  # default triangle ratio
    assert len(axes[3].child_axes) == 1  # r2 colour bar on the LD panel
    assert axes[0].get_ylabel() == "Genes" and axes[1].get_ylabel() == "Loops"
    assert all(a.get_xlim() == (126253550, 128253550) for a in axes)  # one genomic x axis
    assert axes[-1].xaxis.label.get_text() == "Chromosome 7 (Mb)"
    fig.canvas.draw()
    assert not any(t.get_visible() and t.get_text() for t in axes[0].get_xticklabels())
    assert any(t.get_visible() and t.get_text() for t in axes[-1].get_xticklabels())
    # variant line on track panels, not on the LD triangle
    style = resolve_style()
    assert any(same_color(l.get_color(), style["tracks.variant_color"]) for l in axes[0].lines)
    assert not any(same_color(l.get_color(), style["tracks.variant_color"]) for l in axes[3].lines)


def test_plot_panels_relative_paths_and_overrides(demo, tmp_path):
    import shutil

    shutil.copy(demo["gtf"], tmp_path / "genes.gtf")
    spec = {"region": REGION, "style_overrides": {"tracks.color": "#000000"},
            "panels": [{"layers": [{"layer": "feature_track", "file": "genes.gtf"}]}]}
    path = tmp_path / "l.yaml"
    path.write_text(yaml.safe_dump(spec))
    fig = gl.plot_panels(path, verbose=False)
    assert same_color(fig.axes[0].collections[0].get_facecolors()[0], "#000000")
    fig = gl.plot_panels(path, style_overrides={"tracks.color": "#FF0000"}, verbose=False)  # op wins
    assert same_color(fig.axes[0].collections[0].get_facecolors()[0], "#FF0000")


def test_plot_panels_bundles_from_data(demo):
    from gwaslab_agent.viz.prepare.bundles import OverlayBundle, TrackBundle

    start, end = 126253550, 128253550
    meta = pd.DataFrame({"name": ["RNA_SEQ"], "strand": ["+"]})
    tb = TrackBundle(values=np.linspace(0, 1, 200), metadata=meta, resolution=10_000, region=(7, start, end))
    ov = OverlayBundle(tracks={"REF": tb, "ALT": tb}, region=(7, start, end))
    layout = {"panels": [{"layers": [{"layer": "signal_track", "data": "rna"}]},
                         {"layers": [{"layer": "signal_track", "data": "ov"}]},
                         {"layers": [{"layer": "contact_map", "data": "hic"}]}]}
    fig = gl.plot_panels(layout, region=REGION, data={"rna": tb, "ov": ov, "hic": demo["ag_contact"]}, verbose=False)
    a0, a1, a2 = fig.axes
    assert a0.get_ylabel() == "RNA_SEQ" and len(a0.lines) == 1
    assert len(a1.lines) == 2 and [a.get_gid() for a in a1.artists] == ["gl-key:series"]
    assert a2.collections and a2.get_ylim()[1] == 0
    # contact map: a colour bar of its values in the lower-right corner
    (cbar,) = a2.child_axes
    pos, box = cbar.get_position(), a2.get_position()
    assert pos.x1 <= box.x1 and pos.y1 < box.y0 + box.height / 2
    values = np.asarray(demo["ag_contact"].values, dtype=float)
    assert cbar.get_xlim()[1] <= np.nanmax(values) + 1e-9


def test_plot_panels_generic_layer_by_name(monkeypatch):
    from gwaslab_agent.viz import layers

    monkeypatch.setattr(layers, "_LAYERS", layers._LAYERS.copy())
    calls = {}

    @register_layer("test_dummy_marks")
    def dummy(ax, data, style_section, *, label=None):
        calls.update(data=data, section=style_section, label=label)
        ax.plot(data["x"], data["y"])

    df = pd.DataFrame({"x": [126300000, 127000000], "y": [1, 2]})
    layout = {"panels": [{"layers": [{"layer": "test_dummy_marks", "data": "pts", "section": "scatter",
                                      "label": "hi"}]}]}
    gl.plot_panels(layout, region=REGION, data={"pts": df}, verbose=False)
    assert calls["data"] is df and calls["label"] == "hi" and calls["section"]["size"] == resolve_style()["scatter.size"]


@pytest.mark.parametrize("layout,match", [
    ({"panels": []}, "non-empty"),
    ({"panels": [{"layers": [{"layer": "nope"}]}]}, "unknown layer 'nope'"),
    ({"panels": [{"layers": [{"layer": "arcs"}]}]}, "needs file"),
    ({"panels": [{"layers": [{"layer": "arcs", "file": "x", "colour": "red"}]}]}, "unknown key"),
    ({"panelz": []}, "unknown key"),
    ({"panels": [{"layers": [{"layer": "signal_track", "data": "missing"}]}]}, "not in plot_panels"),
    ({"figure": {"height_ratios": [1, 2]}, "panels": [{"layers": [{"layer": "variant_lines"}]}]}, "height_ratios"),
])
def test_plot_panels_layout_errors(layout, match):
    with pytest.raises(UsageError, match=match):
        gl.plot_panels(layout, region=REGION, verbose=False)


@pytest.mark.parametrize("layout,region,match", [
    ({"panels": [{"kind": "association"}]}, None, "panel kind 'association' needs data"),
    ({"panels": [{"kind": "regional"}]}, REGION, "panel kind 'regional' needs data"),
    ({"panels": [{"kind": "pip"}]}, REGION, "panel kind 'pip' needs pipcs"),
    ({"figure": {"width": "wide"}, "panels": [{"layers": [{"layer": "variant_lines", "positions": [127e6]}]}]},
     REGION, "in layout figure"),
    ({"figure": {"height_ratios": [-1]}, "panels": [{"layers": [{"layer": "variant_lines", "positions": [127e6]}]}]},
     REGION, "panel height ratios must be positive"),
    ({"figure": {"height_ratios": [0]}, "panels": [{"layers": [{"layer": "variant_lines", "positions": [127e6]}]}]},
     REGION, "panel height ratios must be positive"),
])
def test_plot_panels_bad_kind_inputs_and_ratios(layout, region, match):
    with pytest.raises(UsageError, match=match):
        gl.plot_panels(layout, region=region, verbose=False)


def test_build_stack_pip_needs_pipcs():
    from gwaslab_agent.viz.panels.kinds import StackContext, build_stack

    with pytest.raises(UsageError, match="panel kind 'pip' needs pipcs"):
        build_stack([{"kind": "pip"}], StackContext(style=resolve_style(), region=(7, 1, 1000)))


def _bar_mm(fig, ax, cax):
    """Length and thickness (mm) of the colour bar ``cax`` drawn on ``ax``."""
    w, h = fig.get_size_inches() * MM
    box = cax.get_position()
    return box.width * w, box.height * h


def test_panel_colour_bars_follow_colorbar_keys(demo):
    """Arc-score, LD-triangle and contact-map bars take colorbar.length / thickness (mm),
    the length capped by the room in the panel; colorbar.position none hides them."""
    r2 = np.clip(np.eye(12) + 0.3, 0, 1)
    pos = np.arange(12) * 100 + 1000
    plots = {
        "arc_score": (lambda o: gl.plot_arc(demo["bedpe"], region=REGION, score_col="score", style_overrides=o,
                                            verbose=False), 0.6),
        "r2": (lambda o: gl.plot_ld_block(r2, pos, region="7:900-2300", style_overrides=o), 0.36),
        "contact": (lambda o: gl.plot_panels({"panels": [{"layers": [{"layer": "contact_map", "data": "hic"}]}]},
                                             region=REGION, data={"hic": demo["ag_contact"]}, style_overrides=o,
                                             verbose=False), 0.36),
    }
    for name, (draw, cap) in plots.items():
        for length, thickness in ((10, 1.0), (14, 2.5)):
            fig = draw({"colorbar.length": length, "colorbar.thickness": thickness})
            cax = find_keys(fig)[name]
            ax = next(a for a in fig.axes if cax in a.child_axes)
            assert _bar_mm(fig, ax, cax) == pytest.approx((length, thickness), abs=1e-6), name
            assert cax.get_position().x1 <= ax.get_position().x1 + 1e-9
        fig = draw({"colorbar.length": 500})  # longer than the room: capped
        cax = find_keys(fig)[name]
        ax = next(a for a in fig.axes if cax in a.child_axes)
        assert cax.get_position().width == pytest.approx(cap * ax.get_position().width), name
        fig = draw({"colorbar.position": "none"})
        assert name not in find_keys(fig) and not any(a.child_axes for a in fig.axes), name


def test_plot_panels_needs_region():
    with pytest.raises(UsageError, match="region"):
        gl.plot_panels({"panels": [{"layers": [{"layer": "variant_lines"}]}]}, verbose=False)


def test_plot_panels_unknown_style_key():
    with pytest.raises(UsageError, match="tracks.colour"):
        gl.plot_panels({"panels": [{"layers": [{"layer": "variant_lines"}]}]}, region=REGION,
                       style_overrides={"tracks.colour": "red"}, verbose=False)


# --------------------------------------------------------------------------- LD block

@pytest.mark.parametrize("width,mm", [("single", 89), ("double", 183)])
def test_sumstats_plot_ld_block(demo, width, mm, tmp_path):
    s = gl.Sumstats(demo["sumstats"], verbose=False)
    before = s.data.copy()
    hl = demo["sumstats"]["SNPID"].iloc[3]
    out = tmp_path / "ld.svg"
    fig = s.plot_ld_block(region=REGION, vcf_path=demo["vcf"], highlight=[hl], out=out,
                          style_overrides={"figure.width": width}, verbose=False)
    pd.testing.assert_frame_equal(s.data, before)  # plots never modify data
    assert out.exists() and fig.get_figwidth() * MM == pytest.approx(mm)
    ax = fig.axes[0]
    style = resolve_style()
    assert ax.xaxis.get_ticks_position() == "top"
    connectors = ax.collections[-1]
    assert same_color(connectors.get_colors()[-1], style["ld_block.highlight_color"])
    assert ax.child_axes  # r2 colour bar
    for t in ax.get_xticklabels():
        assert t.get_fontsize() == style["font.size"]


def test_sumstats_plot_ld_block_needs_alleles(demo):
    s = gl.Sumstats(demo["sumstats"].drop(columns=["EA"]), verbose=False)
    with pytest.raises(InputError):
        s.plot_ld_block(region=REGION, vcf_path=demo["vcf"], verbose=False)


def test_gl_plot_ld_block_from_matrix(tmp_path):
    n = 6
    r2 = np.full((n, n), 0.5)
    np.fill_diagonal(r2, 1.0)
    fig = gl.plot_ld_block(r2, np.arange(n) * 100 + 1000, highlight=[1200], out=tmp_path / "m.png")
    assert (tmp_path / "m.png").exists()
    assert fig.axes[0].xaxis.label.get_text() == "Position (Mb)"
    fig = gl.plot_ld_block(r2, np.arange(n) * 100 + 1000, region="2:900-1600")
    assert fig.axes[0].get_xlim() == (900, 1600)


# --------------------------------------------------------------------------- phenogram

def _loci():
    return pd.DataFrame({
        "CHR": [1, 1, 3, 7, 23], "POS": [1_000_000, 1_200_000, 50_000_000, 100_000_000, 20_000_000],
        "P": [1e-10, 1e-9, 1e-12, 1e-8, 1e-15], "MLOG10P": [10.0, 9.0, 12.0, 8.0, 15.0],
        "GENENAME": ["A", "B", "C", "D", "X1"], "TRAIT": ["t1", "t2", "t1", "t2", "t1"],
        "EA": "A", "NEA": "G"})


@pytest.mark.parametrize("width,mm", [("single", 89), ("double", 183)])
def test_plot_phenogram_marks_and_fonts(width, mm, tmp_path):
    s = gl.Sumstats(_loci(), build="19", verbose=False)
    out = tmp_path / "p.pdf"
    fig = s.plot_phenogram(extract_leads=False, anno="GENENAME", group="TRAIT", out=out,
                           style_overrides={"figure.width": width}, verbose=False)
    style = resolve_style(overrides={"figure.width": width})
    assert out.exists() and fig.get_figwidth() * MM == pytest.approx(mm)
    assert len(fig.axes) >= 2  # 22 autosomes, at most 12 per row
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert {"A", "B", "C", "D"} <= set(texts) and "X1" not in texts  # X not drawn by default
    assert [str(i) for i in range(1, 23)] == [t for t in texts if t.isdigit()]
    labels = [t for ax in fig.axes for t in ax.texts if t.get_text() == "A"]
    assert labels[0].get_fontsize() == style["phenogram.fontsize"]
    legend = find_keys(fig)["group"]
    assert [t.get_text() for t in legend.get_texts()] == ["t1", "t2"]
    pal, shapes = style["phenogram.colors"], style["phenogram.markers"]
    assert same_color(legend.legend_handles[1].get_markerfacecolor(), pal[1])
    assert legend.legend_handles[1].get_marker() == shapes[1]


def test_plot_phenogram_extracts_leads_from_p_alone():
    # was "needs column(s) MLOG10P" although get_lead works from P (overnight test, 7 of 10 rounds)
    s = gl.Sumstats(_loci().drop(columns=["MLOG10P", "TRAIT"]), build="19", verbose=False)  # TRAIT splits loci
    s.plot_phenogram(verbose=False)
    marked = [str(r["message"]) for r in s.log.records if "Variants to mark" in str(r["message"])]
    assert marked[-1].endswith(": 4")  # chr1 1.0 and 1.2 Mb are one locus within 500 kb
    assert len(s.get_lead(verbose=False)) == 4


def test_plot_phenogram_shape_and_color_columns():
    loci = _loci().assign(SOURCE=["gwas", "gwas", "exome", "exome", "gwas"])
    style = resolve_style()
    fig = gl.Sumstats(loci, build="19", verbose=False).plot_phenogram(
        extract_leads=False, anno="GENENAME", shape="TRAIT", color="SOURCE", verbose=False)
    keys = find_keys(fig)
    color_row, shape_row = keys["color"], keys["shape"]
    assert color_row.get_title().get_text() == "Color" and shape_row.get_title().get_text() == "Shape"
    assert [t.get_text() for t in color_row.get_texts()] == ["gwas", "exome"]
    assert [t.get_text() for t in shape_row.get_texts()] == ["t1", "t2"]
    fig.canvas.draw()
    s, c = shape_row.get_window_extent(), color_row.get_window_extent()
    assert c.x0 >= s.x1 or s.y0 >= c.y1 - 1  # side by side, or stacked: never overlapping
    pal, shapes = style["phenogram.colors"], style["phenogram.markers"]
    assert same_color(color_row.legend_handles[1].get_markerfacecolor(), pal[1])
    assert shape_row.legend_handles[1].get_marker() == shapes[1]
    assert same_color(shape_row.legend_handles[1].get_markerfacecolor(), style["phenogram.legend_color"])
    # chr1: A (t1, gwas) and B (t2, gwas) -> one marker per (shape, colour) pair; C on chr3 is (t1, exome)
    marks = [c for ax in fig.axes for c in ax.collections if c.get_offsets().shape[0] and hasattr(c, "get_sizes")
             and len(c.get_sizes())]
    faces = {to_hex(c.get_facecolors()[0]) for c in marks}
    assert {to_hex(pal[0]), to_hex(pal[1])} <= faces
    assert all(c.get_linewidths()[0] == pytest.approx(style["phenogram.marker_edgewidth"]) for c in marks)
    label = next(t for ax in fig.axes for t in ax.texts if t.get_text() == "A")
    assert label.get_path_effects()  # white halo
    with pytest.raises(UsageError, match="group_col"):
        gl.Sumstats(loci, build="19", verbose=False).plot_phenogram(extract_leads=False, group="TRAIT",
                                                                    color="SOURCE", verbose=False)


def test_plot_phenogram_ancestry_subtype_svg(tmp_path):
    loci = pd.DataFrame([
        (2, 630_000, "Locus A", "AFR", "Subtype 1"),
        (2, 630_000, "Locus A", "EAS", "Subtype 1"),
        (2, 630_000, "Locus A", "EAS", "Subtype 2"),
        (2, 630_000, "Locus A", "EAS", "Subtype 2"),
        (23, 78_000_000, "Locus X", "EUR", "Subtype 3"),
    ], columns=["CHR", "POS", "label", "ancestry", "subtype"])
    study = gl.Sumstats(loci, fmt="gwaslab", build="19", other=["label", "ancestry", "subtype"], verbose=False)
    out = tmp_path / "phenogram.svg"
    fig = study.plot_phenogram(
        extract_leads=False, anno="label", color="ancestry", shape="subtype",
        include_sex_chr=True, only_annotated_chr=True,
        style_overrides={"figure.width": "double", "phenogram.halo_width": 0}, out=out, verbose=False,
    )
    keys = find_keys(fig)
    assert [t.get_text() for t in keys["color"].get_texts()] == ["AFR", "EAS", "EUR"]
    assert [t.get_text() for t in keys["shape"].get_texts()] == ["Subtype 1", "Subtype 2", "Subtype 3"]
    ax = fig.axes[0]
    locus = next(t for t in ax.texts if t.get_text() == "Locus A")
    marker_positions = [c.get_offsets() for c in ax.collections if hasattr(c, "get_sizes") and len(c.get_sizes())]
    at_locus = sum(np.isclose(offsets[:, 1], locus.get_position()[1]).sum() for offsets in marker_positions)
    assert at_locus == 3
    svg = ElementTree.parse(out)
    labels = [t.text for t in svg.findall(".//svg:text", SVG)]
    assert labels.count("Locus A") == 1
    assert {"Shape", "Color", "X", "Locus X"} <= set(labels)
    assert svg.findall(".//svg:path", SVG)


def test_plot_phenogram_leads_sex_chr_only_annotated():
    s = gl.Sumstats(_loci().drop(columns="TRAIT"), build="38", verbose=False)  # one trait: A and B clump
    fig = s.plot_phenogram(sig_level=5e-9, include_sex_chr=True, only_annotated_chr=True, anno="GENENAME",
                           verbose=False)
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert [t for t in texts if t.isdigit() or t == "X"] == ["1", "3", "X"]  # 7 is below sig_level
    assert "B" not in texts  # within 500 kb of A: not a lead


def test_plot_phenogram_errors(tmp_path):
    s = gl.Sumstats(_loci().drop(columns=["MLOG10P", "P"]), build="19", verbose=False)
    with pytest.raises(InputError, match="MLOG10P"):
        s.plot_phenogram(verbose=False)
    with pytest.raises(InputError, match="annotate_genes"):
        gl.Sumstats(_loci().drop(columns=["GENENAME"]), verbose=False).plot_phenogram(anno="GENENAME", verbose=False)
    bad = tmp_path / "cyto.txt"
    bad.write_text("chr1\t0\t100\n")
    with pytest.raises(ValueError, match="5 columns"):
        gl.Sumstats(_loci(), verbose=False).plot_phenogram(cytoband_path=bad, verbose=False)


# --------------------------------------------------------------------------- kinds: alphagenome, layer kinds

def _ag_meta(n):
    return pd.DataFrame({"name": [f"UBERON:000{i} RNA_SEQ" for i in range(n)], "strand": ["+"] * n,
                         "biosample_name": [f"tissue{i}" for i in range(n)],
                         "ontology_curie": [f"UBERON:000{i}" for i in range(n)]})


def test_alphagenome_kind_overlay_difference_and_tracks():
    from gwaslab_agent.viz.panels.alphagenome import DIFFERENCE
    from gwaslab_agent.viz.prepare.bundles import OverlayBundle, TrackBundle

    start, end = 126253550, 128253550
    reg = (7, start, end)
    base = np.c_[np.linspace(0, 1, 200), np.linspace(1, 0, 200)]
    ref, alt = TrackBundle(base, _ag_meta(2), 10_000, reg), TrackBundle(base * 2, _ag_meta(2), 10_000, reg)
    ov = OverlayBundle({"REF": ref, "ALT": alt}, reg, variant_pos=127_000_000)
    fig = gl.plot_panels({"panels": [{"kind": "alphagenome", "data": "ov"}]}, region=REGION, data={"ov": ov},
                         verbose=False)
    assert len(fig.axes) == 4  # two tracks, each with an ALT - REF panel
    top, diff = fig.axes[0], fig.axes[1]
    assert top.get_ylabel() == "tissue0\nUBERON:0000\nRNA_SEQ" and top.yaxis.label.get_rotation() == 0
    assert diff.get_ylabel().endswith(DIFFERENCE)
    assert len(top.get_lines()) == 3 and [a.get_gid() for a in top.artists] == ["gl-key:series"]  # REF, ALT, line
    y = diff.get_lines()[0].get_ydata()
    assert np.allclose(y, np.interp(diff.get_lines()[0].get_xdata(), *_xy(ref, 0)))  # ALT - REF = REF here
    assert any(np.allclose(l.get_xdata(), 127_000_000) for l in diff.get_lines()[1:])
    fig = gl.plot_panels({"panels": [{"kind": "alphagenome", "data": "ov", "tracks": [1], "difference": False}]},
                         region=REGION, data={"ov": ov}, verbose=False)
    assert len(fig.axes) == 1 and fig.axes[0].get_ylabel().startswith("tissue1")
    with pytest.raises(UsageError, match="out of range"):
        gl.plot_panels({"panels": [{"kind": "alphagenome", "data": "ov", "tracks": [5]}]}, region=REGION,
                       data={"ov": ov}, verbose=False)
    with pytest.raises(UsageError, match="needs a region"):
        gl.plot_panels({"panels": [{"kind": "alphagenome", "data": "ov"}]}, data={"ov": ov}, verbose=False)


def _xy(bundle, i):
    from gwaslab_agent.viz.prepare.tracks import bundle_signal

    s = bundle_signal(bundle, i)
    return s["x"].to_numpy(), s["value"].to_numpy()


def test_alphagenome_kind_contact_and_junctions(demo):
    from gwaslab_agent.viz.prepare.bundles import JunctionBundle

    start = 126253550
    j = pd.DataFrame({"donor": [start + 1e5, start + 3e5], "acceptor": [start + 2e5, start + 6e5],
                      "strand": ["+", "-"], "value": [5.0, 3.0]})
    jb = JunctionBundle(j, np.zeros(1), pd.DataFrame({"name": ["junctions"]}), (7, start, 128253550))
    fig = gl.plot_panels({"panels": [{"kind": "alphagenome", "data": "hic"}, {"kind": "alphagenome", "data": "jb"}]},
                         region=REGION, data={"hic": demo["ag_contact"], "jb": jb}, verbose=False)
    contact, plus, minus = fig.axes[:3]
    heights = [a.get_position().height for a in (contact, plus, minus)]
    assert heights[0] == pytest.approx(3 * heights[1], rel=0.01)  # the triangle is 3 units high
    assert plus.get_ylabel().endswith("(+)") and minus.get_ylabel().endswith("(-)")


def test_layer_names_are_kinds(demo):
    from gwaslab_agent.api.panels import list_panel_kinds

    kinds = list_panel_kinds()
    assert {"alphagenome", "ld_block", "feature_track", "signal_track", "regional"} <= set(kinds)
    layout = {"region": REGION, "panels": [
        {"kind": "feature_track", "file": demo["gtf"], "title": "Genes"},
        {"kind": "ld_block", "vcf": demo["vcf"]}]}
    fig = gl.plot_panels(layout, data={"sumstats": gl.Sumstats(demo["sumstats"], verbose=False)}, verbose=False)
    genes, ld = fig.axes[:2]
    assert genes.get_ylabel() == "Genes"
    assert ld.get_position().height == pytest.approx(3 * genes.get_position().height, rel=0.01)
    with pytest.raises(UsageError):
        gl.plot_panels({"region": REGION, "panels": [{"kind": "feature_track", "colour": 1}]}, verbose=False)


def test_thin_ld_block_keeps_highlight_and_order():
    from gwaslab_agent.viz.prepare.ld_block import LDBlock, thin_ld_block

    n = 10
    r2 = np.arange(n * n, dtype=float).reshape(n, n)
    hl = np.zeros(n, dtype=bool)
    hl[4] = True
    block = LDBlock(r2=r2, pos=np.arange(n) * 100.0, xspan=(0, 1000), highlight=hl, ids=[f"v{i}" for i in range(n)])
    assert thin_ld_block(block, None) is block and thin_ld_block(block, 10) is block
    thin = thin_ld_block(block, 4)
    assert thin.ids == ["v0", "v3", "v4", "v6", "v9"]  # 0, 3, 6, 9 evenly spaced + highlighted v4
    assert list(thin.highlight) == [False, False, True, False, False]
    keep = [0, 3, 4, 6, 9]
    np.testing.assert_array_equal(thin.r2, r2[np.ix_(keep, keep)])
    assert thin.xspan == block.xspan


def test_ld_block_values_labels_and_cap():
    r2 = np.array([[1.0, 0.25, np.nan], [0.25, 1.0, 0.5], [np.nan, 0.5, 1.0]])
    pos = [100, 400, 900]
    fig = gl.plot_ld_block(r2, pos, region="7:0-1000", highlight=None,
                           style_overrides={"ld_block.cell_values": True, "ld_block.labels": "all"})
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert {"1", ".25", ".50"} <= set(texts) and "nan" not in texts
    capped = gl.plot_ld_block(np.eye(30), list(range(0, 3000, 100)), region="7:0-3000",
                              style_overrides={"ld_block.max_variants": 5})
    mesh = [c for c in capped.axes[0].collections if c.__class__.__name__ == "QuadMesh"][0]
    assert mesh.get_array().shape == (5, 5)


def test_chromatin_legend_and_heading(demo):
    layout = _layout(demo)
    layout["panels"][0]["heading"] = "Gene models"
    fig = gl.plot_panels(layout, data={"sumstats": gl.Sumstats(demo["sumstats"], verbose=False)}, verbose=False)
    assert fig.axes[0].get_title(loc="left") == "Gene models"
    assert fig.axes[0].get_ylabel() == "Genes"
    keys = find_keys(fig)
    assert "chromatin" in keys
    names = resolve_style()["chromatin.state_names"]
    assert {t.get_text() for t in keys["chromatin"].get_texts()} <= set(names)
