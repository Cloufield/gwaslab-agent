"""gwaslab.viz.themes + viz.layout: style schema, themes, rc_context, figure size, saving (§8 step 8b.1)."""

import re

import matplotlib
import matplotlib.pyplot as plt
import pytest

from gwaslab.common.errors import UsageError
from gwaslab.viz.layout.figure import figure_size, make_figure, width_mm
from gwaslab.viz.layout.panel import Panel, plot_panel_layout
from gwaslab.viz.layout.save import save_figure
from gwaslab.viz.themes import (
    list_themes,
    resolve_style,
    size_keys,
    style_context,
    style_keys,
    style_schema,
)


def test_academic_sets_every_schema_key():
    style = resolve_style()
    assert set(style) == set(style_schema())
    assert style["font.size"] == 7 and style["save.dpi"] == 600
    assert style["save.pdf_fonttype"] == 42 and style["save.svg_fonttype"] == "none"
    assert len(style["ld.colors"]) == 5 and len(style["chromosome.colors"]) == 2
    # Okabe-Ito
    assert {c.upper() for c in style["palette"]} == {
        "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"}


def test_section():
    sec = resolve_style().section("scatter")
    assert sec == {"size": 3, "marker": "o", "alpha": 1.0, "edgewidth": 0, "rasterized": True}
    assert "scatter.size" in style_keys("scatter")


def test_overrides_dotted_and_nested():
    s = resolve_style("academic", {"scatter.size": 4, "labels": {"fontsize": 8}, "figure.width": 100})
    assert s["scatter.size"] == 4 and s["labels.fontsize"] == 8 and s["figure.width"] == 100
    assert resolve_style()["scatter.size"] == 3  # base not mutated


def test_unknown_key_names_closest():
    with pytest.raises(UsageError) as e:
        resolve_style(overrides={"scatter.sise": 4})
    assert "scatter.sise" in str(e.value) and "scatter.size" in str(e.value)
    with pytest.raises(UsageError) as e:
        resolve_style(overrides={"scatterr": {"size": 4}})
    assert "scatterr.size" in str(e.value)


@pytest.mark.parametrize("key,value", [
    ("scatter.size", "big"), ("scatter.size", True), ("save.dpi", 300.5), ("axes.grid", "no"),
    ("figure.width", "triple"), ("figure.width", -5), ("ld.colors", ["#000000"] * 4),
    ("thresholds.color", "notacolour"), ("save.format", "bmp"), ("scatter.alpha", 2),
    ("font.size", None),
])
def test_wrong_type_raises(key, value):
    with pytest.raises(UsageError) as e:
        resolve_style(overrides={key: value})
    assert key in str(e.value)


def test_nullable_and_tuple_lists():
    s = resolve_style(overrides={"figure.height": None, "ld.bins": (0.1, 0.3, 0.5, 0.7, 1.0)})
    assert s["figure.height"] is None and s["ld.bins"] == [0.1, 0.3, 0.5, 0.7, 1.0]


def test_presentation_overrides_only_sizes():
    acad, pres = resolve_style("academic"), resolve_style("presentation")
    changed = {k for k in acad if acad[k] != pres[k]}
    assert changed and changed <= set(size_keys())
    assert pres["font.size"] > acad["font.size"] and pres["palette"] == acad["palette"]


def test_unknown_theme_and_list_themes():
    names = [t["name"] for t in list_themes()]
    assert names[0] == "academic" and "presentation" in names and "style_schema" not in names
    with pytest.raises(UsageError) as e:
        resolve_style("acadmic")
    assert "academic" in str(e.value)


def test_theme_file(tmp_path):
    f = tmp_path / "mine.yaml"
    f.write_text("theme: {description: test}\nscatter: {size: 9}\npalette: ['#000000']\n")
    s = resolve_style(str(f))
    assert s["scatter.size"] == 9 and s["palette"] == ["#000000"] and s["font.size"] == 7
    f.write_text("scatter: {sizee: 9}\n")
    with pytest.raises(UsageError):
        resolve_style(str(f))


def test_rc_context_does_not_leak():
    before = dict(matplotlib.rcParams)
    with style_context("presentation", {"font.size": 13}) as style:
        assert matplotlib.rcParams["font.size"] == 13
        assert matplotlib.rcParams["axes.spines.top"] is False
        assert matplotlib.rcParams["pdf.fonttype"] == 42
        assert style["font.size"] == 13
    after = dict(matplotlib.rcParams)
    assert {k for k in before if before[k] != after[k]} == set()


def test_figure_size_mm():
    assert width_mm("single") == 89 and width_mm("onehalf") == 120 and width_mm("double") == 183
    w, h = figure_size(resolve_style(), aspect=0.5)
    assert w == pytest.approx(89 / 25.4) and h == pytest.approx(44.5 / 25.4)
    w, h = figure_size(resolve_style(overrides={"figure.aspect": 1.0}), aspect=0.5)
    assert h == pytest.approx(w)
    w, h = figure_size(resolve_style(overrides={"figure.width": "double", "figure.height": 50}))
    assert (w, h) == (pytest.approx(183 / 25.4), pytest.approx(50 / 25.4))


def test_make_figure_grid_and_no_pyplot_state():
    n_before = len(plt.get_fignums())
    with style_context() as style:
        fig, axes = make_figure(style, height_ratios=[3, 1, 1], sharex=True)
    assert len(axes) == 3 and len(plt.get_fignums()) == n_before
    assert not axes[0].spines["top"].get_visible() and axes[0].spines["left"].get_visible()
    assert axes[1].get_shared_x_axes().joined(axes[0], axes[1])
    with pytest.raises(UsageError):
        make_figure(style, nrows=2, height_ratios=[1])


def test_panel_layout_calls_layers_with_section():
    calls = []

    def layer(ax, data, style_section, **content):
        calls.append((data, style_section, content))
        ax.plot([0, 1], [0, 1])

    with style_context() as style:
        p1 = Panel(xdomain=(0, 10), height_ratio=2).add(layer, data="d1", section="scatter", label="x")
        p2 = Panel().add(layer, data="d2", section="genes")
        fig, axes = plot_panel_layout([p1, p2], style)
    assert axes[0].get_xlim() == (0, 10)
    assert calls[0] == ("d1", style.section("scatter"), {"label": "x"})
    assert calls[1][1]["fontstyle"] == "italic"


def test_save_figure_vector_and_raster(tmp_path):
    with style_context() as style:
        fig, (ax,) = make_figure(style, aspect=0.5)
        ax.set_xlabel("Chromosome")
    svg = save_figure(fig, tmp_path / "a.svg", style)
    assert "<text" in svg.read_text() or "Chromosome" in svg.read_text()  # text stays text
    pdf = save_figure(fig, tmp_path / "a.pdf", style)
    assert b"/FontFile2" in pdf.read_bytes() or b"TrueType" in pdf.read_bytes()
    png = save_figure(fig, tmp_path / "a.png", resolve_style(overrides={"save.bbox": "standard"}))
    data = png.read_bytes()
    width = int.from_bytes(data[16:20], "big")
    assert width == pytest.approx(89 / 25.4 * 600, abs=2)
    with pytest.raises(UsageError):
        save_figure(fig, tmp_path / "a.xyz", style)


def test_no_visual_literals_in_new_layout_modules():
    """Rule: layout/, layers/ and prepare/ hold no colour or font-size literals (themes only)."""
    import pathlib

    import gwaslab.viz as viz

    root = pathlib.Path(viz.__file__).parent
    hexcol = re.compile(r"['\"]#[0-9A-Fa-f]{6}['\"]")
    fontsize = re.compile(r"fontsize\s*=\s*\d")
    for sub in ("layout", "layers", "prepare"):
        for f in (root / sub).glob("*.py"):
            text = f.read_text()
            assert not hexcol.search(text), f
            assert not fontsize.search(text), f


def test_save_figure_outside_style_context_keeps_theme_font(tmp_path):
    import re

    import matplotlib

    matplotlib.use("Agg")
    from gwaslab.viz.layout.figure import make_figure
    from gwaslab.viz.layout.save import save_figure
    from gwaslab.viz.themes import style_context

    with style_context("academic") as st:
        fig, axes = make_figure(st)
        axes[0].set_xlabel("position")
    out = save_figure(fig, tmp_path / "f.svg")  # style=None -> academic; outside the context
    # svg.fonttype none: text keeps "font: <size> '<first family>', ..." per element
    first = set(re.findall(r"font: [\d.]+px '([^']+)'", out.read_text()))
    assert first == {"Arial"}, first
