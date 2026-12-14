"""gwaslab_agent.viz.themes + viz.layout: style schema, themes, rc_context, figure size, saving (§8 step 8b.1)."""

import re

import matplotlib
import matplotlib.pyplot as plt
import pytest

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.layout.figure import figure_size, make_figure, width_mm
from gwaslab_agent.viz.coords import RegionCoord
from gwaslab_agent.viz.layout.compose import Stack, compose
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.layout.save import save_figure
from gwaslab_agent.viz.themes import (
    list_themes,
    resolve_style,
    style_context,
    style_keys,
    style_schema,
)


def test_gwaslab_sets_every_schema_key():
    style = resolve_style()
    assert set(style) == set(style_schema())
    assert style["font.size"] == 7 and style["save.dpi"] == 600
    assert style["save.pdf_fonttype"] == 42 and style["save.svg_fonttype"] == "none"
    assert len(style["ld.colors"]) == 5 and len(style["chromosome.colors"]) == 2
    # GWASLab v4 colours: the logo blues on the Manhattan plot, LD colour bar, red lead line
    assert style["chromosome.colors"] == ["#597FBD", "#74BAD3"] and style["palette"][0] == "#597FBD"
    assert style["ld.legend"] == "colorbar" and style["highlight.lead_color"] == "#FF0000"


def test_section():
    sec = resolve_style().section("scatter")
    assert sec == {"size": 3.5, "marker": "o", "alpha": 1.0, "dense_alpha": 0.5, "edgewidth": 0, "rasterized": True,
                   "significant_scale": 1.4, "size_max": 6}
    assert "scatter.size" in style_keys("scatter")


def test_overrides_dotted_and_nested():
    s = resolve_style("gwaslab", {"scatter.size": 4, "labels": {"fontsize": 8}, "figure.width": 100})
    assert s["scatter.size"] == 4 and s["labels.fontsize"] == 8 and s["figure.width"] == 100
    assert resolve_style()["scatter.size"] == 3.5  # base not mutated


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
    ("font.size", None), ("palette", []), ("ld.bins", [0.2, 0.4, 0.3, 0.8, 1.0]),
    ("ld.bins", [0.2, 0.2, 0.6, 0.8, 1.0]), ("axes.ylim", [10, 0]), ("axes.ylim", [5, 5]),
])
def test_wrong_type_raises(key, value):
    with pytest.raises(UsageError) as e:
        resolve_style(overrides={key: value})
    assert key in str(e.value)


@pytest.mark.parametrize("overrides", [["scatter.size", 4], "scatter.size=4", 4])
def test_overrides_not_a_mapping_raise(overrides):
    with pytest.raises(UsageError, match="style_overrides must be a mapping"):
        resolve_style(overrides=overrides)


def test_style_none_is_the_gwaslab_theme_and_where_names_the_source():
    assert resolve_style(None).as_dict() == resolve_style("gwaslab").as_dict()
    assert resolve_style(None, {"scatter.size": 4})["scatter.size"] == 4
    with pytest.raises(UsageError, match="style must be a theme name"):
        resolve_style(3)
    with pytest.raises(UsageError, match="'figure.width' in layout figure"):
        resolve_style(overrides={"figure.width": "huge"}, where="layout figure")


@pytest.mark.parametrize("ratios", [[1, -1], [1, 0], [1, float("nan")], [1, "2"]])
def test_make_figure_rejects_non_positive_ratios(ratios):
    with pytest.raises(UsageError, match="height_ratios must be positive numbers"):
        make_figure(resolve_style(), height_ratios=ratios)
    st = resolve_style()
    with pytest.raises(UsageError, match="panel height ratios must be positive numbers"):
        compose(Stack([Panel(height_ratio=r) for r in ratios], RegionCoord(1, 0, 100)), st)


def test_save_format_overriding_the_extension_warns(tmp_path):
    from gwaslab_agent.common.log import Log

    st = resolve_style(overrides={"save.format": "pdf"})
    with style_context(st):
        fig, _ = make_figure(st)
    log = Log(verbose=False, sink=__import__("io").StringIO())
    out = save_figure(fig, tmp_path / "f.png", st, log=log)
    assert out.read_bytes()[:5] == b"%PDF-"
    assert [r["level"] for r in log.records] == ["warning"]
    assert "save.format 'pdf' overrides the extension of f.png" in log.records[0]["message"]
    log2 = Log(verbose=False, sink=__import__("io").StringIO())
    save_figure(fig, tmp_path / "g.pdf", st, log=log2)  # same format: no warning
    save_figure(fig, tmp_path / "h.png", resolve_style(), log=log2)  # from the extension
    assert log2.records == []


def test_nullable_and_tuple_lists():
    s = resolve_style(overrides={"figure.height": None, "ld.bins": (0.1, 0.3, 0.5, 0.7, 1.0)})
    assert s["figure.height"] is None and s["ld.bins"] == [0.1, 0.3, 0.5, 0.7, 1.0]


def test_unknown_theme_and_list_themes():
    names = [t["name"] for t in list_themes()]
    assert names == ["gwaslab"]
    for gone in ("academic", "presentation", "classic"):
        with pytest.raises(UsageError):
            resolve_style(gone)
    with pytest.raises(UsageError) as e:
        resolve_style("gwaslb")
    assert "gwaslab" in str(e.value)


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
    with style_context("gwaslab", {"font.size": 13}) as style:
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
        p1 = Panel(xdomain=(2, 8), height_ratio=2).add(layer, data="d1", section="scatter", label="x")
        p2 = Panel(ylabel="Genes").add(layer, data="d2", section="genes")
        fig, axes = compose(Stack([p1, p2], RegionCoord(1, 0, 10)), style)
    assert axes[0].get_xlim() == (2, 8)
    assert axes[1].get_ylabel() == "Genes" and axes[1].get_xlabel() == "Chromosome 1 (Mb)"
    assert axes[0].get_xlabel() == ""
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


def test_save_figure_vector_output_is_reproducible(tmp_path):
    """Re-rendering a figure must not churn committed SVG/PDF files (random ids, dates)."""
    files = {}
    for run in ("a", "b"):
        with style_context() as style:
            fig, (ax,) = make_figure(style, aspect=0.5)
            ax.plot([0, 1], [0, 1])
            ax.set_xlabel("Chromosome")
        for ext in ("svg", "pdf"):
            files[run, ext] = save_figure(fig, tmp_path / f"{run}.{ext}", style).read_bytes()
        plt.close(fig)
    assert files["a", "svg"] == files["b", "svg"]
    assert files["a", "pdf"] == files["b", "pdf"]


_VIZ_CODE_DIRS = ("layout", "layers", "plots", "prepare")


def _viz_modules():
    import pathlib

    import gwaslab_agent.viz as viz

    root = pathlib.Path(viz.__file__).parent
    return [f for sub in _VIZ_CODE_DIRS for f in sorted((root / sub).glob("*.py"))]


def test_no_visual_literals_in_viz_code():
    """Enforcement (ARCHITECTURE §3 L3 viz): layout/, layers/, plots/ and prepare/ hold no
    colour, font-size, line-width or marker-size literals; every visual value comes from
    the theme. ``linewidth=0`` (no edge) and the colour ``"none"`` are allowed."""
    from matplotlib import colors as mcolors

    names = set(mcolors.CSS4_COLORS) | {"r", "g", "b", "k", "w", "y", "m", "c"}
    names |= {n.split(":", 1)[1] for n in mcolors.TABLEAU_COLORS}
    hexcol = re.compile(r"['\"]#[0-9A-Fa-f]{3,8}['\"]")
    size_kw = re.compile(r"\b(fontsize|linewidths?|lw|markersize|ms|markeredgewidth|size)\s*=\s*(\d+(\.\d*)?|\.\d+)")
    color_kw = re.compile(r"\b(colors?|c|facecolors?|edgecolors?|markerfacecolor|markeredgecolor|fc|ec)\s*=\s*"
                          r"['\"]([A-Za-z: ]+)['\"]")
    quoted = re.compile(r"['\"]([a-z]+)['\"]")
    bad = []
    for f in _viz_modules():
        for i, line in enumerate(f.read_text().splitlines(), 1):
            code = line.split("#", 1)[0]
            where = f"{f.parent.name}/{f.name}:{i}: {line.strip()}"
            if hexcol.search(code):
                bad.append(where)
            for m in size_kw.finditer(code):
                if float(m.group(2)) != 0:
                    bad.append(where)
            for m in color_kw.finditer(code):
                if m.group(2).lower() not in ("none", "face"):
                    bad.append(where)
            # named colours in lists or palettes, e.g. ["grey", "green"]
            if "[" in code and sum(len(q) > 1 and q in names and q not in {"tan", "linen"} for q in quoted.findall(code)) >= 2:
                bad.append(where)
    assert not bad, "visual literals outside themes/:\n" + "\n".join(bad)


#: Keys of sections composed by a plot from theme keys (``plots.rg_heatmap.heatmap_section``).
_COMPOSED_KEYS = {"text_color"}


def test_style_keys_read_by_viz_code_exist():
    """Every ``style["a.b"]`` and ``.section("x")`` used in layers/, layout/, plots/ is in
    ``style_schema.yaml``; every ``style_section["k"]`` key exists in some section."""
    keys = set(style_keys())
    sections = {k.split(".", 1)[0] for k in keys}
    leaves = {k.split(".", 1)[1] for k in keys if "." in k}
    direct = re.compile(r"\b(?:st|style)\[\"([a-z_.]+)\"\]")
    section = re.compile(r"\.section\(\"([a-z_]+)\"\)")
    in_section = re.compile(r"\b(?:style_section|sc|hl|th|section)\[\"([a-z_]+)\"\]")
    missing = []
    for f in _viz_modules():
        text = f.read_text()
        missing += [f"{f.name}: {k}" for k in direct.findall(text) if k not in keys]
        missing += [f"{f.name}: section {s}" for s in section.findall(text) if s not in sections]
        missing += [f"{f.name}: style_section[{k!r}]" for k in in_section.findall(text)
                    if k not in leaves | sections | _COMPOSED_KEYS]
    assert not missing, missing


def test_save_figure_outside_style_context_keeps_theme_font(tmp_path):
    import re

    import matplotlib

    matplotlib.use("Agg")
    from gwaslab_agent.viz.layout.figure import make_figure
    from gwaslab_agent.viz.layout.save import save_figure
    from gwaslab_agent.viz.themes import style_context

    with style_context("gwaslab") as st:
        fig, axes = make_figure(st)
        axes[0].set_xlabel("position")
    out = save_figure(fig, tmp_path / "f.svg")  # style=None -> gwaslab; outside the context
    # svg.fonttype none: text keeps "font: <size> '<first family>', ..." per element
    first = set(re.findall(r"font: [\d.]+px '([^']+)'", out.read_text()))
    assert first == {"Arial"}, first


def test_theme_font_survives_the_style_context():
    """Text names the theme families (sans-serif last), so a figure drawn after the context
    exits (Jupyter display, fig.savefig) keeps the theme font."""
    st = resolve_style(overrides={"font.family": ["DejaVu Serif"]})
    assert st.rc_params()["font.family"] == ["DejaVu Serif", "sans-serif"]
    with style_context(st):
        fig, (ax,) = make_figure(st)
        ax.set_xticks([0, 1])
    tick = ax.get_xticklabels()[0]
    assert tick.get_fontfamily() == ["DejaVu Serif", "sans-serif"]
    assert matplotlib.rcParams["font.family"] != ["DejaVu Serif", "sans-serif"]  # nothing leaked
    assert tick.get_fontname() == "DejaVu Serif"  # resolved outside the context


#: Style keys read only through a composed name (reason), not as a quoted key or leaf.
_INDIRECT_KEYS = {
    "density.mean_line": "plots/snp_density.py reads dn[f\"{name}_line\"] for name in (mean, median)",
    "density.median_line": "plots/snp_density.py reads dn[f\"{name}_line\"] for name in (mean, median)",
}


def test_every_style_key_is_read_by_gwaslab_code():
    """Reverse of test_style_keys_read_by_viz_code_exist: each schema key is read somewhere
    (quoted as ``"a.b"``, or its leaf ``"b"`` in a module that names its section ``"a"``);
    a dead key in the schema is an option that does nothing."""
    from pathlib import Path

    import gwaslab_agent

    texts = [p.read_text() for p in Path(gwaslab_agent.__file__).parent.rglob("*.py")]

    def quoted(text, word):
        return f'"{word}"' in text or f"'{word}'" in text

    dead = []
    for key in style_keys():
        section, _, leaf = key.rpartition(".")
        if key in _INDIRECT_KEYS or any(quoted(t, key) for t in texts):
            continue
        if section and any(quoted(t, leaf) and (quoted(t, section) or f'"{section}.' in t) for t in texts):
            continue
        dead.append(key)
    assert not dead, f"style keys no code reads: {dead}"
    assert set(_INDIRECT_KEYS) <= set(style_keys())


def test_save_figure_tight_keeps_labels_wider_than_axes(tmp_path):
    """A narrow side panel (QQ, effect side panel) keeps its full x label in the file."""
    from PIL import Image
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    with style_context() as style:
        fig, (ax_wide, ax_narrow) = make_figure(style, ncols=2, width_ratios=(6.0, 1.0), aspect=0.3)
        ax_narrow.set_xlabel("Expected -log10(P) of a long label")
    renderer = FigureCanvasAgg(fig).get_renderer()
    label_right = ax_narrow.xaxis.label.get_window_extent(renderer).x1  # display px at fig.dpi
    out = save_figure(fig, tmp_path / "f.png", style)
    with Image.open(out) as im:
        saved_width_in = im.size[0] / style["save.dpi"]
    left_in = fig.get_tightbbox(renderer).x0
    assert saved_width_in >= label_right / fig.dpi - left_in - 0.01


def test_register_style_section_for_plugin_layers():
    from gwaslab_agent.viz import themes

    try:
        themes.register_style_section("mytrack", {"color": {"type": "color", "doc": "bar colour"},
                                                  "width": {"type": "number", "min": 0, "doc": "bar width"}},
                                      {"color": "#000000", "width": 1.0})
        assert resolve_style().section("mytrack") == {"color": "#000000", "width": 1.0}
        assert resolve_style("gwaslab", {"mytrack.width": 2})["mytrack.width"] == 2
        with pytest.raises(UsageError):
            resolve_style(overrides={"mytrack.width": "wide"})
        with pytest.raises(UsageError):
            themes.register_style_section("scatter", {}, {})
        with pytest.raises(UsageError):
            themes.register_style_section("other", {"a": {"type": "number"}}, {})
    finally:
        for k in [k for k in themes._EXTRA_SCHEMA if k.startswith("mytrack.")]:
            themes._EXTRA_SCHEMA.pop(k)
            themes._EXTRA_DEFAULTS.pop(k)
        themes._base_values.cache_clear()
    assert "mytrack.color" not in themes.style_schema()


def test_genome_wide_defaults_unless_set():
    from gwaslab_agent.viz.themes import GENOME_WIDE_SIZES, genome_wide
    st = genome_wide(resolve_style("gwaslab"))
    assert st["figure.width"] == "double"
    assert st["scatter.size"] == GENOME_WIDE_SIZES["scatter.size"]
    assert st["highlight.size"] == GENOME_WIDE_SIZES["highlight.size"]
    st = genome_wide(resolve_style("gwaslab", {"scatter.size": 3, "figure.width": "single"}))
    assert st["scatter.size"] == 3 and st["figure.width"] == "single"
    assert st["highlight.size"] == GENOME_WIDE_SIZES["highlight.size"]
