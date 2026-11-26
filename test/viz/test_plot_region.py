"""plot_region (§8 step 8b.2): layers ld/genes/recombination on artists, plot and op smoke renders."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex
from matplotlib.markers import MarkerStyle

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io.formats.regional import RegionGenotypes
from gwaslab_agent.viz.layers import get_layer, list_layers
from gwaslab_agent.viz.layers.genes import genes as genes_layer
from gwaslab_agent.viz.layers.ld import bin_labels, ld, ld_legend, lead_labels
from gwaslab_agent.viz.layers.recombination import recombination
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.panels.regional import region_labels
from gwaslab_agent.viz.plots.region import plot_region, region_style_section
from gwaslab_agent.viz.prepare.region import stack_genes
from gwaslab_agent.viz.themes import resolve_style, style_context

from test_prepare_region import write_vcf


def _legend_texts(ax):
    """Text of every legend on ``ax`` (the r² key is two legends: bins, then NA and lead)."""
    from matplotlib.legend import Legend

    return [t.get_text() for leg in ax.findobj(Legend) for t in leg.get_texts()]

def _key_texts(ax):
    """Text of the r² key: the legends (``ld.legend: markers``) or the lead bars (``bars``)."""
    return _legend_texts(ax) + [t.get_text().strip() for cax in ax.child_axes for t in cax.texts]


ROOT = Path(__file__).resolve().parents[2]
GTF = ROOT / "test" / "fixtures" / "data" / "demo_panel.gtf"


def _hex(c):
    return to_hex(c, keep_alpha=False).lower()


def _window():
    return pd.DataFrame({
        "SNPID": ["v1", "v2", "v3", "v4", "v5"],
        "POS": [100, 200, 300, 400, 500],
        "MLOG10P": [1.0, 3.0, 9.0, 4.0, 2.0],
        "R2": [0.1, 0.5, 1.0, 0.9, np.nan],
        "LEAD": [False, False, True, False, False],
        "HIGHLIGHT": [False, True, False, False, False],
        "LABEL": [False, True, True, False, False],
    })


def test_layers_registered():
    assert {"ld", "ld_legend", "lead_labels", "genes", "recombination"} <= set(list_layers())
    assert get_layer("ld") is ld


def test_ld_layer_colours_from_style():
    style = resolve_style()
    with style_context(style):
        fig, (ax,) = make_figure(style)
        ld(ax, _window(), region_style_section(style))
    missing, points, highlighted, lead = ax.collections
    marker = MarkerStyle("X")
    np.testing.assert_array_equal(missing.get_paths()[0].vertices,
                                  marker.get_path().transformed(marker.get_transform()).vertices)
    assert missing.get_offsets().tolist() == [[500, 2.0]]
    assert _hex(missing.get_facecolors()[0]) == _hex(style["ld.missing_color"])
    colors = [_hex(c) for c in points.get_facecolors()]
    assert colors == [_hex(style["ld.colors"][i]) for i in (0, 2, 4)]
    assert points.get_sizes()[0] == pytest.approx(style["scatter.size"] ** 2)
    assert _hex(highlighted.get_facecolors()[0]) == _hex(style["highlight.colors"][0])
    assert highlighted.get_offsets().tolist() == [[200, 3.0]]
    assert _hex(lead.get_facecolors()[0]) == _hex(style["highlight.lead_color"])
    assert lead.get_sizes()[0] == pytest.approx(style["highlight.lead_size"] ** 2)
    assert lead.get_offsets().tolist() == [[300, 9.0]]


def test_ld_legend_entries():
    style = resolve_style(overrides={"ld.legend": "markers"})
    with style_context(style):
        fig, (ax,) = make_figure(style)
        ld_legend(ax, None, region_style_section(style))
    from gwaslab_agent.viz.layers.legend import find_keys

    key = find_keys(fig)["r2"]
    texts = [t.get_text() for t in key.get_texts()]
    assert key.get_title().get_text() == "$r^2$" and texts[0] == "0.8–1"
    assert set(texts) >= {"0–0.2", "NA", "Lead"}
    assert key.get_lines()[texts.index("NA")].get_marker() == "X"
    assert key.get_lines()[texts.index("Lead")].get_marker().lower() == "none"
    assert bin_labels([0.2, 0.4, 0.6, 0.8, 1.0])[0] == "0–0.2"


def test_lead_labels_text_and_style():
    style = resolve_style(overrides={"labels.fontsize": 6})
    with style_context(style):
        fig, (ax,) = make_figure(style)
        ax.set_xlim(0, 600)
        ax.set_ylim(0, 12)
        rows = region_labels(_window(), anno="SNPID", max_rows=style["labels.max"])
        lead_labels(ax, rows, style.section("labels"))
    texts = sorted(t.get_text() for t in ax.texts)
    assert texts == ["v2", "v3"]
    assert all(t.get_fontsize() == 6 for t in ax.texts)


def test_genes_layer_artists():
    style = resolve_style()
    genes = pd.DataFrame({"name": ["G1", "G2", "G1"], "feature": ["gene", "gene", "exon"],
                          "start": [100, 150, 110], "end": [200, 300, 130], "strand": ["+", "-", "+"],
                          "biotype": ["protein_coding"] * 3})
    track = stack_genes(genes, window=(0, 400))
    track["HIGHLIGHT"] = [True, False, True]
    with style_context(style):
        fig, (ax,) = make_figure(style)
        genes_layer(ax, track, style.section("genes"), window=(0, 400))
    lines, boxes = ax.collections
    assert len(lines.get_segments()) == 2 and len(boxes.get_paths()) == 1
    assert [_hex(c) for c in lines.get_colors()] == [_hex(style["genes.highlight_color"]), _hex(style["genes.color"])]
    assert lines.get_linewidths()[0] == pytest.approx(style["genes.linewidth"])
    labels = {t.get_text(): t for t in ax.texts}
    assert set(labels) == {"G1 →", "← G2"}
    assert all(t.get_fontstyle() == "italic" and t.get_fontsize() == style["genes.fontsize"] for t in ax.texts)
    assert labels["← G2"].get_position()[1] < labels["G1 →"].get_position()[1]  # second row below


def test_recombination_layer():
    style = resolve_style(overrides={"recombination.ylim": None})  # gwaslab: 0-100
    rr = pd.DataFrame({"POS": [100, 200, 300], "RATE": [1.0, 20.0, 5.0]})
    with style_context(style):
        fig, (ax,) = make_figure(style)
        recombination(ax, rr, style.section("recombination"))
    (line,) = ax.lines
    assert _hex(line.get_color()) == _hex(style["recombination.color"])
    assert line.get_linewidth() == pytest.approx(style["recombination.linewidth"])
    assert ax.get_ylim() == pytest.approx((0, 21.0))
    assert "cM/Mb" in ax.get_ylabel()


# --------------------------------------------------------------------------- plot / op

def _sumstats(n=40, seed=1):
    rng = np.random.default_rng(seed)
    pos = np.linspace(1000, 40000, n).astype(int)
    return pd.DataFrame({
        "SNPID": [f"1:{p}_G_A" for p in pos],
        "CHR": 1, "POS": pos, "EA": "G", "NEA": "A",
        "P": 10 ** -rng.uniform(0, 10, n),
    })


def _genotypes(df, n_samples=30, seed=2):
    rng = np.random.default_rng(seed)
    base = rng.integers(0, 3, n_samples)
    dos = np.array([np.where(rng.random(n_samples) < i / len(df), rng.integers(0, 3, n_samples), base)
                    for i in range(len(df))], dtype=float)
    return RegionGenotypes(pos=df["POS"].to_numpy(), ref=np.array(["A"] * len(df), dtype=object),
                           alt=np.array(["G"] * len(df), dtype=object), dosage=dos)


@pytest.mark.parametrize("width", ["single", "double"])
def test_plot_region_smoke(width):
    df = _sumstats()
    df["MLOG10P"] = -np.log10(df["P"])
    genes = pd.DataFrame({"name": ["G1", "G2"], "feature": ["gene", "gene"], "start": [2000, 20000],
                          "end": [8000, 30000], "strand": ["+", "-"], "biotype": ["protein_coding"] * 2})
    rr = pd.DataFrame({"POS": [1000, 20000, 40000], "RATE": [0.5, 30.0, 2.0]})
    style = resolve_style(overrides={"figure.width": width})
    before = dict(matplotlib.rcParams)
    fig = plot_region(df, region=(1, 1, 41000), lead=[df["SNPID"].iloc[0]], genotypes=_genotypes(df), genes=genes, recombination=rr,
                      anno="SNPID", highlight=[df["SNPID"].iloc[3]], style=style)
    assert dict(matplotlib.rcParams) == before
    assert fig.get_figwidth() == pytest.approx({"single": 89, "double": 183}[width] / 25.4)
    ax, gene_ax, rax = fig.axes
    assert ax.get_xlim() == (1, 41000)
    texts = [t for a in fig.axes for t in a.texts] + [t for leg in ax.findobj(matplotlib.legend.Legend) for t in leg.get_texts()]
    # Text carries the theme's families by name (sans-serif last), so it resolves outside the rc too
    assert {tuple(t.get_fontfamily()) for t in texts} == {(*style["font.family"], "sans-serif")}
    assert {t.get_fontname() for t in texts} <= set(style["font.family"])
    assert ax.yaxis.label.get_size() == style["font.label_size"]
    assert ax.get_yticklabels()[0].get_size() == style["font.size"]
    used = {_hex(c) for c in ax.collections[0].get_facecolors()}
    assert used <= {_hex(c) for c in style["ld.colors"] + [style["ld.missing_color"]]}
    assert len(used) > 1  # several r2 bins
    assert "Mb" in gene_ax.get_xlabel()


@pytest.mark.parametrize("legend", ["colorbar", "bars", "markers"])
def test_r2_key_found_and_hidden_in_every_mode(legend):
    """Every ld.legend mode is the key r2: find_keys finds it; legend.hide and
    legend.position none drop it (no inset bar, no legend, no r² texts)."""
    from matplotlib.legend import Legend

    from gwaslab_agent.viz.layers.legend import find_keys

    df = _sumstats()
    df["MLOG10P"] = -np.log10(df["P"])

    def draw(**extra):
        st = resolve_style(overrides={"ld.legend": legend, **extra})
        return plot_region(df, region=(1, 1, 41000), lead=[df["SNPID"].iloc[0]], genotypes=_genotypes(df),
                           style=st)

    fig = draw()
    (ax,) = fig.axes
    key = find_keys(fig)["r2"]
    if legend == "markers":
        assert isinstance(key, Legend) and not ax.child_axes
    else:
        assert ax.child_axes == [key] and key.get_gid() == "gl-key:r2"
    for extra in ({"legend.hide": ["r2"]}, {"legend.position": "none"}):
        fig = draw(**extra)
        (ax,) = fig.axes
        assert "r2" not in find_keys(fig), extra
        assert not ax.child_axes and not ax.findobj(Legend), extra
        assert not [t for t in ax.texts if t.get_gid() == "gl-key:r2"], extra
    fig = draw(**{"legend.hide": ["maf"]})  # another key's name keeps r2
    assert "r2" in find_keys(fig)


def test_plot_region_no_ld_has_no_legend():
    df = _sumstats()
    df["MLOG10P"] = -np.log10(df["P"])
    fig = plot_region(df, region=(1, 1, 41000))
    (ax,) = fig.axes
    assert ax.get_legend() is None
    assert {_hex(c) for c in ax.collections[0].get_facecolors()} == {_hex(resolve_style()["ld.missing_color"])}


def test_genes_layer_labels_above_in_label_color():
    style = resolve_style(overrides={"genes.label_position": "above", "genes.label_color": "#000000"})
    genes = pd.DataFrame({"name": ["G1"], "feature": ["gene"], "start": [100], "end": [200], "strand": ["+"],
                          "biotype": ["protein_coding"]})
    with style_context(style):
        fig, (ax,) = make_figure(style)
        genes_layer(ax, stack_genes(genes, window=(0, 400)), style.section("genes"), window=(0, 400))
    (text,) = ax.texts
    assert text.get_position()[1] > 0 and text.get_va() == "bottom"
    assert _hex(text.get_color()) == "#000000"


def test_recombination_layer_fixed_ylim():
    style = resolve_style(overrides={"recombination.ylim": [0, 100]})
    rr = pd.DataFrame({"POS": [100, 200], "RATE": [1.0, 20.0]})
    with style_context(style):
        fig, (ax,) = make_figure(style)
        recombination(ax, rr, style.section("recombination"))
    assert ax.get_ylim() == (0, 100)


def test_region_lead_bars_key():
    df = _sumstats()
    df["MLOG10P"] = -np.log10(df["P"])
    lead = df["SNPID"].iloc[0]
    fig = plot_region(df, region=(1, 1, 41000), lead=[lead], genotypes=_genotypes(df),
                      style_overrides={"ld.legend": "bars"})
    (ax,) = fig.axes
    # A single reference uses the full width of the framed bar for r².
    (bars,) = ax.child_axes
    assert bars.get_position().y0 >= ax.get_position().y1
    style = resolve_style()
    cells = {_hex(p.get_facecolor()) for p in bars.patches if p.get_fill()}
    assert {_hex(c) for c in style["ld.colors"]} <= cells
    assert bars.get_xlim()[0] == 0
    assert not any(ln.get_marker() == style["highlight.lead_marker"] for ln in bars.lines)
    assert [t.get_text() for t in bars.get_xticklabels()] == ["0", "0.2", "0.4", "0.6", "0.8", "1"]
    assert bars.xaxis.get_major_ticks()[0].tick1line.get_markersize() > 0  # ticks at the bin edges
    assert [ln for ln in ax.lines if len(set(ln.get_xdata())) == 1]  # lead line
    assert list(ax.collections[0].get_linewidths()) == [style["ld.edgewidth"]]
    # the key names the lead variant; no "no r²" cell when every variant has one
    texts = _key_texts(ax)
    assert lead in texts and "NA" not in texts


@pytest.mark.parametrize("legend,leads", [("bars", None), ("bars", ["v1", "v2"]), ("colorbar", None)])
def test_ld_key_missing_marker(legend, leads):
    style = resolve_style(overrides={"ld.legend": legend})
    with style_context(style):
        fig, (ax,) = make_figure(style)
        ld_legend(ax, None, region_style_section(style), lead_label="v1", leads=leads, show_missing=True)
    (bars,) = ax.child_axes
    assert "NA" in [t.get_text() for t in [*bars.texts, *bars.get_xticklabels()]]
    # the edge values fit side by side at single-column width with the NA cell
    renderer = fig._get_renderer()
    boxes = [t.get_window_extent(renderer) for t in bars.get_xticklabels()]
    assert all(a.x1 < b.x0 for a, b in zip(boxes, boxes[1:]))
    na, = [line for line in bars.lines if line.get_marker() == "X"]
    assert _hex(na.get_markerfacecolor()) == _hex(style["ld.missing_color"])
    if leads is None:
        assert not any(line.get_marker() == style["highlight.lead_marker"] for line in bars.lines)
    else:
        assert set(style["ld.multi_markers"][:len(leads)]) <= {line.get_marker() for line in bars.lines}


def test_plot_region_default_theme():
    df = _sumstats()
    df["MLOG10P"] = -np.log10(df["P"])
    lead_pos = int(df["POS"].iloc[0])
    genes = pd.DataFrame({"name": ["G1"], "feature": ["gene"], "start": [500], "end": [8000], "strand": ["+"],
                          "biotype": ["protein_coding"]})
    rr = pd.DataFrame({"POS": [1000, 40000], "RATE": [0.5, 30.0]})
    style = resolve_style()
    fig = plot_region(df, region=(1, 1, 41000), lead=[df["SNPID"].iloc[0]], genotypes=_genotypes(df), genes=genes,
                      recombination=rr)
    ax, gene_ax, rax = fig.axes
    # r2 colour bar above the panel, right-aligned, instead of the legend row
    assert ax.get_legend() is None
    (cax,) = ax.child_axes
    assert cax.get_gid() == "gl-key:r2"
    assert {t.get_text() for t in ax.texts if t.get_gid() == "gl-key:r2"} == {df["SNPID"].iloc[0], "$r^2$"}
    assert not any(line.get_gid() == "gl-key:r2" for line in ax.lines)
    assert not any(line.get_marker() == style["highlight.lead_marker"] for line in cax.lines)
    assert [t.get_text() for t in cax.get_xticklabels()][:6] == ["0", "0.2", "0.4", "0.6", "0.8", "1"]
    assert [_hex(p.get_facecolor()) for p in cax.patches][:5] == [_hex(c) for c in style["ld.colors"]]
    fig.canvas.draw()
    box, axes_box = cax.get_window_extent(), ax.get_window_extent()
    assert box.y0 > axes_box.y1 and box.x1 == pytest.approx(axes_box.x1, abs=1)
    # outlined markers
    points = ax.collections[0]
    assert {_hex(c) for c in points.get_edgecolors()} == {"#000000"}
    assert points.get_linewidths()[0] == pytest.approx(style["ld.edgewidth"])
    # lead line through the panel and the gene track
    for a in (ax, gene_ax):
        (line,) = [ln for ln in a.lines if list(ln.get_xdata()) == [lead_pos, lead_pos]]
        assert _hex(line.get_color()) == "#ff0000" and line.get_linestyle() == "--"
    assert rax.get_ylim() == (0, 100)
    (gene_name,) = gene_ax.texts
    assert _hex(gene_name.get_color()) == "#000000" and gene_name.get_va() == "bottom"
    assert _hex(gene_ax.collections[0].get_colors()[0]) == "#ff0000"  # gene at the lead


@pytest.fixture
def sumstats():
    import gwaslab_agent as gl

    df = _sumstats()
    return gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)


def test_op_works_from_p(sumstats):
    assert "MLOG10P" not in sumstats.data.columns
    fig = sumstats.plot_region(region="1:1-41000", show_genes=False, show_recombination=False, verbose=False)
    assert fig.axes[0].get_ylim()[1] > 0 and "MLOG10P" not in sumstats.data.columns


def test_op_with_vcf_gtf_and_out(sumstats, tmp_path):
    sumstats.fill_data(cols=["MLOG10P"], verbose=False)
    df = sumstats.data
    rng = np.random.default_rng(3)
    rows = [(int(p), "A", "G", [f"{a}|{b}" for a, b in rng.integers(0, 2, (6, 2))]) for p in df["POS"]]
    vcf = write_vcf(tmp_path / "panel.vcf", rows, n_samples=6)
    before = sumstats.data.copy()
    out = tmp_path / "region.pdf"
    fig = sumstats.plot_region(region="1:1-41000", ld_vcf=vcf, gtf=GTF, show_recombination=False,
                               lead=[df["SNPID"].iloc[5]], style_overrides={"font.size": 12, "ld.missing_color": "#AAAAAA"},
                               out=out, verbose=False)
    assert out.exists() and out.stat().st_size > 0
    pd.testing.assert_frame_equal(sumstats.data, before)  # never modifies data
    ax = fig.axes[0]
    assert len(ax.child_axes) == 1  # the r² colour bar
    lead = ax.collections[-1]
    assert lead.get_offsets().tolist()[0][0] == df["POS"].iloc[5]


def test_op_errors(sumstats):
    sumstats.fill_data(cols=["MLOG10P"], verbose=False)
    with pytest.raises(UsageError):
        sumstats.plot_region(region="1:1-41000", show_genes=False, show_recombination=False,
                             style_overrides={"ld.colour": "#000000"}, verbose=False)
    with pytest.raises(InputError):
        sumstats.plot_region(region="1-41000", verbose=False)
    with pytest.raises(InputError, match="not in the region"):
        sumstats.plot_region(region="1:1-41000", lead=["nope"], show_genes=False, show_recombination=False,
                             verbose=False)
    with pytest.raises(InputError, match="GENENAME"):
        sumstats.plot_region(region="1:1-41000", anno="GENENAME", show_genes=False, verbose=False)


@pytest.mark.reference("test/ref/1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")
def test_read_vcf_region_reference_panel():
    from gwaslab_agent.io.formats.regional import read_vcf_region

    g = read_vcf_region(ROOT / "test/ref/1kg_eas_hg19.chr7_126253550_128253550.vcf.gz",
                        (7, 127000000, 127010000))
    assert len(g) > 0 and g.dosage.shape[0] == len(g)
    assert ((g.pos >= 127000000) & (g.pos <= 127010000)).all()


def test_plot_region_ld_links():
    from matplotlib.collections import LineCollection

    df = _sumstats()
    df["MLOG10P"] = -np.log10(df["P"])
    lead = df["SNPID"].iloc[0]
    kwargs = dict(region=(1, 1, 41000), lead=[lead], genotypes=_genotypes(df))
    off = plot_region(df, **kwargs)
    assert not [c for c in off.axes[0].collections if isinstance(c, LineCollection) and c.get_zorder() == 0]
    on = plot_region(df, **kwargs, style=resolve_style(overrides={"ld.links": True, "ld.link_threshold": 0.0}))
    (links,) = [c for c in on.axes[0].collections if isinstance(c, LineCollection) and c.get_zorder() == 0]
    segs = links.get_segments()
    lead_row = df.loc[df["SNPID"] == lead].iloc[0]
    assert len(segs) > 0
    assert all(tuple(s[0]) == (lead_row["POS"], pytest.approx(lead_row["MLOG10P"])) for s in segs)
