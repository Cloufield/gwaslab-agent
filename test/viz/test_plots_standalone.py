"""One smoke render per standalone plot op (§8 step 8b.2 group C) at single and double width.

Checks the figure width, that every text uses the theme's font family and one of its font
sizes, and that the theme's palette (or diverging scale) is what gets drawn.
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from matplotlib.collections import Collection
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_hex
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text

import gwaslab_agent as gl
from gwaslab_agent.viz.layout.figure import width_mm
from gwaslab_agent.viz.layers.heatmap import diverging_cmap
from gwaslab_agent.viz.themes import resolve_style


def _sumstats(seed=1, n=400, drop_top=False):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({
        "SNPID": [f"{(i % 22) + 1}:{1_000_000 + i * 1000}_A_G" for i in range(n)],
        "CHR": [(i % 22) + 1 for i in range(n)],
        "POS": [1_000_000 + i * 1000 for i in range(n)],
        "EA": "A", "NEA": "G",
        "EAF": rng.uniform(0.01, 0.99, n),
        "BETA": rng.normal(0, 0.2, n),
        "SE": rng.uniform(0.01, 0.05, n),
        "N": 10000,
    })
    df["P"] = np.clip(rng.uniform(0, 1, n) ** 8, 1e-300, 1)
    df["MLOG10P"] = -np.log10(df["P"])
    df["DAF"] = rng.normal(0, 0.1, n)
    if drop_top:
        df = df.drop(index=int(df["MLOG10P"].idxmax()))
    return df


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = _sumstats()
    s = gl.Sumstats(d.copy(), fmt="gwaslab", verbose=False)
    for c in ("MLOG10P", "DAF"):
        s.data[c] = d[c].to_numpy()
    g = s.data.copy()
    rng = np.random.default_rng(3)
    g["REF_CHR"] = rng.integers(1, 23, len(g))
    g["REF_START"] = rng.integers(1_000_000, 1_400_000, len(g))
    g["CIS/TRANS"] = np.where(g["REF_CHR"] == g["CHR"], "Cis", "Trans")
    cis = gl.Sumstats(g, fmt="gwaslab", verbose=False)
    for c in ("REF_CHR", "REF_START", "CIS/TRANS", "MLOG10P"):
        cis.data[c] = g[c].to_numpy()
    studies = []
    for seed, drop in ((1, False), (2, True)):
        x = _sumstats(seed, drop_top=drop)
        o = gl.Sumstats(x.copy(), fmt="gwaslab", verbose=False)
        o.data["MLOG10P"] = x["MLOG10P"].to_numpy()
        studies.append(o)
    multi = gl.SumstatsMulti(studies, verbose=False)
    forest = tmp_path_factory.mktemp("forest") / "forest.txt"
    pd.DataFrame({"study": list("abcd"), "beta": [0.1, 0.2, 0.15, 0.3], "se": [0.05, 0.08, 0.04, 0.1],
                  "grp": ["x", "x", "y", "y"]}).to_csv(forest, sep=" ", index=False)
    return {"s": s, "cis": cis, "multi": multi, "forest": forest, "df": d}


def _rg():
    return pd.DataFrame({"p1": ["A", "A", "B"], "p2": ["B", "C", "C"], "rg": [0.5, -0.3, 0.9],
                         "p": [1e-5, 0.2, 1e-3]})


def _assoc():
    return pd.DataFrame({"rsID_GCV2": ["rs1", "rs1", "rs2"], "efo_traits_GCV2": ["T1", "T2", "T1"],
                         "BETA_GCV2": [0.1, -0.2, 0.3], "P_GCV2": [1e-8, 1e-9, 1e-10]})


def _pip():
    rng = np.random.default_rng(0)
    return pd.DataFrame({"CHR": 1, "POS": np.arange(60) * 100 + 1000, "PIP": rng.uniform(0, 1, 60),
                         "CREDIBLE_SET_INDEX": rng.integers(1, 3, 60), "LOCUS": "L1"})


# name -> (call(data, overrides) -> Figure, colour source: a theme colour-list key, or "diverging")
OPS = {
    "plot_forest": (lambda d, o: gl.plot_forest(d["forest"], study_col="study", group_col="grp",
                                                style_overrides=o, verbose=False), "palette"),
    "plot_power": (lambda d, o: gl.plot_power(style_overrides=o, verbose=False), "sequential.colors"),
    "plot_power_x": (lambda d, o: gl.plot_power_x(maf=[0.05, 0.3], style_overrides=o, verbose=False), "sequential.colors"),
    "plot_rg": (lambda d, o: gl.plot_rg(_rg(), show_rg="upper", order=["A", "B", "C"], style_overrides=o, verbose=False), "diverging"),
    "plot_sankey": (lambda d, o: d["s"].plot_sankey(columns=["MAF", "P"], style_overrides=o), "sankey.maf_colors"),
    "plot_effect": (lambda d, o: d["s"].plot_effect(variant_ids=list(d["df"]["SNPID"].iloc[:4]),
                                                    style_overrides=o, verbose=False), "palette"),
    "plot_daf": (lambda d, o: d["s"].plot_daf(style_overrides=o, verbose=False), "palette"),
    "plot_trumpet": (lambda d, o: d["s"].plot_trumpet(sig_level=0.5, style_overrides=o, verbose=False), "palette"),
    "plot_associations": (lambda d, o: d["s"].plot_associations(associations=_assoc(), style_overrides=o,
                                                                verbose=False), "diverging"),
    "plot_pipcs": (lambda d, o: d["s"].plot_pipcs(pipcs=_pip(), locus="L1", style_overrides=o, verbose=False),
                   "credible_sets.colors"),
    "plot_gwheatmap": (lambda d, o: d["cis"].plot_gwheatmap(style_overrides=o, verbose=False), "gwheatmap.colors"),
    "plot_compare_effect": (lambda d, o: d["multi"].plot_compare_effect(sig_level=1e-4, het_test="fdr",
                                                                        style_overrides=o, verbose=False), "compare_effect.colors"),
    "plot_compare_af": (lambda d, o: d["multi"].plot_compare_af(style_overrides=o, verbose=False), "palette"),
    "plot_effect_multi": (lambda d, o: d["multi"].plot_effect_multi(variant_ids=list(d["df"]["SNPID"].iloc[:4]),
                                                                    style_overrides=o, verbose=False), "palette"),
}


def _theme_sizes(st):
    sizes = set()
    for k, v in st.items():
        if ("size" in k.split(".")[-1]) and isinstance(v, (int, float)) and not isinstance(v, bool):
            sizes.add(float(v))
    return sizes


def _drawn_colours(fig):
    out = set()
    for ax in fig.axes:
        for a in ax.get_children():
            if isinstance(a, Collection):
                for c in list(a.get_facecolor()) + list(a.get_edgecolor()):
                    out.add(to_hex(c))
            elif isinstance(a, Line2D):
                out.add(to_hex(a.get_color()))
            elif isinstance(a, Patch):
                out.add(to_hex(a.get_facecolor()))
    return out


@pytest.mark.parametrize("width", ["single", "double"])
@pytest.mark.parametrize("name", sorted(OPS))
def test_standalone_plot_render(name, width, data):
    call, colours = OPS[name]
    overrides = {"figure.width": width}
    st = resolve_style("gwaslab", overrides)
    fig = call(data, overrides)
    try:
        assert fig.get_size_inches()[0] == pytest.approx(width_mm(width) / 25.4, rel=1e-3)
        fig.canvas.draw()
        family = set(st["font.family"]) | {"sans-serif"}
        sizes = _theme_sizes(st)
        texts = [t for t in fig.findobj(Text) if t.get_visible() and t.get_text()]
        assert texts, "figure has no text"
        for t in texts:
            assert set(t.get_fontfamily()) <= family, (t.get_text(), t.get_fontfamily())
            assert float(t.get_fontsize()) in sizes, (t.get_text(), t.get_fontsize(), sorted(sizes))
        drawn = _drawn_colours(fig)
        if colours != "diverging":  # a colour list of the theme (``palette`` or the plot's own key)
            assert {to_hex(c) for c in st[colours]} & drawn, f"no {colours} colour drawn: {sorted(drawn)}"
        else:
            cmap = diverging_cmap(st["diverging.colors"])
            ends = {to_hex(cmap(0.0)), to_hex(cmap(1.0))}
            assert drawn & ends, f"no diverging-scale end colour drawn: {sorted(drawn)}"
    finally:
        plt.close(fig)


def test_compare_effect_returns_only_figure(data):
    from matplotlib.figure import Figure

    assert isinstance(data["multi"].plot_compare_effect(sig_level=1e-4, verbose=False), Figure)
    assert isinstance(data["s"].plot_daf(verbose=False), Figure)
    assert isinstance(data["s"].plot_sankey(columns=["MAF", "P"]), Figure)


def test_ops_do_not_modify_data(data):
    before = data["s"].data.copy()
    data["s"].plot_trumpet(sig_level=0.5, verbose=False)
    data["s"].plot_daf(verbose=False)
    data["s"].plot_effect(variant_ids=list(data["df"]["SNPID"].iloc[:3]), verbose=False)
    data["s"].plot_sankey(columns=["MAF", "P"])
    pd.testing.assert_frame_equal(before, data["s"].data)


def test_effect_eaf_panel_spans_zero_to_one(data):
    fig = data["s"].plot_effect(variant_ids=list(data["df"]["SNPID"].iloc[:3]), verbose=False)
    eaf = next(ax for ax in fig.axes if ax.get_xlabel() == "Effect allele frequency")
    assert eaf.get_xlim() == (0.0, 1.0)  # bar lengths compare across figures


def test_effect_side_panel_ticks_do_not_overlap(data):
    study = data["s"].copy()
    study.get_per_snp_r2(mode="q", var_y=100)
    fig = study.plot_effect(variant_ids=study.data["SNPID"].head(6).tolist(),
                            style_overrides={"figure.width": "double"}, verbose=False)
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    eaf, r2 = fig.axes[1:]
    eaf_labels = eaf.xaxis.get_tightbbox(renderer)
    r2_labels = r2.xaxis.get_tightbbox(renderer)
    assert eaf_labels.x1 < r2_labels.x0


@pytest.mark.parametrize("mode,expect", [("full", "y = "), ("r", "r = "), ("r2", "R^2"), ("none", None)])
def test_compare_effect_regression_text(data, mode, expect):
    fig = data["multi"].plot_compare_effect(sig_level=1e-4, style_overrides={"regression.text": mode}, verbose=False)
    texts = [t.get_text() for t in fig.axes[0].texts if "P = " in t.get_text() or "R^2" in t.get_text()]
    if expect is None:
        assert not texts
    else:
        assert texts and expect in texts[0]
        assert mode != "r" or not texts[0].startswith("y = ")


def test_effect_order_and_group_through_op(data):
    ids = list(data["df"]["SNPID"].iloc[:4])
    study = data["s"].copy()
    study.data["SET"] = ["x", "y", "x", "y"] + ["x"] * (len(study.data) - 4)
    fig = study.plot_effect(variant_ids=ids[::-1], order="given", verbose=False)
    labels = [t.get_text() for t in fig.axes[0].get_yticklabels()]
    assert labels == ids[::-1]
    fig = study.plot_effect(variant_ids=ids, group="SET", verbose=False)
    ax = fig.axes[0]
    rows = sorted(zip(ax.get_yticks(), ax.get_yticklabels()), key=lambda r: -r[0])  # top to bottom
    assert [t.get_text() for _, t in rows] == ["x", ids[0], ids[2], "y", ids[1], ids[3]]
    assert [t.get_fontweight() for _, t in rows][::3] == ["bold", "bold"]


def test_effect_size_and_shape_mapping(data):
    from gwaslab_agent.viz.layers.legend import find_keys

    ids = list(data["df"]["SNPID"].iloc[:4])
    study = data["s"].copy()
    study.data["CLASS"] = (["x", "y"] * len(study.data))[: len(study.data)]
    study.data["NN"] = np.arange(len(study.data), dtype=float) + 1.0
    fig = study.plot_effect(variant_ids=ids, hue="CLASS", size="NN", shape="CLASS", verbose=False)
    assert {"hue", "shape", "size"} <= set(find_keys(fig))
    from matplotlib.collections import PathCollection

    pts = [c for c in fig.axes[0].collections if isinstance(c, PathCollection) and len(c.get_offsets())]
    sizes = np.concatenate([c.get_sizes() for c in pts])
    assert sizes.min() < sizes.max()  # area grows with NN
    assert len({c.get_paths()[0].vertices.shape for c in pts}) == 2  # two marker shapes
    from gwaslab_agent.common.errors import InputError

    with pytest.raises(InputError, match="column ZZ"):
        study.plot_effect(variant_ids=ids, size="ZZ", verbose=False)


def test_effect_multi_uses_columns_added_after_merging(data):
    from gwaslab_agent.viz.layers.legend import find_keys

    multi = data["multi"]
    ids = list(data["df"]["SNPID"].iloc[:4])
    keep = multi.data.copy()
    try:
        multi.data["LOCUS"] = (["L1", "L2"] * len(multi.data))[: len(multi.data)]
        fig = multi.plot_effect_multi(variant_ids=ids, group="LOCUS", shape="LOCUS", verbose=False)
        ax = fig.axes[0]
        assert {"L1", "L2"} <= {t.get_text() for t in ax.get_yticklabels()}
        assert "shape" in find_keys(fig)
    finally:
        multi.data = keep
