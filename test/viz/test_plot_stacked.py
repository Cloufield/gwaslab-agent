"""plot_stacked (§8 step 8b.3): prepare values, panel artists, smoke renders of both forms."""

from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex
from matplotlib.figure import Figure

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.viz.layout.compose import label_hspace
from gwaslab_agent.viz.plots.stacked import plot_stacked
from gwaslab_agent.viz.prepare.region import region_panel
from gwaslab_agent.viz.themes import resolve_style, style_context

from test_genome_wide_plots import _check_style, _sumstats as _genome_sumstats
from test_plot_region import _genotypes, _sumstats as _region_sumstats
from test_prepare_region import write_vcf

ROOT = Path(__file__).resolve().parents[2]
GTF = ROOT / "test" / "fixtures" / "data" / "demo_panel.gtf"
DEFAULT = resolve_style("gwaslab")


def _labels_visible(ax):
    return ax.xaxis.get_major_ticks()[0].label1.get_visible()


def _hex(c):
    return to_hex(c, keep_alpha=False).lower()


# --------------------------------------------------------------------------- prepare


def test_region_panel_values():
    df = _region_sumstats()
    w = region_panel(df, (1, 1, 20000), highlight=[df["SNPID"].iloc[2]])
    assert (w["POS"] <= 20000).all() and w["POS"].is_monotonic_increasing
    assert "MLOG10P" not in df.columns  # filled from P on a copy
    assert np.allclose(w["MLOG10P"], -np.log10(w["P"]))
    assert w["LEAD"].sum() == 1 and w.loc[w["LEAD"], "MLOG10P"].iloc[0] == w["MLOG10P"].max()
    assert w["HIGHLIGHT"].sum() == 1 and (w["LABEL"] == (w["LEAD"] | w["HIGHLIGHT"])).all()
    assert np.isnan(w.loc[~w["LEAD"], "R2"]).all()
    lead = df["SNPID"].iloc[3]
    w2 = region_panel(df, (1, 1, 41000), lead=[lead], genotypes=_genotypes(df))
    assert w2.loc[w2["LEAD"], "SNPID"].tolist() == [lead]
    assert np.isfinite(w2["R2"]).sum() > 1
    with pytest.raises(InputError, match="not in the region"):
        region_panel(df, (1, 1, 41000), lead=["nope"])


def test_label_space():
    assert label_hspace(DEFAULT, [], 0.6, 3) is None
    short = label_hspace(DEFAULT, ["A"], 0.6, 3)
    long = label_hspace(DEFAULT, ["A" * 20], 0.6, 3)
    assert DEFAULT["figure.panel_hspace"] <= short < long
    flat = resolve_style(overrides={"labels.rotation": 0})
    assert label_hspace(flat, ["A" * 20], 0.6, 3) < long


# --------------------------------------------------------------------------- L3 plot


def _studies():
    return [_genome_sumstats(1), _genome_sumstats(2, chroms=(1, 2, 3, 4)), _genome_sumstats(3, chroms=(2,))]


def test_genome_wide_panels_share_axis_and_tones():
    frames = _studies()
    fig = plot_stacked(frames, names=["a", "b", "c"], anno="NAME")
    axes = fig.axes
    assert len(axes) == 3
    assert axes[0].get_xlim() == axes[1].get_xlim() == axes[2].get_xlim()
    assert axes[0].get_ylabel().startswith("a\n") and axes[2].get_ylabel().startswith("c\n")
    # only the bottom panel carries chromosome names and the x label
    assert axes[-1].get_xlabel() == "Chromosome" and axes[0].get_xlabel() == ""
    assert not _labels_visible(axes[0]) and _labels_visible(axes[-1])
    colours = {_hex(c) for ax in axes for c in ax.collections[0].get_facecolors()}
    assert colours == {_hex(c) for c in DEFAULT["chromosome.colors"]}
    # study c holds only chromosome 2: its points sit where chromosome 2 is in study a
    xa = axes[0].collections[0].get_offsets()[:, 0]
    xc = axes[2].collections[0].get_offsets()[:, 0]
    assert xc.min() >= xa.min() and xc.max() <= xa.max()
    assert sorted(t.get_text() for t in axes[2].texts) == ["gene2"]
    # chromosome tones follow the shared axis: chromosome 2 is tone 1 in study c too
    assert {_hex(c) for c in axes[2].collections[0].get_facecolors()} == {_hex(DEFAULT["chromosome.colors"][1])}


def test_genome_wide_qq_beside_chosen_studies():
    frames = _studies()
    fig = plot_stacked(frames, names=["a", "b", "c"], qq=True, per_study={"b": {"qq": False}})
    man = [ax for ax in fig.axes if ax.get_xlabel() in ("", "Chromosome") and ax.get_ylabel()]
    qq = [ax for ax in fig.axes if ax not in man]
    assert len(man) == 3 and len(qq) == 2  # no QQ beside study b
    for m, q in zip((man[0], man[2]), qq):
        assert m.get_ylim() == q.get_ylim()  # each QQ on its row's y range
        assert m.get_subplotspec().rowspan == q.get_subplotspec().rowspan
    assert qq[0].get_xlim() == qq[1].get_xlim()  # one x for the QQ column
    assert qq[0].get_xlabel() == "" and qq[1].get_xlabel().startswith("Expected")
    assert man[0].get_position().width == pytest.approx(man[1].get_position().width)  # main column keeps its width
    with pytest.raises(UsageError, match="genome-wide only"):
        plot_stacked(frames[:2], region=(1, 1, 1000), qq=True)
    with pytest.raises(UsageError, match="cannot differ"):
        plot_stacked(frames[:2], names=["a", "b"], region=(1, 1, 1000), per_study={"a": {"qq": True}})


def test_regional_panels_pip_and_genes():
    base = _region_sumstats()
    other = base.assign(P=base["P"].sample(frac=1.0, random_state=1).to_numpy())
    pip = base[["CHR", "POS"]].assign(PIP=np.linspace(0, 1, len(base)),
                                      CREDIBLE_SET_INDEX=lambda d: (d["PIP"] > 0.9).astype(int))
    genes = pd.DataFrame({"name": ["G1", "G2"], "feature": ["gene", "gene"], "start": [2000, 20000],
                          "end": [8000, 30000], "strand": ["+", "-"], "biotype": ["protein_coding"] * 2})
    style = resolve_style()
    fig = plot_stacked([base, other], names=["s1", "s2"], region=(1, 1, 41000),
                       lead=[base["SNPID"].iloc[0]], genotypes=[_genotypes(base), None], genes=genes, pipcs=pip, anno="SNPID",
                       per_study={"s2": {"highlight": [other["SNPID"].iloc[4]]}})
    s1, s2, pip_ax, gene_ax = fig.axes
    assert all(ax.get_xlim() == (1, 41000) for ax in fig.axes)
    assert len(s1.child_axes) == 1 and s2.child_axes == []  # one r2 key, on top
    used = {_hex(c) for c in s1.collections[0].get_facecolors()}
    assert used <= {_hex(c) for c in style["ld.colors"] + [style["ld.missing_color"]]} and len(used) > 1
    assert {_hex(c) for c in s2.collections[0].get_facecolors()} == {_hex(style["ld.missing_color"])}
    assert _hex(s2.collections[1].get_facecolors()[0]) == _hex(style["highlight.colors"][0])
    assert pip_ax.get_ylabel() == "PIP"
    assert _hex(pip_ax.collections[-1].get_facecolors()[0]) == _hex(style["credible_sets.colors"][0])
    assert {t.get_text().strip("←→ ") for t in gene_ax.texts} == {"G1", "G2"}
    assert {t.get_fontstyle() for t in gene_ax.texts} == {style["genes.fontstyle"]}
    assert "Mb" in gene_ax.get_xlabel()
    assert not any(_labels_visible(ax) for ax in (s1, s2, pip_ax)) and _labels_visible(gene_ax)


def _key_leads(ax, variant_ids):
    return [label for key_ax in [ax, *ax.child_axes] for text in key_ax.texts
            if (label := text.get_text().strip()) in variant_ids]


@pytest.mark.parametrize("case", ["same", "different", "reverse", "lower_only", "no_ld", "same_position"])
def test_stacked_ld_keys_match_each_panels_leads(case):
    base = _region_sumstats()
    first, second = base["SNPID"].iloc[:2]
    genotype = _genotypes(base)
    right = base
    top_leads = [first, second] if case == "reverse" else [first]
    lower_leads = {"reverse": [second, first], "different": [second], "lower_only": [second]}.get(case, [first])
    if case == "same":
        right = base.assign(SNPID=base["SNPID"].str.replace("_", ":"), EA=base["NEA"], NEA=base["EA"])
        # The lower panel has an unmatched variant. The shared key must include NA.
        right.loc[right.index[-1], "NEA"] = "T"
        lower_leads = [first.replace("_", ":")]
    lower_genotype = genotype
    alternate = first.replace("_G_A", "_C_A")
    if case == "same_position":
        right = base.copy()
        right.loc[right.index[0], "SNPID"] = alternate
        right.loc[right.index[0], "EA"] = "C"
        lower_leads = [alternate]
        lower_genotype = replace(genotype, alt=np.array(["C", *genotype.alt[1:]], dtype=object))
    top_genotype = None if case in ("lower_only", "no_ld") else genotype
    lower_genotype = None if case == "no_ld" else lower_genotype
    fig = plot_stacked([base, right], names=["a", "b"], region=(1, 1, 41000), lead=top_leads,
                       per_study={"b": {"lead": lower_leads}}, genotypes=[top_genotype, lower_genotype])
    top, lower = fig.axes
    expected = {
        "same": ([first], []),
        "different": ([first], [second]),
        "reverse": ([first, second], [second, first]),
        "lower_only": ([], [second]),
        "no_ld": ([], []),
        "same_position": ([first], [alternate]),
    }
    assert tuple(_key_leads(ax, set(top_leads + lower_leads)) for ax in (top, lower)) == expected[case]
    if case == "same":
        assert "NA" in [tick.get_text() for tick in top.child_axes[0].get_xticklabels()]


def test_per_study_values_differ_by_panel():
    frames = _studies()[:2]
    ids = [frames[0]["SNPID"].iloc[0], frames[1]["SNPID"].iloc[1]]
    fig = plot_stacked(frames, names=["a", "b"], anno="SNPID",
                       per_study={"a": {"anno_set": [ids[0]], "anno_alias": {ids[0]: "first"}},
                                  "b": {"anno_set": [ids[1]], "sig_level": 1e-3}})
    a, b = fig.axes
    assert [t.get_text() for t in a.texts] == ["first"]
    assert [t.get_text() for t in b.texts] == [ids[1]]
    # each panel draws its own significance line
    lines = [{round(y, 3) for ln in ax.lines for y in ln.get_ydata() if len(set(ln.get_ydata())) == 1}
             for ax in (a, b)]
    assert round(-np.log10(5e-8), 3) in lines[0] and 3.0 in lines[1]
    with pytest.raises(UsageError, match="cannot differ by study"):
        plot_stacked(frames, names=["a", "b"], per_study={"a": {"lead": "x"}})


def test_l3_errors():
    frames = _studies()
    with pytest.raises(UsageError, match="at least 2"):
        plot_stacked(frames[:1])
    with pytest.raises(UsageError, match="unknown studies"):
        plot_stacked(frames[:2], names=["a", "b"], per_study={"z": {"highlight": ["x"]}})
    with pytest.raises(UsageError, match="need region"):
        plot_stacked(frames[:2], lead=["x"])
    with pytest.raises(InputError, match="study b"):
        plot_stacked([_region_sumstats(), _region_sumstats().assign(CHR=2)], names=["a", "b"],
                     region=(1, 1, 41000))


# --------------------------------------------------------------------------- op


@pytest.fixture(scope="module")
def multi():
    studies = [gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False) for df in _studies()]
    return gl.SumstatsMulti(studies, names=["a", "b", "c"], verbose=False)


@pytest.mark.parametrize("width", ["single", "double"])
def test_op_genome_wide_render(multi, width, tmp_path):
    before = matplotlib.rcParams.copy()
    out = tmp_path / "stacked.pdf"
    fig = multi.plot_stacked(per_study={"b": {"highlight": ["1:1"]}}, style_overrides={"figure.width": width},
                             out=out, verbose=False)
    assert isinstance(fig, Figure) and out.stat().st_size > 0
    assert dict(matplotlib.rcParams) == dict(before)
    _check_style(fig, width)
    with style_context(DEFAULT):
        assert {t.get_fontname() for ax in fig.axes for t in ax.get_yticklabels()} <= set(DEFAULT["font.family"])


@pytest.fixture
def local_recombination(monkeypatch):
    from gwaslab_agent.reference import common_data

    def read_map(*, chrom, build):
        assert (chrom, build) == (1, "19")
        return pd.DataFrame({"POS": [1000, 20000, 40000], "RATE": [1.0, 2.0, 1.5]})

    monkeypatch.setattr(common_data, "get_recombination_rate", read_map)


@pytest.mark.parametrize("width", ["single", "double"])
def test_op_regional_render(width, tmp_path, local_recombination):
    base = _region_sumstats()
    studies = [gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)
               for df in (base, base.assign(P=base["P"][::-1].to_numpy()))]
    m = gl.SumstatsMulti(studies, names=["x", "y"], verbose=False)
    rng = np.random.default_rng(3)
    rows = [(int(p), "A", "G", [f"{a}|{b}" for a, b in rng.integers(0, 2, (6, 2))]) for p in base["POS"]]
    vcf = write_vcf(tmp_path / "panel.vcf", rows, n_samples=6)
    pipcs = base[["CHR", "POS"]].assign(PIP=0.5, CREDIBLE_SET_INDEX=1)
    data_before = [s.data.copy() for s in m.studies]
    fig = m.plot_stacked(region="1:1-41000", ld_vcfs={"x": vcf}, gtf=GTF, pipcs=pipcs,
                         pip_title="BBJ T2D\nSuSiE PIP",
                         style_overrides={"figure.width": width}, verbose=False)
    _check_style(fig, width)
    # 2 studies, PIP, genes + a recombination twin axis per study panel, titled once
    assert len(fig.axes) == 6
    assert sum(ax.get_ylabel().startswith("Recombination") for ax in fig.axes) == 1
    assert len(fig.axes[0].child_axes) == 1  # the r2 key
    assert fig.axes[2].get_ylabel() == "BBJ T2D\nSuSiE PIP"
    for s, before in zip(m.studies, data_before):
        pd.testing.assert_frame_equal(s.data, before)


def test_op_errors(multi):
    with pytest.raises(UsageError, match="need region"):
        multi.plot_stacked(ld_vcf=Path("x.vcf"), verbose=False)
    with pytest.raises(UsageError, match="ld_vcfs has unknown"):
        multi.plot_stacked(region="1:1-100", ld_vcfs={"zz": Path("x.vcf")}, verbose=False)
    with pytest.raises(UsageError, match="pip_title needs pipcs"):
        multi.plot_stacked(region="1:1-100", pip_title="Study A", verbose=False)
    with pytest.raises(UsageError):
        multi.plot_stacked(style_overrides={"scatter.colour": 1}, verbose=False)
    with pytest.raises(InputError, match="NOPE"):
        multi.plot_stacked(anno="NOPE", verbose=False)


# --------------------------------------------------------------------------- layouts with panel kinds


def _axes_summary(fig):
    return [(ax.get_ylabel(), len(ax.collections), ax.get_xlabel()) for ax in fig.axes]


def test_layout_kinds_regional_matches_plot_stacked(tmp_path, local_recombination):
    base = _region_sumstats()
    studies = [gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)
               for df in (base, base.assign(P=base["P"][::-1].to_numpy()))]
    m = gl.SumstatsMulti(studies, names=["x", "y"], verbose=False)
    rng = np.random.default_rng(3)
    rows = [(int(p), "A", "G", [f"{a}|{b}" for a, b in rng.integers(0, 2, (6, 2))]) for p in base["POS"]]
    vcf = write_vcf(tmp_path / "panel.vcf", rows, n_samples=6)
    stacked = m.plot_stacked(region="1:1-41000", ld_vcfs={"x": vcf}, gtf=GTF, verbose=False)
    layout = {"region": "1:1-41000",
              "panels": [{"kind": "regional", "data": "x", "ld_vcf": str(vcf)},
                         {"kind": "regional", "data": "y"},
                         {"kind": "genes", "gtf": str(GTF)}]}
    fig = gl.plot_panels(layout, data={"x": studies[0], "y": studies[1]}, verbose=False)
    assert _axes_summary(fig) == _axes_summary(stacked)
    assert len(fig.axes[0].child_axes) == 1 and fig.axes[1].child_axes == []
    assert fig.get_size_inches()[1] > 0


def test_layout_regional_ld_keys_and_pip_title(tmp_path):
    base = _region_sumstats()
    first, second = base["SNPID"].iloc[:2]
    study = gl.Sumstats(base, fmt="gwaslab", build="19", verbose=False)
    rng = np.random.default_rng(3)
    rows = [(int(p), "A", "G", [f"{a}|{b}" for a, b in rng.integers(0, 2, (6, 2))]) for p in base["POS"]]
    vcf = write_vcf(tmp_path / "panel.vcf", rows, n_samples=6)
    regional = {"kind": "regional", "data": "study", "ld_vcf": str(vcf), "recombination": False}
    pip = {"kind": "pip", "pipcs": "pip"}
    layout = {"region": "1:1-41000", "panels": [
        {**regional, "lead": [first]}, {**regional, "lead": [second]},
        pip, {**pip, "title": "Study A\nSuSiE PIP"},
    ]}
    points = base[["CHR", "POS"]].assign(PIP=0.5, CREDIBLE_SET_INDEX=1)
    fig = gl.plot_panels(layout, data={"study": study, "pip": points}, verbose=False)
    top, lower, default_pip, named_pip = fig.axes
    assert _key_leads(top, {first, second}) == [first]
    assert _key_leads(lower, {first, second}) == [second]
    assert default_pip.get_ylabel() == "PIP"
    assert named_pip.get_ylabel() == "Study A\nSuSiE PIP"


def test_layout_kinds_genome_wide_and_errors():
    s1, s2 = (gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)
              for df in (_genome_sumstats(1), _genome_sumstats(2, chroms=(1, 2, 3, 4))))
    layout = {"panels": [{"kind": "association", "data": "a", "title": "A"},
                         {"kind": "association", "data": "b", "anno": "SNPID"}]}
    fig = gl.plot_panels(layout, data={"a": s1, "b": s2}, verbose=False)
    top, bottom = fig.axes
    assert top.get_ylabel().startswith("A\n") and bottom.get_ylabel().startswith("b\n")
    assert top.get_xlim() == bottom.get_xlim() and bottom.get_xlabel() == "Chromosome"
    # the axis covers both studies (chromosome 4 only in b)
    assert "4" in [t.get_text() for t in bottom.get_xticklabels()]
    layout["panels"][1]["qq"] = True  # a QQ panel beside study b
    fig = gl.plot_panels(layout, data={"a": s1, "b": s2}, verbose=False)
    assert len(fig.axes) == 3 and fig.axes[2].get_xlabel().startswith("Expected")
    with pytest.raises(UsageError, match="unknown key"):
        gl.plot_panels({"panels": [{"kind": "association", "data": "a", "colour": 1}]}, data={"a": s1}, verbose=False)
    with pytest.raises(UsageError, match="unknown panel kind"):
        gl.plot_panels({"panels": [{"kind": "nope"}]}, verbose=False)
    with pytest.raises(UsageError, match="needs a region"):
        gl.plot_panels({"panels": [{"kind": "regional", "data": "a"}]}, data={"a": s1}, verbose=False)
    with pytest.raises(UsageError, match="region is required"):
        gl.plot_panels({"panels": [{"layers": [{"layer": "variant_lines", "positions": [1]}]}]}, verbose=False)
    with pytest.raises(UsageError, match="genome-wide"):
        gl.plot_panels({"region": "1:1-100", "panels": [{"kind": "association", "data": "a"}]},
                       data={"a": s1}, verbose=False)


def test_panel_kind_registry():
    from gwaslab_agent.viz.panels import describe_panel, list_panels

    assert {"association", "regional", "genes", "pip"} <= set(list_panels())
    assert "ld_vcf" in describe_panel("regional")
