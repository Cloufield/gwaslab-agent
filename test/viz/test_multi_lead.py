"""Regional plots with several leads: LD groups, colours per lead, the grid key, op wiring."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.io.formats.regional import RegionGenotypes
from gwaslab_agent.viz.layers.ld import multi_shades
from gwaslab_agent.viz.plots.region import plot_region
from gwaslab_agent.viz.prepare.region import find_leads, join_ld, region_panel
from gwaslab_agent.viz.themes import resolve_style


def _sumstats(n=40):
    pos = np.arange(1, n + 1) * 1000
    p = np.full(n, 0.5)
    p[5], p[30] = 1e-12, 1e-9
    return pd.DataFrame({"SNPID": [f"1:{x}_A_G" for x in pos], "CHR": 1, "POS": pos, "EA": "G", "NEA": "A",
                         "P": p})


def _genotypes(df, n_samples=60, seed=3):
    """Two blocks: variants before 20 kb copy lead 1's dosage (with noise), the rest copy lead 2's."""
    rng = np.random.default_rng(seed)
    a, b = rng.integers(0, 3, n_samples), rng.integers(0, 3, n_samples)
    rows = []
    for i, pos in enumerate(df["POS"]):
        base = a if pos < 20000 else b
        noise = rng.random(n_samples) < 0.1 + 0.02 * (i % 10)
        rows.append(np.where(noise, rng.integers(0, 3, n_samples), base))
    return RegionGenotypes(pos=df["POS"].to_numpy(), ref=np.array(["A"] * len(df), dtype=object),
                           alt=np.array(["G"] * len(df), dtype=object), dosage=np.array(rows, dtype=float))


LEADS = ["1:6000_A_G", "1:31000_A_G"]


def test_find_leads_keeps_order_and_refuses_a_string():
    w = region_panel(_sumstats(), (1, 1, 41000))
    assert find_leads(w, LEADS[::-1]) == [30, 5]
    assert find_leads(w, None) == [5]
    with pytest.raises(UsageError, match="list of variant IDs"):
        find_leads(w, "1:6000_A_G")
    with pytest.raises(UsageError, match="list of variant IDs"):
        region_panel(_sumstats(), (1, 1, 41000), lead="1:6000_A_G")


def test_each_variant_takes_the_lead_it_is_in_highest_ld_with():
    df = _sumstats()
    w = region_panel(df, (1, 1, 41000), lead=LEADS, genotypes=_genotypes(df))
    assert w.loc[w["LEAD"], "SNPID"].tolist() == LEADS
    assert w.loc[w["LEAD"], "LEAD_GROUP"].tolist() == [0, 1] and (w.loc[w["LEAD"], "R2"] == 1).all()
    early, late = w["POS"] < 20000, w["POS"] >= 20000
    assert (w.loc[early & ~w["LEAD"], "LEAD_GROUP"] == 0).mean() > 0.8
    assert (w.loc[late & ~w["LEAD"], "LEAD_GROUP"] == 1).mean() > 0.8
    # R2 is the highest r² over the leads
    g = _genotypes(df)
    one = join_ld(w.drop(columns=["LEAD", "R2", "LEAD_GROUP"]), [5], pos=g.pos, ref=g.ref, alt=g.alt,
                  dosage=g.dosage)
    assert (w["R2"] >= one["R2"].fillna(-1) - 1e-12).all()
    # without genotypes: no group except the leads
    bare = region_panel(df, (1, 1, 41000), lead=LEADS)
    assert sorted(bare["LEAD_GROUP"].unique()) == [-1, 0, 1]


def test_multi_shades_run_light_to_full():
    shades = multi_shades("#0072B2", 5)
    assert shades[-1] == "#0072b2" and len(set(shades)) == 5


def test_plot_region_colours_markers_and_grid_per_lead():
    df = _sumstats()
    style = resolve_style("gwaslab")
    fig = plot_region(df, region=(1, 1, 41000), lead=LEADS, genotypes=_genotypes(df), anno="SNPID", style=style)
    ax = fig.axes[0]
    colors, markers = style["ld.multi_colors"], style["ld.multi_markers"]
    # the two leads in their own colour
    lead_fc = {to_hex(c.get_facecolors()[0]) for c in ax.collections if len(c.get_offsets()) == 1}
    assert {colors[0].lower(), colors[1].lower()} <= lead_fc
    # one key above the panel: a framed bar per lead, its marker at the left end, names beside it
    (bars,) = ax.child_axes
    assert bars.get_position().y0 >= ax.get_position().y1
    assert [t.get_text().strip() for t in bars.texts if t.get_text().strip() in LEADS] == LEADS
    cell_markers = [line.get_marker() for line in bars.get_lines() if line.get_marker() not in ("None", None, "")]
    assert cell_markers == list(markers[:2])
    # lead lines in the lead colours
    vlines = [to_hex(line.get_color()) for line in ax.get_lines() if line.get_xdata()[0] in (6000, 31000)]
    assert colors[0].lower() in vlines and colors[1].lower() in vlines
    assert len(markers) >= 2


def test_plot_region_rejects_more_leads_than_colours():
    df = _sumstats()
    with pytest.raises(UsageError, match="ld.multi_colors"):
        plot_region(df, region=(1, 1, 41000), lead=LEADS, style_overrides={"ld.multi_colors": ["#000000"]})


def test_stacked_op_passes_lead(tmp_path):
    import gwaslab_agent as gl

    df = _sumstats()
    s = gl.Sumstats(df, snpid="SNPID", chrom="CHR", pos="POS", ea="EA", nea="NEA", p="P", verbose=False)
    multi = gl.SumstatsMulti([s, s], names=["a", "b"], verbose=False)
    fig = multi.plot_stacked(region="1:1-41000", lead=LEADS, per_study={"b": {"lead": LEADS[1:]}},
                             show_genes=False, show_recombination=False, verbose=False)
    top, bottom = [a for a in fig.axes if a.get_ylabel().startswith(("a\n", "b\n"))]
    colors = resolve_style("gwaslab")["ld.multi_colors"]
    lead_fc = {to_hex(c.get_facecolors()[0]) for c in top.collections if len(c.get_offsets()) == 1}
    assert {colors[0].lower(), colors[1].lower()} <= lead_fc  # a: both leads, in their colours
    big = [c for c in bottom.collections if len(c.get_offsets()) == 1]
    assert [tuple(c.get_offsets()[0]) for c in big][0][0] == 31000  # b uses its own lead


def test_genes_take_the_colour_of_their_most_significant_lead():
    df = _sumstats()
    genes = pd.DataFrame({"name": ["BOTH", "SECOND", "NONE"], "feature": "gene", "start": [5000, 30000, 10000],
                          "end": [32000, 35000, 12000], "strand": "+", "biotype": "protein_coding"})
    style = resolve_style(overrides={"genes.label_color": None})  # names in their gene's colour
    # lead order reversed: the 1e-9 lead first, so the pick follows P, not order
    leads = [LEADS[1], LEADS[0]]
    fig = plot_region(df, region=(1, 1, 41000), lead=leads, genotypes=_genotypes(df), genes=genes, style=style)
    gene_ax = fig.axes[-1]
    colour = {t.get_text().split()[0]: to_hex(t.get_color()) for t in gene_ax.texts}
    multi = [c.lower() for c in style["ld.multi_colors"]]
    assert colour["BOTH"] == multi[1]  # the 1e-12 lead is the second lead here
    assert colour["SECOND"] == multi[0]
    assert colour["NONE"] == style["genes.color"].lower()


def test_one_lead_genes_use_the_highlight_colour():
    df = _sumstats()
    genes = pd.DataFrame({"name": ["HIT"], "feature": "gene", "start": [5000], "end": [7000], "strand": "+",
                          "biotype": "protein_coding"})
    style = resolve_style(overrides={"genes.label_color": None})  # names in their gene's colour
    fig = plot_region(df, region=(1, 1, 41000), lead=[LEADS[0]], genotypes=_genotypes(df), genes=genes, style=style)
    (text,) = fig.axes[-1].texts
    assert to_hex(text.get_color()) == style["genes.highlight_color"].lower()
