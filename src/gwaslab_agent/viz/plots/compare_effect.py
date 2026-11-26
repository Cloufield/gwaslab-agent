"""Effect-size comparison of two studies (``SumstatsMulti.plot_compare_effect``).

L3 plot: prepare (:func:`gwaslab_agent.viz.prepare.compare.compare_effect_table`, ``fit_line``)
-> layers ``errorbar``, ``regression``, ``reference_lines`` -> layout. The merged table
itself is :func:`gwaslab_agent.viz.prepare.compare.compare_effect_table`.
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence, Union

import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from gwaslab_agent.viz.layers.errorbar import errorbar
from gwaslab_agent.viz.layers.labels import side_labels
from gwaslab_agent.viz.prepare.labels import check_anno, select_labels
from gwaslab_agent.viz.layers.regression import reference_lines, regression
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.prepare.compare import fit_line, format_p
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

#: SIG category -> (index in ``compare_effect.colors``, marker); 0 = significant in neither study.
_CATEGORIES = ((3, 0, "s"), (1, 1, "^"), (2, 2, "o"), (0, 3, "."))


#: Most ticks per axis (labels such as -0.125 overlap beyond this at single-column width).
MAX_TICKS = 5


def _num(value: float) -> str:
    """Two decimals with a true minus sign; -0.00 is 0.00."""
    text = f"{value:.2f}"
    return "0.00" if text == "-0.00" else text.replace("-", "−")


def plot_compare_effect(table: pd.DataFrame, *, names: Sequence[str] = ("Study 1", "Study 2"),
                        sig_level: float = 5e-8, het_test: str = "none", het_level: float = 0.05,
                        anno: Optional[str] = None, anno_set: Optional[Sequence[str]] = None,
                        anno_alias: Optional[Mapping[str, str]] = None,
                        style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Scatter of BETA_2 against BETA_1 with SE bars, coloured by where the variant is significant.

    Parameters
    ----------
    table : DataFrame
        :func:`gwaslab_agent.viz.prepare.compare.compare_effect_table` output.
    names : (str, str)
        Study names (axis labels, legend).
    sig_level : float
        Significance level shown in the legend title.
    het_test : {"none", "q", "fdr", "bonferroni"}
        Heterogeneity test used in ``table``; heterogeneous variants (``P_HET <
        het_level``) get a marker edge.
    het_level : float
        Level for ``P_HET``.
    anno : str, optional
        Column with label text; heterogeneous variants are labelled (all variants up to
        ``labels.max`` without a het test, the largest differences first); ``CHR:POS``:
        position.
    anno_set : sequence of str, optional
        Label these variants (``SNPID`` or ``rsID``) instead.
    anno_alias : mapping, optional
        Variant ID -> label text, replacing the ``anno`` text of those variants.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    check_anno(anno, table.columns, op_name="plot_compare_effect", anno_set=anno_set, anno_alias=anno_alias)
    df = table.dropna(subset=["BETA_1", "BETA_2"]).copy()
    het = (df["P_HET"] < het_level) if het_test != "none" and "P_HET" in df.columns else pd.Series(False, index=df.index)
    df["HET"] = het.to_numpy()
    for c in ("SE_1", "SE_2"):
        df[c] = df[c].fillna(0)
    palette = st["compare_effect.colors"]
    labels = {3: "Both", 1: f"{names[0]} only", 2: f"{names[1]} only", 0: "Neither"}
    base = {**st.section("errorbar"), **st.section("scatter")}
    fit = fit_line(df["BETA_1"], df["BETA_2"])
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=1.0)
        for sig, pi, marker in _CATEGORIES:
            sub = df.loc[df["SIG"] == sig]
            if sub.empty:
                continue
            color = palette[pi]
            sec = {**base, "color": color, "marker": marker, "bar_color": st["errorbar.dense_color"]}
            for is_het, part in sub.groupby("HET"):
                s = dict(sec)
                if is_het:
                    s.update(edgecolor=st["axes.label_color"], edgewidth=st["errorbar.linewidth"])
                errorbar(ax, part, s, x="BETA_1", y="BETA_2", xerr="SE_1", yerr="SE_2",
                         label=None if is_het and (~sub["HET"]).any() else labels[sig])
        diag = 1.0 if not np.isfinite(fit["slope"]) or fit["slope"] >= 0 else -1.0
        reference_lines(ax, None, st.section("thresholds"), x=[0.0], y=[0.0], diagonal=diag)
        text = None
        mode = st["regression.text"]
        if np.isfinite(fit["slope"]) and mode != "none":
            sign = "+" if fit["slope"] >= 0 else "−"
            stat = f"r = {_num(fit['r'])}, P = {format_p(fit['p'])}"
            text = {"full": f"y = {_num(fit['intercept'])} {sign} {_num(abs(fit['slope']))}x, {stat}",
                    "r": stat, "r2": f"$R^2$ = {fit['r'] ** 2:.3f}"}[mode]
        regression(ax, fit, {**st.section("regression"), "fontsize": st["font.size"]}, text=text)
        if anno is not None and len(df):
            default = df["HET"] if het_test != "none" else pd.Series(True, index=df.index)
            lab = select_labels(df.assign(DIFF=(df["BETA_1"] - df["BETA_2"]).abs()), anno=anno, default=default,
                                rank="DIFF", max_rows=int(st["labels.max"]), anno_set=anno_set,
                                anno_alias=anno_alias, op_name="plot_compare_effect")
            # labels point away from the diagonal (y = x: left above it, right below it)
            away = (lab["BETA_2"] - diag * lab["BETA_1"]) * diag > 0
            lab = lab.assign(SIDE=np.where(away, "left", "right"))
            side_labels(ax, lab, st.section("labels"), x="BETA_1", y="BETA_2", side="SIDE")
        handles, texts = ax.get_legend_handles_labels()
        if het_test != "none" and df["HET"].any():
            from matplotlib.lines import Line2D

            name = {"q": "P", "fdr": "FDR", "bonferroni": "P (Bonferroni)"}[het_test]
            face = st["errorbar.dense_color"]
            for edge, text in ((st["axes.label_color"], f"Heterogeneity {name} < {het_level:g}"),
                               ("none", f"Heterogeneity {name} ≥ {het_level:g}")):
                handles.append(Line2D([], [], linestyle="none", marker="o", markerfacecolor=face,
                                      markeredgecolor=edge, markeredgewidth=st["errorbar.linewidth"],
                                      markersize=st["scatter.size"]))
                texts.append(text)
        if handles:
            from gwaslab_agent.viz.layers.legend import draw_key

            draw_key(ax, handles, texts, name="significance", title=f"P ≤ {format_p(sig_level)} in", style=st)
        for axis in (ax.xaxis, ax.yaxis):  # effect sizes have long tick labels: few ticks, no overlap
            axis.set_major_locator(MaxNLocator(nbins=MAX_TICKS, steps=[1, 2, 2.5, 5, 10]))
        ax.set_xlabel(f"Per-allele effect size in {names[0]}")
        ax.set_ylabel(f"Per-allele effect size in {names[1]}")
    return fig
