"""Forest plot: study estimates with 95% CIs and a fixed-effect summary per group.

L3 plot (ARCHITECTURE.md §3 L3 viz): prepare (:mod:`gwaslab_agent.viz.prepare.forest`) ->
layers (``errorbar``, ``reference_lines``) -> panel core: the estimates and the text column are
one grid row on the study rows (:class:`~gwaslab_agent.viz.coords.category.CategoryCoord`). The op is
:func:`gwaslab_agent.api.viz.plot_forest`.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import matplotlib as mpl
import numpy as np
import pandas as pd

from gwaslab_agent.viz.coords.category import CategoryCoord
from gwaslab_agent.viz.layers.errorbar import errorbar
from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.forest import forest_rows
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

#: y of the column header row (study rows start at 0 and go down).
HEADER_Y = 1.0
STUDY_HEADER = "Study"
GROUP_HEADER = "Group / study"


def _fmt_p(p: float) -> str:
    if not np.isfinite(p):
        return "NA"
    if p < 1e-300:
        return "< 1e-300"
    return f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}"


def _layout(rows: pd.DataFrame, show_groups: bool) -> pd.DataFrame:
    """Add ``Y`` (top row = largest) and return text rows: group headers and Q lines."""
    y = 0.0
    ys = np.zeros(len(rows))
    extra = []
    for name, g in rows.groupby("GROUP", sort=False):
        if show_groups:
            extra.append({"Y": y, "TEXT": str(name), "KIND": "group"})
            y += 1
        for idx in g.index:
            ys[rows.index.get_loc(idx)] = y
            y += 1
        summ = g.loc[g["SUMMARY"]]
        if len(summ) and summ["Q_DF"].iloc[0] > 0:
            r = summ.iloc[0]
            extra.append({"Y": y, "TEXT": f"Q = {r['Q']:.2f}, df = {int(r['Q_DF'])}, "
                                          f"P = {_fmt_p(r['Q_P'])}, I² = {r['I2']:.1f}%", "KIND": "het"})
            y += 1
        y += 0.5
    rows = rows.assign(Y=-ys)
    extra_df = pd.DataFrame(extra, columns=["Y", "TEXT", "KIND"])
    extra_df["Y"] = -extra_df["Y"]
    return rows, extra_df


def plot_forest(data: pd.DataFrame, *, study_col: str, beta_col: str = "beta", se_col: str = "se",
                group_col: Optional[str] = None, meta: bool = True, ratio: bool = True,
                style: Union[str, Style] = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None):
    """Draw the forest plot.

    Parameters
    ----------
    data : DataFrame
        One row per study.
    study_col, beta_col, se_col : str
        Study label, effect (log scale when ``ratio``) and standard error columns.
    group_col : str, optional
        Column splitting studies into groups, each with its own summary.
    meta : bool
        Add the fixed-effect summary and Cochran's Q per group.
    ratio : bool
        Show exp(effect) (odds ratios) with the reference at 1; otherwise
        the effect itself with the reference at 0.
    style, style_overrides
        Theme and dotted style keys (:func:`gwaslab_agent.viz.themes.resolve_style`); colours,
        text-column width and decimals are ``forest.*``.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    rows = forest_rows(data, study_col=study_col, beta_col=beta_col, se_col=se_col,
                       group_col=group_col, meta=meta)
    rows, extra = _layout(rows, show_groups=group_col is not None)
    t = np.exp if ratio else (lambda v: v)
    rows = rows.assign(EST=t(rows["BETA"]), LO=t(rows["CI_L"]), HI=t(rows["CI_U"]))
    rows = rows.assign(ERR_L=rows["EST"] - rows["LO"], ERR_H=rows["HI"] - rows["EST"])
    n_lines = len(rows) + len(extra)
    fo = st.section("forest")
    study_colour = fo["study_color"] or st["palette"][0]
    summary_colour = fo["summary_color"] or st["palette"][1 % len(st["palette"])]
    d = int(fo["decimals"])
    labels = pd.concat([rows[["Y", "LABEL"]].rename(columns={"LABEL": "TEXT"}), extra[["Y", "TEXT"]]])
    bold = set(rows.loc[rows["SUMMARY"], "Y"]) | set(extra.loc[extra["KIND"] == "group", "Y"])
    coord = CategoryCoord.of(labels["Y"].to_numpy(), labels["TEXT"].tolist(),
                             (min(labels["Y"]) - 0.7, HEADER_Y + 0.7),
                             weights=["bold" if y in bold else "normal" for y in labels["Y"]], tick_length=0)

    def draw_estimates(ax, st):
        studies = rows.loc[~rows["SUMMARY"]]
        # marker area proportional to the inverse-variance weight (WEIGHT: 1 = heaviest of the group)
        biggest = float(st["errorbar.weight_size"])
        sizes = np.maximum(biggest * np.sqrt(studies["WEIGHT"].fillna(0).to_numpy(float)), st["scatter.size"])
        edge = st["axes.label_color"]
        errorbar(ax, studies, {**st.section("errorbar"), **st.section("scatter"), "color": study_colour,
                               "marker": "s", "edgecolor": edge, "edgewidth": st["errorbar.linewidth"]},
                 x="EST", y="Y", xerr=("ERR_L", "ERR_H"), sizes=sizes)
        from matplotlib.patches import Polygon

        th = st.section("thresholds")
        for group, r in rows.loc[rows["SUMMARY"]].set_index("GROUP").iterrows():
            ax.add_patch(Polygon([(r["LO"], r["Y"]), (r["EST"], r["Y"] + 0.3), (r["HI"], r["Y"]),
                                  (r["EST"], r["Y"] - 0.3)], closed=True, facecolor=summary_colour,
                                 edgecolor=edge, linewidth=st["errorbar.linewidth"], zorder=3))
            # the pooled estimate across the rows of its group
            top = float(rows.loc[rows["GROUP"] == group, "Y"].max())
            ax.vlines(r["EST"], r["Y"], top + 0.5, colors=summary_colour, linestyles=th["suggestive_linestyle"],
                      linewidth=th["linewidth"], zorder=1)
        reference_lines(ax, None, th, x=[1.0 if ratio else 0.0])
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Odds ratio (95% CI)" if ratio else "Effect size (95% CI)")
        # column header of the labels
        ax.annotate(GROUP_HEADER if group_col is not None else STUDY_HEADER, (0, HEADER_Y),
                    xycoords=ax.get_yaxis_transform(), xytext=(-mpl.rcParams["ytick.major.pad"], 0),
                    textcoords="offset points", ha="right", va="center", fontweight="bold")

    def draw_table(ax, st):
        ax.axis("off")
        ax.text(0.0, HEADER_Y, "OR [95% CI]" if ratio else "Effect [95% CI]", va="center", ha="left",
                fontweight="bold")
        for _, r in rows.iterrows():
            ax.text(0.0, r["Y"], f"{r['EST']:.{d}f} [{r['LO']:.{d}f}, {r['HI']:.{d}f}]", va="center", ha="left",
                    fontweight="bold" if r["SUMMARY"] else "normal")

    grid = Grid(rows=[[Panel(draw=draw_estimates, marks=False), Panel(draw=draw_table, marks=False)]],
                columns=[Column(width_ratio=1.0), Column(width_ratio=float(fo["table_width"]))],
                row_coords=[coord], wspace=0.05, aspect=min(2.0, 0.06 * n_lines + 0.12))
    with style_context(st):
        fig, _ = compose_grid(grid, st)
    return fig
