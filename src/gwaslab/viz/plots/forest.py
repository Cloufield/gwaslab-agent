"""Forest plot: study estimates with 95% CIs and a fixed-effect summary per group.

L3 plot (ARCHITECTURE.md §3 L3 viz): prepare (:mod:`gwaslab.viz.prepare.forest`) ->
layers (``errorbar``, ``reference_lines``) -> layout. The op is
:func:`gwaslab.api.viz.plot_forest`.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd

from gwaslab.viz.layers.errorbar import errorbar
from gwaslab.viz.layers.regression import reference_lines
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.prepare.forest import forest_rows
from gwaslab.viz.themes import Style, resolve_style, style_context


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
                style: Union[str, Style] = "academic", style_overrides: Optional[Dict[str, Any]] = None):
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
        Theme and dotted style keys (:func:`gwaslab.viz.themes.resolve_style`).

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
    palette = st["palette"]
    with style_context(st):
        fig, (ax, ax_txt) = make_figure(st, ncols=2, width_ratios=[3, 1], wspace=0.05,
                                        aspect=min(2.0, 0.06 * n_lines + 0.12))
        studies = rows.loc[~rows["SUMMARY"]]
        sizes = st["scatter.size"] + (st["highlight.lead_size"] - st["scatter.size"]) * np.sqrt(studies["WEIGHT"])
        errorbar(ax, studies, {**st.section("errorbar"), **st.section("scatter"), "color": palette[0],
                               "marker": "s"},
                 x="EST", y="Y", xerr=("ERR_L", "ERR_H"), sizes=sizes)
        from matplotlib.patches import Polygon

        for _, r in rows.loc[rows["SUMMARY"]].iterrows():
            ax.add_patch(Polygon([(r["LO"], r["Y"]), (r["EST"], r["Y"] + 0.3), (r["HI"], r["Y"]),
                                  (r["EST"], r["Y"] - 0.3)], closed=True, facecolor=palette[1],
                                 edgecolor="none", zorder=3))
        reference_lines(ax, None, st.section("thresholds"), x=[1.0 if ratio else 0.0])
        labels = pd.concat([rows[["Y", "LABEL"]].rename(columns={"LABEL": "TEXT"}), extra[["Y", "TEXT"]]])
        ax.set_yticks(labels["Y"].to_numpy(), labels["TEXT"].tolist())
        weight = {**{y: "normal" for y in labels["Y"]},
                  **{y: "bold" for y in rows.loc[rows["SUMMARY"], "Y"]},
                  **{y: "bold" for y in extra.loc[extra["KIND"] == "group", "Y"]}}
        for tick, yv in zip(ax.get_yticklabels(), labels["Y"]):
            tick.set_fontweight(weight[yv])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_ylim(min(labels["Y"]) - 0.7, 0.7)
        ax.set_xlabel("Odds ratio (95% CI)" if ratio else "Effect size (95% CI)")
        ax_txt.set_ylim(ax.get_ylim())
        ax_txt.axis("off")
        for _, r in rows.iterrows():
            ax_txt.text(0.0, r["Y"], f"{r['EST']:.2f} [{r['LO']:.2f}, {r['HI']:.2f}]", va="center", ha="left",
                        fontweight="bold" if r["SUMMARY"] else "normal")
    return fig
