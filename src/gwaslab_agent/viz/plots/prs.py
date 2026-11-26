"""Individual score distributions, in-sample discrimination and adjusted effects."""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import LogLocator, NullFormatter, PercentFormatter, StrMethodFormatter

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.viz.layers.distribution import bar, histogram, series_style
from gwaslab_agent.viz.layers.errorbar import errorbar
from gwaslab_agent.viz.layers.legend import draw_key
from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layout.figure import MM_PER_INCH, make_figure
from gwaslab_agent.viz.prepare.distribution import histogram_counts
from gwaslab_agent.viz.themes import style_context


def _require_plot_fields(data, fields):
    missing = set(fields) - set(data)
    if missing or data.empty:
        raise InputError(f"Empty PRS plot input or missing fields: {sorted(missing)}")


def _key(ax, name, style, title=None):
    handles, labels = ax.get_legend_handles_labels()
    draw_key(ax, handles, labels, name=name, style=style, title=title)


def _colors(names, style):
    palette = style["palette"]
    return {name: palette[i % len(palette)] for i, name in enumerate(dict.fromkeys(names))}


def _fit_tick_labels(ax):
    renderer = ax.figure._get_renderer()
    labels = ax.get_xticklabels()
    boxes = [label.get_window_extent(renderer) for label in labels]
    if any(left.x1 + 2 > right.x0 for left, right in zip(boxes, boxes[1:])):
        for label in labels:
            label.set_rotation(90)
            label.set_ha("center")


def draw_prs_distribution(data, score, group, bins, style):
    _require_plot_fields(data, [score] if group is None else [score, group])
    if bins < 1:
        raise UsageError("bins must be positive")
    values = pd.to_numeric(data[score].replace(["NA", ".", ""], np.nan), errors="raise").dropna()
    if values.empty or not np.isfinite(values).all():
        raise InputError("Distribution requires observed finite scores")
    edges = np.histogram_bin_edges(values, bins=bins)
    with style_context(style):
        fig, (ax,) = make_figure(style)
        series = [(score, values)] if group is None else values.groupby(data[group], sort=False, observed=True)
        for i, (name, x) in enumerate(series):
            histogram(ax, histogram_counts(x, edges), series_style(style, i), label=str(name))
        ax.set(xlabel=score, ylabel="Individuals")
        if group is not None:
            _key(ax, "group", style, group)
    return fig


def _curve_auc(curve):
    from scipy.integrate import trapezoid

    fpr, tpr = curve.FPR.to_numpy(float), curve.TPR.to_numpy(float)
    auc = float(trapezoid(tpr, fpr))
    if (not np.array_equal([fpr[0], tpr[0], fpr[-1], tpr[-1]], [0, 0, 1, 1])
            or (np.diff(fpr) < 0).any() or (np.diff(tpr) < 0).any()
            or not np.allclose(curve.AUC, auc, atol=0.0005, rtol=0)):
        raise InputError("ROC requires ordered points from (0,0) to (1,1) with a matching AUC")
    return auc


def draw_prs_roc(data, style):
    _require_plot_fields(data, ["TRAIT", "SCORE", "MODEL", "FPR", "TPR", "AUC"])
    colors = _colors(zip(data.TRAIT, data.SCORE), style)
    baseline_styles = ["--", (0, (5, 2)), (0, (2, 2)), (0, (5, 2, 1, 2))]
    baseline_index = 0
    with style_context(style):
        fig, (ax,) = make_figure(style, aspect=0.85)
        for trait, rows in data.groupby("TRAIT", sort=False):
            baselines = {}
            for score, curve in rows.loc[rows.MODEL == "baseline"].groupby("SCORE", sort=False):
                auc = _curve_auc(curve)
                key = curve[["FPR", "TPR"]].to_numpy(dtype="float64").tobytes()
                if key not in baselines:
                    baselines[key] = (curve, auc, [])
                baselines[key][2].append(str(score))
            for curve, auc, names in baselines.values():
                label = "baseline" if len(baselines) == 1 else "baseline (" + ", ".join(names) + ")"
                ax.plot(curve.FPR, curve.TPR, color=style["thresholds.color"],
                        linestyle=baseline_styles[baseline_index % len(baseline_styles)],
                        linewidth=style["thresholds.linewidth"], label=f"{trait} · {label} ({auc:.3f})")
                baseline_index += 1
            for score, curve in rows.loc[rows.MODEL == "full"].groupby("SCORE", sort=False):
                ax.plot(curve.FPR, curve.TPR, color=colors[trait, score], linewidth=style["axes.linewidth"],
                        label=f"{trait} · {score} ({_curve_auc(curve):.3f})")
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="False positive rate", ylabel="True positive rate", aspect="equal")
        _key(ax, "model", style, "In-sample AUC")
    return fig


def _effect_scale(data):
    if data.TYPE.nunique() != 1:
        raise InputError("Select one phenotype type for a common effect scale")
    return "Odds ratio" if data.TYPE.iloc[0] == "binary" else "Beta"


def _effect_axis(ax, label, axis, style):
    ratio = label == "Odds ratio"
    if ratio:
        ax.set(**{axis + "scale": "log"})
        scale = ax.xaxis if axis == "x" else ax.yaxis
        scale.set_major_locator(LogLocator(base=10, subs=(1., 2., 5.)))
        scale.set_major_formatter(StrMethodFormatter("{x:g}"))
        scale.set_minor_formatter(NullFormatter())
    reference_lines(ax, None, style.section("thresholds"), **{axis: [float(ratio)]})


def _effect_points(ax, points, position, color, style, *, horizontal=False, label=None):
    points = points.dropna(subset=["EFFECT"]).assign(
        ERR_L=lambda p: p.EFFECT - p.CI_L, ERR_U=lambda p: p.CI_U - p.EFFECT)
    section = {**style.section("scatter"), **style.section("errorbar"), "color": color}
    errors = ("ERR_L", "ERR_U")
    if horizontal:
        errorbar(ax, points, section, x="EFFECT", y=position, xerr=errors, label=label)
    else:
        errorbar(ax, points, section, x=position, y="EFFECT", yerr=errors, label=label)


def _quantile_ticks(data):
    bounds = ["Q_LOW", "Q_HIGH"]
    has_bounds = all(c in data for c in bounds)
    fields = ["GROUP", "REF"] + (bounds if has_bounds else [])
    ticks = data[fields].drop_duplicates().sort_values("GROUP")
    if ticks.GROUP.duplicated().any() or ticks.REF.nunique() != 1:
        raise InputError("Select quantiles with the same percentile groups and reference group")
    labels = []
    for row in ticks.itertuples():
        label = f"{100*row.Q_LOW:g}–{100*row.Q_HIGH:g}%" if has_bounds else str(row.GROUP)
        labels.append(label + ("\n(ref.)" if row.GROUP == row.REF else ""))
    return ticks.GROUP, labels


def _case_ratios(data, traits):
    if not traits or len(traits) != 2 or traits[0] == traits[1]:
        raise UsageError("Specify two distinct numerator and denominator phenotypes in ratio_traits")
    _require_plot_fields(data, ["LOWER", "UPPER", "N_CASE"])
    for score, subset in data.groupby("SCORE", sort=False):
        pair = subset.loc[subset.TRAIT.isin(traits)]
        if set(pair.TRAIT) != set(traits) or (pair.TYPE != "binary").any():
            raise InputError("Case count ratios require both binary traits for each score")
        a, b = [pair.loc[pair.TRAIT == t].set_index("GROUP").sort_index() for t in traits]
        if (not a.index.is_unique or not b.index.is_unique or not a.index.equals(b.index)
                or not np.array_equal(a[["LOWER", "UPPER"]], b[["LOWER", "UPPER"]])):
            raise InputError(f"Case count ratios require matching score boundaries for {score}")
        yield f"{score} · {traits[0]}/{traits[1]}", a.N_CASE.div(b.N_CASE.where(b.N_CASE != 0))


def _group_offset(index, count):
    return 0.45 * ((index + 0.5) / count - 0.5)


def draw_prs_quantiles(data, metric, ratio_traits, style):
    _require_plot_fields(data, ["TRAIT", "TYPE", "SCORE", "GROUP", "REF"])
    if metric == "case_ratio" and ratio_traits:
        data = data.loc[data.TRAIT.isin(ratio_traits)]
        _require_plot_fields(data, ["N_CASE"])
    ticks, labels = _quantile_ticks(data)
    with style_context(style):
        fig, (ax,) = make_figure(style)
        line = dict(marker=style["scatter.marker"], markersize=style["scatter.size"], linewidth=style["axes.linewidth"])
        if metric == "case_ratio":
            n_scores = data.SCORE.nunique()
            for i, (label, ratio) in enumerate(_case_ratios(data, ratio_traits)):
                ax.plot(ratio.index + _group_offset(i, n_scores), ratio, label=label, **line)
            ylabel = "Case count ratio"
        else:
            _require_plot_fields(data, [metric.upper()])
            if metric == "effect":
                _require_plot_fields(data, ["CI_L", "CI_U"])
                ylabel = _effect_scale(data)
            else:
                if (data.TYPE != "binary").any():
                    raise InputError("Case proportions require binary traits")
                ylabel = {"case_fraction": "Cases among group members", "case_share": "Share of all cases"}[metric]
                ax.yaxis.set_major_formatter(PercentFormatter(1))
            series = data.groupby(["TRAIT", "SCORE"], sort=False, observed=True)
            for i, ((trait, score), points) in enumerate(series):
                offset = _group_offset(i, series.ngroups)
                points = points.sort_values("GROUP").assign(X=lambda p: p.GROUP + offset)
                color = style["palette"][i % len(style["palette"])]
                label = f"{trait} · {score}"
                if metric == "effect":
                    ax.plot(points.X, points.EFFECT, color=color, linewidth=line["linewidth"], label=label)
                    _effect_points(ax, points, "X", color, style)
                else:
                    ax.plot(points.X, points[metric.upper()], color=color, label=label, **line)
        if metric == "effect":
            # Autoscale intervals in data coordinates before switching to a log axis.
            _effect_axis(ax, ylabel, "y", style)
        ax.set_xticks(ticks, labels)
        xlabel = "Score percentile" if {"Q_LOW", "Q_HIGH"}.issubset(data) else "Score quantile group"
        ax.set(xlabel=xlabel, ylabel=ylabel)
        _fit_tick_labels(ax)
        _key(ax, "series", style)
    return fig


def _comparison_heatmap(fig, ax, table, label, style):
    cmap = LinearSegmentedColormap.from_list("prs", style["sequential.colors"])
    cmap.set_bad(style["heatmap.grid_color"])
    im = ax.imshow(table.to_numpy(dtype=float), aspect="auto", cmap=cmap, interpolation="nearest")
    ax.set_xticks(range(len(table.columns)), table.columns)
    ax.set_yticks(range(len(table.index)), table.index)
    _fit_tick_labels(ax)
    position = style["colorbar.position"]
    if position == "none":
        return
    rect = ax.get_position()
    width = min(1., style["colorbar.length"] / (rect.width * fig.get_figwidth() * MM_PER_INCH))
    height_inches = rect.height * fig.get_figheight()
    height = style["colorbar.thickness"] / (height_inches * MM_PER_INCH)
    gap = (2 * style["font.size"] + 4) / (72 * height_inches)
    if position == "inside":
        band = min(.7, gap + height + style["font.size"] / (72 * height_inches))
        bottom, top = ax.get_ylim()
        ax.set_ylim(bottom, top - (bottom - top) * band / (1 - band))
        y = 1 - height - style["font.size"] / (72 * height_inches)
    else:
        y = 1 + gap
    cax = ax.inset_axes([1 - width, y, width, height])
    cax.set_gid("gl-key:colorbar")
    bar = fig.colorbar(im, cax=cax, orientation="horizontal")
    bar.ax.set_title(label, fontsize=style["font.size"])
    bar.outline.set_linewidth(style["axes.linewidth"])


def draw_prs_comparison(data, kind, metric, best_by, ascending, style):
    fields = ["TRAIT", "TYPE", "SCORE", metric] + ([best_by] if best_by else [])
    _require_plot_fields(data, fields)
    rows = data.dropna(subset=[metric])
    if best_by:
        rows = rows.dropna(subset=[best_by]).sort_values(best_by, ascending=ascending, kind="stable")
        rows = rows.drop_duplicates("TRAIT")
    if rows.empty:
        raise InputError("No finite metrics to compare")
    ylabel = _effect_scale(rows) if metric == "EFFECT" else metric
    colors = _colors(data.SCORE, style)
    with style_context(style):
        aspect = max(.45, .1 * len(rows)) if kind == "effect" else None
        fig, (ax,) = make_figure(style, aspect=aspect)
        labels = rows.TRAIT.astype("string") + " · " + rows.SCORE.astype("string")
        if kind == "heatmap":
            table = rows.pivot(index="TRAIT", columns="SCORE", values=metric)
            axes_rows = rows if best_by else data
            table = table.reindex(index=axes_rows.TRAIT.unique(), columns=axes_rows.SCORE.unique())
            _comparison_heatmap(fig, ax, table, ylabel, style)
        elif kind == "bar":
            bar(ax, rows.assign(position=np.arange(len(rows))),
                {**series_style(style), "color": rows.SCORE.map(colors)}, position="position", value=metric)
            ax.set_xticks(np.arange(len(rows)), labels)
            _fit_tick_labels(ax)
            ax.set_ylabel(ylabel)
        else:
            if metric != "EFFECT":
                raise UsageError("Effect confidence intervals require metric=EFFECT")
            _require_plot_fields(rows, ["CI_L", "CI_U"])
            rows = rows.assign(Y=np.arange(len(rows)))
            for score, points in rows.groupby("SCORE", sort=False):
                _effect_points(ax, points, "Y", colors[score], style, horizontal=True)
            ax.set_yticks(rows.Y, labels)
            ax.set_ylim(len(rows) - .5, -.5)
            _effect_axis(ax, ylabel, "x", style)
            ax.set_xlabel(ylabel + " (95% CI)")
    return fig
