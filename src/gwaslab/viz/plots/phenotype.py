"""Sample-level covariate distributions and PC score plots."""

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.viz.layers.distribution import bar, histogram, series_style
from gwaslab.viz.layers.legend import draw_key
from gwaslab.viz.layers.scatter import scatter as scatter_layer
from gwaslab.viz.layout.compose import Column, Grid, compose_grid
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.prepare.distribution import histogram_counts
from gwaslab.viz.themes import resolve_style, style_context


def _groups(frame, group):
    if group is None:
        return pd.Series("All", index=frame.index)
    if group not in frame:
        raise InputError(f"Unknown grouping field {group}")
    return frame[group].astype("string").fillna("(missing)")


def pc_scatter(panels, x, y, group, style, *, axis_labels=None):
    """Draw PC scores on common axes with the same category colors in each panel."""
    if x == y:
        raise InputError("Select two different PC axes")
    cohort = panels[0][1]
    labels = sorted(_groups(cohort, group).unique())
    xlabel, ylabel = axis_labels or (x, y)
    style = resolve_style(style)
    palette = style["palette"]
    scatter_style = style.section("scatter")
    first = []

    def pc_panel(name, frame):
        def draw(ax, style):
            if first:  # one PC scale across the cohort panels
                ax.sharex(first[0])
                ax.sharey(first[0])
            else:
                first.append(ax)
            groups = _groups(frame, group)
            valid = frame[[x, y]].notna().all(axis=1)
            for i, label in enumerate(labels):
                rows = frame.loc[valid & groups.eq(label)]
                scatter_layer(
                    ax,
                    rows,
                    scatter_style,
                    x=x,
                    y=y,
                    label=label,
                    colors=[palette[i % len(palette)]],
                    keep_empty=group is not None,
                )
            ax.set(
                xlabel=xlabel,
                ylabel=ylabel,
                title=f"{name} · N={valid.sum()}\nMissing PCs={len(frame) - valid.sum()}",
            )

        return Panel(draw=draw, marks=False)

    grid = Grid(rows=[[pc_panel(name, frame) for name, frame in panels]],
                columns=[Column(shared=False) for _ in panels], aspect=0.65)
    with style_context(style):
        fig, axes = compose_grid(grid, style)
        if group is not None:
            handles, names = axes[0][0].get_legend_handles_labels()
            draw_key(axes[0][0], handles, names, name="group", title=group, span="figure", style=style)
        fig.set_layout_engine("constrained")
    return fig


def covariate_distributions(frame, fields, group, style, proportions=False):
    """Draw quantitative histograms or categorical counts with consistent group colors."""
    style = resolve_style(style)
    groups = _groups(frame, group)
    labels = sorted(groups.unique())

    def field_panel(field, kind):
        def draw(ax, style):
            observed = frame[field].dropna()
            if kind == "quantitative":
                edges = np.histogram_bin_edges(observed.to_numpy(float), bins=20)
                for i, label in enumerate(labels):
                    values = observed.loc[groups.loc[observed.index].eq(label)]
                    histogram(ax, histogram_counts(values, edges), series_style(style, i), label=label)
            else:
                values = frame[field].astype("string").fillna("(missing)")
                levels = values.unique()
                positions = np.arange(len(levels))
                width = style["distribution.group_width"] / max(len(labels), 1)
                for i, label in enumerate(labels):
                    counts = values[groups.eq(label)].value_counts().reindex(levels, fill_value=0)
                    if proportions:
                        counts = counts / counts.sum()
                    bars = pd.DataFrame({"x": positions + (i - (len(labels) - 1) / 2) * width,
                                         "count": counts.to_numpy()})
                    bar(ax, bars, series_style(style, i), position="x", value="count", width=width, label=label)
                ax.set_xticks(positions, levels)
            ylabel = "Fraction within group" if proportions and kind == "categorical" else "Individuals"
            ax.set(
                xlabel=field, ylabel=ylabel, title=f"N={len(observed)} · Missing={len(frame) - len(observed)}"
            )
        return Panel(draw=draw, marks=False)

    grid = Grid(rows=[[field_panel(field, kind)] for field, kind in fields.items()],
                columns=[Column(shared=False)], aspect=0.55 * len(fields))
    with style_context(style):
        fig, axes = compose_grid(grid, style)
        if group is not None:
            handles, names = axes[0][0].get_legend_handles_labels()
            draw_key(axes[0][0], handles, names, name="group", title=group, span="figure", style=style)
        fig.set_layout_engine("constrained")
    return fig


def covariate_heatmap(values, annotations, *, scale, label, style):
    """Draw a labeled QC matrix with per-cell counts."""
    from matplotlib.colors import LinearSegmentedColormap

    style = resolve_style(style)
    colors = style["sequential.colors"] if scale[0] == 0 else style["diverging.colors"]
    cmap = LinearSegmentedColormap.from_list("phenotype_qc", colors)
    with style_context(style):
        fig, (ax,) = make_figure(style, aspect=0.85)
        artist = ax.imshow(values.to_numpy(float), vmin=scale[0], vmax=scale[1], cmap=cmap, aspect="auto")
        ax.set_xticks(range(len(values.columns)), values.columns, rotation=45, ha="right")
        ax.set_yticks(range(len(values)), values.index)
        for i, j in np.ndindex(values.shape):
            number = values.iat[i, j]
            intensity = cmap(artist.norm(number))
            luminance = np.dot(intensity[:3], [0.299, 0.587, 0.114])
            color = (
                style["axes.label_color"] if pd.isna(number) or luminance > 0.5 else style["figure.facecolor"]
            )
            ax.text(j, i, annotations.iat[i, j], ha="center", va="center", color=color)
        fig.colorbar(artist, ax=ax, label=label)
        fig.set_layout_engine("constrained")
    return fig
