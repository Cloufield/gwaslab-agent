"""Sample-level covariate distributions and PC score plots."""

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.layers.distribution import bar, histogram, series_style
from gwaslab_agent.viz.layers.legend import draw_key, register_key
from gwaslab_agent.viz.layers.scatter import scatter as scatter_layer
from gwaslab_agent.viz.layout.compose import Column, Grid, compose_grid
from gwaslab_agent.viz.layout.figure import figure_size
from gwaslab_agent.viz.layout.keys import Key
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.distribution import histogram_counts
from gwaslab_agent.viz.themes import resolve_style, style_context


def finish_figure(fig, style, *, out=None, title=None, xlabel=None, ylabel=None):
    """Set the user's ``title`` / ``xlabel`` / ``ylabel`` (``layout.titles``) and save ``fig``
    to ``out`` with the theme's ``save.*`` settings; return it."""
    from gwaslab_agent.viz.layout.save import save_figure
    from gwaslab_agent.viz.layout.titles import label_figure

    label_figure(fig, style, title=title, xlabel=xlabel, ylabel=ylabel)
    if out is not None:
        save_figure(fig, out, style)
    return fig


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

    row = [pc_panel(name, frame) for name, frame in panels]
    if group is not None:
        row[0].keys.append(_group_key(group))
    grid = Grid(rows=[row], columns=[Column(shared=False) for _ in panels], aspect=0.65,
                wspace=_column_wspace(style, len(panels)))
    with style_context(style):
        fig, _ = compose_grid(grid, style)
    return fig


def _group_key(group):
    """The ``group`` key of the first panel's handles, above the panels (figure wide)."""
    def draw(fig, ax, style, slot):
        handles, names = ax.get_legend_handles_labels()
        draw_key(ax, handles, names, name="group", title=group, span="figure", style=style)

    return Key(draw, slot="above")


#: Room between panels in font sizes: beside one (y tick labels and title) and between
#: stacked panels (x tick labels and title of the upper one, the title of the lower one).
COLUMN_GAP_EM = 6.0
ROW_GAP_EM = 6.0


def _gap(room_pt: float, span_pt: float, n: int) -> float:
    """GridSpec ``wspace`` / ``hspace`` (share of a mean panel) leaving ``room_pt`` between
    ``n`` panels sharing ``span_pt`` points."""
    return room_pt * n / max(span_pt - (n - 1) * room_pt, room_pt)


def _column_wspace(style, n):
    import matplotlib as mpl

    if n < 2:
        return None
    width_pt = figure_size(style)[0] * 72 * (mpl.rcParams["figure.subplot.right"] - mpl.rcParams["figure.subplot.left"])
    return _gap(COLUMN_GAP_EM * float(style["font.size"]), width_pt, n)


def _row_hspace(style, aspect, n):
    import matplotlib as mpl

    if n < 2:
        return None
    height_pt = (figure_size(style, aspect=aspect)[1] * 72
                 * (mpl.rcParams["figure.subplot.top"] - mpl.rcParams["figure.subplot.bottom"]))
    return _gap(ROW_GAP_EM * float(style["font.size"]), height_pt, n)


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

    rows = [[field_panel(field, kind)] for field, kind in fields.items()]
    if group is not None:
        rows[0][0].keys.append(_group_key(group))
    aspect = 0.55 * len(fields)
    grid = Grid(rows=rows, columns=[Column(shared=False)], aspect=aspect,
                hspace=_row_hspace(style, aspect, len(rows)))
    with style_context(style):
        fig, _ = compose_grid(grid, style)
    return fig


def covariate_heatmap(values, annotations, *, scale, label, style):
    """Draw a labeled QC matrix with per-cell counts."""
    from matplotlib.colors import LinearSegmentedColormap

    style = resolve_style(style)
    colors = style["sequential.colors"] if scale[0] == 0 else style["diverging.colors"]
    cmap = LinearSegmentedColormap.from_list("phenotype_qc", colors)
    drawn = []

    def draw(ax, style):
        artist = ax.imshow(values.to_numpy(float), vmin=scale[0], vmax=scale[1], cmap=cmap, aspect="auto")
        drawn.append(artist)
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

    def colorbar(fig, ax, style, slot):
        cax = ax.inset_axes(COLORBAR_BOX)
        fig.colorbar(drawn[0], cax=cax, label=label)
        register_key(ax, "scale", cax)

    panel = Panel(draw=draw, marks=False, keys=[Key(colorbar, slot="right")])
    with style_context(style):
        fig, _ = compose_grid(Grid(rows=[[panel]], columns=[Column(shared=False)], aspect=0.85), style)
    return fig


#: Colour bar of a QC matrix beside its right edge (axes fractions: left, bottom, width, height).
COLORBAR_BOX = (1.04, 0.0, 0.05, 1.0)
