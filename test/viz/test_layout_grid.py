"""Panel core grid: rows x columns of panels, x shared down columns, empty cells, letters."""

import matplotlib

matplotlib.use("Agg")

import pytest

from gwaslab.viz.coords.region import RegionCoord
from gwaslab.viz.layout.compose import Column, Grid, Stack, compose, compose_grid
from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.themes import resolve_style, style_context

COORD = RegionCoord(7, 1_000_000, 2_000_000)


def _panel(ratio=1.0, own_x=None):
    def draw(ax, style):
        if own_x is not None:
            ax.set_xlim(*own_x)
        ax.plot([0, 1], [0, 1])

    return Panel(draw=draw, height_ratio=ratio)


def _draw(grid):
    st = resolve_style()
    with style_context(st):
        return compose_grid(grid, st)


def test_grid_cells_columns_and_ratios():
    rows = [[_panel(2.0), _panel(own_x=(0, 5))], [_panel(1.0), None], [_panel(1.0), _panel(3.0, own_x=(0, 5))]]
    fig, axes = _draw(Grid(rows=rows, columns=[Column(COORD, 3.0), Column(None, 1.0)], wspace=0.2))
    assert axes[1][1] is None and len(fig.axes) == 5
    spec = axes[0][0].get_subplotspec().get_gridspec()
    assert list(spec.get_height_ratios()) == [2.0, 1.0, 3.0]  # largest ratio in each row
    assert list(spec.get_width_ratios()) == [3.0, 1.0]
    left = [axes[r][0] for r in range(3)]
    assert all(a.get_xlim() == (1_000_000, 2_000_000) for a in left)  # the column's coordinate
    assert axes[0][1].get_shared_x_axes().joined(axes[0][1], axes[2][1])  # x shared down the column
    assert not axes[0][0].get_shared_x_axes().joined(axes[0][0], axes[0][1])  # not across columns
    fig.canvas.draw()
    shown = [any(t.get_visible() and t.get_text() for t in a.get_xticklabels()) for a in left]
    assert shown == [False, False, True]  # tick labels on the bottom panel of the coordinate column only
    assert axes[0][1].get_xlim() == (0, 5)  # a column without coordinate keeps the panel's own x


def test_grid_rows_must_match_columns():
    with pytest.raises(ValueError):
        _draw(Grid(rows=[[_panel()]], columns=[Column(COORD), Column(None)]))
    with pytest.raises(ValueError):
        _draw(Grid(rows=[[None]], columns=[Column(COORD)]))


def test_panel_letters_row_by_row():
    st = resolve_style(overrides={"font.panel_labels": "lower"})
    with style_context(st):
        fig, axes = compose_grid(Grid(rows=[[_panel(), _panel()], [_panel(), None]],
                                      columns=[Column(COORD), Column(None)], panel_letters=True), st)
    letters = [[t.get_text() for t in a.texts] for a in (axes[0][0], axes[0][1], axes[1][0])]
    assert letters == [["a"], ["b"], ["c"]]


def test_stack_is_one_column_grid():
    st = resolve_style()
    with style_context(st):
        fig, axes = compose(Stack([_panel(2.0), _panel()], COORD), st)
    assert len(axes) == 2 and axes[0].get_shared_x_axes().joined(axes[0], axes[1])
    spec = axes[0].get_subplotspec().get_gridspec()
    assert list(spec.get_height_ratios()) == [2.0, 1.0] and spec.ncols == 1


def test_mqq_is_a_grid_row(tmp_path):
    import numpy as np
    import pandas as pd

    from gwaslab.viz.plots.manhattan_qq import WIDTH_RATIOS, plot_mqq

    rng = np.random.default_rng(0)
    n = 2000
    df = pd.DataFrame({"SNPID": [f"s{i}" for i in range(n)], "CHR": rng.integers(1, 4, n),
                       "POS": rng.integers(1, 10_000_000, n), "MLOG10P": rng.exponential(1, n)})
    df.loc[0, "MLOG10P"] = 12
    fig = plot_mqq(df, style_overrides={"font.panel_labels": "lower"})
    man, qq = fig.axes
    assert man.get_ylim() == qq.get_ylim()
    spec = man.get_subplotspec().get_gridspec()
    assert tuple(spec.get_width_ratios()) == WIDTH_RATIOS
    assert [t.get_text() for t in man.texts if t.get_text() in "ab"] == ["a"]
    assert man.xaxis.label.get_text() == "Chromosome"


def test_top_row_labels_need_no_row_gap():
    st = resolve_style()
    long = ["A_VERY_LONG_GENE_NAME"]

    def gap(panels):
        with style_context(st):
            fig, axes = compose(Stack(panels, COORD), st)
        return axes[0].get_subplotspec().get_gridspec().hspace

    top = Panel(draw=lambda ax, s: None, labels=long)
    assert gap([top, _panel()]) == st["figure.panel_hspace"]  # in the top margin
    low = Panel(draw=lambda ax, s: None, labels=long)
    assert gap([_panel(), low]) > st["figure.panel_hspace"]  # in the gap above the lower panel
