"""Panel core grid: rows x columns of panels, x shared down columns, empty cells, letters."""

import matplotlib

matplotlib.use("Agg")

import pytest

from gwaslab_agent.viz.coords.region import RegionCoord
from gwaslab_agent.viz.layout.compose import Column, Grid, Stack, compose, compose_grid
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.themes import resolve_style, style_context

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

    from gwaslab_agent.viz.plots.manhattan_qq import plot_mqq

    rng = np.random.default_rng(0)
    n = 2000
    df = pd.DataFrame({"SNPID": [f"s{i}" for i in range(n)], "CHR": rng.integers(1, 4, n),
                       "POS": rng.integers(1, 10_000_000, n), "MLOG10P": rng.exponential(1, n)})
    df.loc[0, "MLOG10P"] = 12
    fig = plot_mqq(df, style_overrides={"font.panel_labels": "lower", "figure.side_ratio": 4.0})
    man, qq = fig.axes
    assert man.get_ylim() == qq.get_ylim()
    spec = man.get_subplotspec().get_gridspec()
    assert tuple(spec.get_width_ratios()) == (4.0, 1.0)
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


def test_row_coord_shares_category_rows():
    from gwaslab_agent.viz.coords.category import CategoryCoord

    st = resolve_style()
    coord = CategoryCoord.of([0, -1, -2], ["a", "b", "c"], (-2.5, 0.5), weights=["bold", "normal", "normal"])
    drawn = []
    grid = Grid(rows=[[Panel(draw=lambda ax, s: drawn.append(ax.get_ylim())),
                       Panel(draw=lambda ax, s: ax.set_ylim(-10, 10))]],
                columns=[Column(width_ratio=3.0), Column()], row_coords=[coord])
    with style_context(st):
        fig, axes = compose_grid(grid, st)
    left, right = axes[0]
    assert drawn == [(-2.5, 0.5)]  # set before drawing
    assert left.get_ylim() == right.get_ylim() == (-2.5, 0.5)  # and again after
    assert [t.get_text() for t in left.get_yticklabels()] == ["a", "b", "c"]
    assert left.get_yticklabels()[0].get_fontweight() == "bold"
    assert not right.spines["left"].get_visible()
    assert left.get_shared_y_axes().joined(left, right)


def test_row_coords_must_match_rows():
    from gwaslab_agent.viz.coords.category import CategoryCoord

    st = resolve_style()
    grid = Grid(rows=[[Panel()], [Panel()]], columns=[Column()],
                row_coords=[CategoryCoord.of([0], ["a"], (-1, 1))])
    with style_context(st), pytest.raises(ValueError, match="row_coords"):
        compose_grid(grid, st)


def test_unshared_column_keeps_each_x():
    st = resolve_style()
    grid = Grid(rows=[[Panel(draw=lambda ax, s: ax.set_xlim(0, 1))], [Panel(draw=lambda ax, s: ax.set_xlim(5, 9))]],
                columns=[Column(shared=False)])
    with style_context(st):
        fig, axes = compose_grid(grid, st)
    assert axes[0][0].get_xlim() == (0, 1) and axes[1][0].get_xlim() == (5, 9)
    assert not axes[0][0].get_shared_x_axes().joined(axes[0][0], axes[1][0])


def test_panel_heading_is_drawn_left():
    st = resolve_style()
    with style_context(st):
        fig, axes = compose(Stack([Panel(heading="Genes"), Panel()], COORD), st)
    assert axes[0].get_title(loc="left") == "Genes"
    assert axes[0].title.get_text() == ""
    assert axes[1].get_title(loc="left") == ""


def test_panels_declare_their_size():
    from dataclasses import replace

    from gwaslab_agent.viz.layout.compose import panel_sizes
    from gwaslab_agent.viz.layout.figure import figure_size

    st = resolve_style()
    # a 0.3-high panel above a square one: rows 0.3 and 1.0 of the width, figure 1.3
    grid = Grid(rows=[[replace(_panel(), aspect=0.3)], [replace(_panel(), aspect=1.0)]], columns=[Column(None)])
    assert panel_sizes(grid) == pytest.approx([0.3, 1.0])
    fig, axes = _draw(grid)
    assert list(axes[0][0].get_subplotspec().get_gridspec().get_height_ratios()) == pytest.approx([0.3, 1.0])
    assert tuple(fig.get_size_inches()) == pytest.approx(figure_size(st, aspect=1.3))
    # a square panel in a column a quarter of the width: a row 0.25 high
    two = Grid(rows=[[_panel(), replace(_panel(), aspect=1.0)]], columns=[Column(None, 3.0), Column(None, 1.0)])
    assert panel_sizes(two) == pytest.approx([0.25])
    # a row without a declared size, or a figure aspect given by the plot: the old rules
    assert panel_sizes(Grid(rows=[[_panel()], [replace(_panel(), aspect=1.0)]], columns=[Column(None)])) is None
    fig, _ = _draw(replace(grid, aspect=0.5))
    assert tuple(fig.get_size_inches()) == pytest.approx(figure_size(st, aspect=0.5))
