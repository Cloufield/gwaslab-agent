"""Credible-set PIP plot: one shape and colour per set, grey non-set points, legend placement."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_hex

from gwaslab.viz.plots.credible_sets import LEGEND_TITLE, draw_pipcs, pip_legend, plot_pipcs
from gwaslab.viz.prepare.credible_sets import pip_points
from gwaslab.viz.themes import resolve_style


def _pipcs():
    pos = np.arange(1_000_000, 1_100_000, 1000)
    cs = np.zeros(len(pos), int)
    cs[10:13], cs[50:54] = 1, 2
    return pd.DataFrame({"CHR": 1, "POS": pos, "PIP": np.where(cs > 0, 0.5, 0.01), "CREDIBLE_SET_INDEX": cs,
                         "LOCUS": "L1"})


def _marker(coll):
    """Marker name of a scatter collection, by comparing its path with each marker's."""
    from matplotlib.markers import MarkerStyle

    verts = coll.get_paths()[0].vertices
    for name in ("o", "^", "s", "D", "v", "P", "x"):
        m = MarkerStyle(name)
        ref = m.get_path().transformed(m.get_transform()).vertices
        if ref.shape == verts.shape and np.allclose(ref, verts):
            return name
    return None


def test_sets_get_own_shape_and_colour():
    st = resolve_style()
    fig = plot_pipcs(_pipcs(), locus="L1")
    ax = fig.axes[0]
    by_colour = {to_hex(c.get_facecolors()[0]): c for c in ax.collections}
    pal, shapes = st["palette"], st["credible_sets.markers"]
    assert _marker(by_colour[to_hex(pal[0])]) == shapes[0]
    assert _marker(by_colour[to_hex(pal[1])]) == shapes[1]
    other = by_colour[to_hex(st["ld.missing_color"])]
    assert _marker(other) == st["credible_sets.other_marker"]
    edge = by_colour[to_hex(pal[0])]
    assert to_hex(edge.get_edgecolors()[0]) == to_hex(st["credible_sets.edgecolor"])
    assert edge.get_linewidths()[0] == st["credible_sets.edgewidth"]
    plt.close(fig)


def test_legend_row_above_standalone_and_beside_in_panels():
    fig = plot_pipcs(_pipcs(), locus="L1")
    ax = fig.axes[0]
    leg = ax.get_legend()
    assert [t.get_text() for t in leg.get_texts()] == [LEGEND_TITLE, "#1", "#2"]
    fig.canvas.draw()
    assert leg.get_window_extent().y0 >= ax.get_window_extent().y1 - 1  # above the axes
    plt.close(fig)

    pts, _ = pip_points(_pipcs(), locus="L1")
    fig, ax = plt.subplots()
    draw_pipcs(ax, pts, resolve_style())
    pip_legend(ax, pts, "right")
    leg = ax.get_legend()
    assert leg.get_title().get_text() == LEGEND_TITLE
    fig.canvas.draw()
    assert leg.get_window_extent().x0 >= ax.get_window_extent().x1 - 1  # beside the axes
    plt.close(fig)
    fig, ax = plt.subplots()
    draw_pipcs(ax, pts, resolve_style())
    assert ax.get_legend() is None  # the legend is a key, drawn by the panel core
    plt.close(fig)
