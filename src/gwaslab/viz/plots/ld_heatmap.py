"""LD block figure: the r2 matrix of a region as a 45-degree rotated triangle.

``plot_ld_block`` is the L3 function behind ``Sumstats.plot_ld_block`` (LD from a VCF
panel) and ``gl.plot_ld_block`` (a given matrix). The v4 ``plots/ld_block.py`` stays until
the v4 regional plot (``plots/mqq.py``, ``plots/ld_link.py``) is deleted (§8 step 8b.3).
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Tuple, Union

from gwaslab.viz.layout.panel import Panel
from gwaslab.viz.plots.panels import plot_panels
from gwaslab.viz.prepare.ld_block import LDBlock, ld_block_frame
from gwaslab.viz.themes import Style, resolve_style

RegionTuple = Tuple[int, int, int]


def _r2_colorbar(fig, ax, style: Style) -> None:
    from matplotlib.cm import ScalarMappable

    from gwaslab.viz.layers.ld_block import ld_colormap

    cmap, norm = ld_colormap(style.section("ld"))
    cax = ax.inset_axes([0.8, 0.12, 0.18, 0.04])
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    bar.outline.set_linewidth(style["axes.linewidth"])
    bar.set_ticks([0.0] + list(style["ld.bins"])[1::2])
    cax.tick_params(labelsize=style["font.size"], width=style["axes.tick_width"])
    cax.set_title("$r^2$", fontsize=style["font.size"])


def plot_ld_block(
    block: LDBlock,
    region: RegionTuple,
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Mapping[str, Any]] = None,
):
    """Draw ``block`` (``prepare.ld_block``) with positions on top and an r2 colour bar.

    Cells are square when the style leaves ``figure.height`` and ``figure.aspect`` unset.

    Returns
    -------
    matplotlib.figure.Figure
    """
    st = resolve_style(style, style_overrides)
    bottom, _, top = ld_block_frame(block.xspan)
    if st["figure.height"] is None and st["figure.aspect"] is None:
        span = block.xspan[1] - block.xspan[0]
        st = st.with_overrides({"figure.aspect": (top - bottom) / span if span > 0 else 0.6})
    panel = Panel(height_ratio=1.0).add("ld_block", block, section="ld").add("ld_block_positions", block,
                                                                           section="ld_block")
    fig = plot_panels([panel], region, st)
    ax = fig.axes[0]
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top")
    ax.spines["bottom"].set_visible(False)
    with_style_rc(st, lambda: _r2_colorbar(fig, ax, st))
    return fig


def with_style_rc(style: Style, fn) -> None:
    """Run ``fn`` inside the style's rc context (artists created after ``plot_panels``)."""
    from gwaslab.viz.themes import style_context

    with style_context(style):
        fn()


__all__ = ["plot_ld_block"]
