"""Stacked region panels: a vertical stack of :class:`~gwaslab.viz.layout.panel.Panel` on one
genomic x axis (ARCHITECTURE.md §3 L3 viz, rule 8).

``plot_panels`` is the L3 function behind ``gl.plot_panels`` (YAML layouts), ``gl.plot_track``
and ``gl.plot_arc``. It takes panels of prepared layer data (never paths), draws them with
one resolved style, puts Mb ticks on the bottom panel, and adds a colour bar to arc panels
coloured by score.
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Sequence, Tuple, Union

from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.panel import Panel, draw_panel
from gwaslab.viz.prepare.tracks import chromosome_label, region_ticks
from gwaslab.viz.themes import Style, resolve_style, style_context

RegionTuple = Tuple[int, int, int]

#: Default figure height / width per unit of panel height ratio.
ASPECT_PER_PANEL = 0.14


def _arc_colorbar(fig, ax, data, style: Style) -> None:
    """Horizontal colour bar inside the top right of an arc panel coloured by score."""
    import matplotlib
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    raw = data["raw_score"].dropna()
    if raw.empty:
        return
    lo, hi = float(raw.min()), float(raw.max())
    sm = ScalarMappable(norm=Normalize(lo, hi if hi > lo else lo + 1),
                        cmap=matplotlib.colormaps[style["arcs.cmap"]])
    cax = ax.inset_axes([0.78, 0.82, 0.2, 0.06])
    bar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    bar.outline.set_linewidth(style["axes.linewidth"])
    cax.tick_params(labelsize=style["font.size"], width=style["axes.tick_width"])
    if data.attrs.get("score_col"):
        cax.set_title(data.attrs["score_col"], fontsize=style["font.size"])


#: Layers drawn in rank / matrix space below the genomic axis; variant lines skip them.
_TRIANGLE_LAYERS = frozenset({"ld_block", "ld_block_positions", "contact_map"})


def _draws_triangle(panel: Panel) -> bool:
    return any(getattr(c.resolve()[0], "layer_name", None) in _TRIANGLE_LAYERS for c in panel.layers)


def _has_scored_arcs(call) -> bool:
    data = call.data
    return (getattr(call.resolve()[0], "layer_name", None) == "arcs" and data is not None and len(data) > 0
            and "raw_score" in data.columns and data["raw_score"].notna().any())


def plot_panels(
    panels: Sequence[Panel],
    region: RegionTuple,
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Mapping[str, Any]] = None,
    *,
    titles: Optional[Sequence[Optional[str]]] = None,
    variant_positions: Optional[Sequence[float]] = None,
):
    """Draw ``panels`` top to bottom over ``region`` and return the figure.

    Parameters
    ----------
    panels : sequence of Panel
        Layers with prepared data; ``Panel.height_ratio`` sets relative heights.
    region : tuple
        ``(chromosome, start, end)``; the shared x domain in bp.
    style, style_overrides
        Theme name or resolved :class:`Style`, plus dotted overrides.
    titles : sequence of str, optional
        Y-axis label per panel (``None`` keeps a layer's own label).
    variant_positions : sequence of float, optional
        bp positions marked by a vertical line on every panel (``tracks.variant_*``).

    Returns
    -------
    matplotlib.figure.Figure
    """
    if not panels:
        raise ValueError("plot_panels needs at least one panel")
    with style_context(resolve_style(style, style_overrides)) as st:
        ratios = [p.height_ratio for p in panels]
        fig, axes = make_figure(st, height_ratios=ratios, sharex=True,
                                aspect=max(0.25, ASPECT_PER_PANEL * sum(ratios)))
        for i, (ax, panel) in enumerate(zip(axes, panels)):
            draw_panel(ax, panel, st)
            if variant_positions and not _draws_triangle(panel):
                from gwaslab.viz.layers.signal_track import variant_lines

                variant_lines(ax, variant_positions, st.section("tracks"))
            if titles is not None and i < len(titles) and titles[i]:
                ax.set_ylabel(titles[i])
            for call in panel.layers:
                if _has_scored_arcs(call):
                    _arc_colorbar(fig, ax, call.data, st)
        ticks, labels = region_ticks(region)
        bottom = axes[-1]
        bottom.set_xlim(region[1], region[2])
        bottom.set_xticks(ticks, labels)
        bottom.set_xlabel(chromosome_label(region))
        for ax in axes[:-1]:
            ax.tick_params(axis="x", labelbottom=False)
        fig.align_ylabels(axes)
    return fig


def layer_section(name: str) -> str:
    """Style section a registered layer reads (``default_section``, else its name)."""
    from gwaslab.viz.layers import get_layer

    return getattr(get_layer(name), "default_section", name)


def single_panel(layer: str, data: Any, *, section: Optional[str] = None, height_ratio: float = 1.0,
                 **kwargs: Any) -> Panel:
    """A one-layer :class:`Panel` (``plot_track`` / ``plot_arc``)."""
    return Panel(height_ratio=height_ratio).add(layer, data, section=section or layer_section(layer), **kwargs)


__all__ = ["ASPECT_PER_PANEL", "layer_section", "plot_panels", "single_panel"]
