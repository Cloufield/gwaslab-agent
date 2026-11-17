"""Stacked region panels: a vertical stack of :class:`~gwaslab.viz.layout.panel.Panel` on one
genomic x axis (ARCHITECTURE.md §3 L3 viz, rule 8).

``plot_panels`` is the L3 function behind ``gl.plot_panels`` (YAML layouts), ``gl.plot_track``
and ``gl.plot_arc``. It takes panels of prepared layer data (never paths), draws them with
one resolved style through ``layout.compose`` on a ``coords.RegionCoord`` (Mb ticks on the
bottom panel), and adds a colour bar to arc panels coloured by score.
"""

from __future__ import annotations

from typing import Any, Mapping, Optional, Sequence, Tuple, Union

from gwaslab.viz.layout.compose import compose
from gwaslab.viz.layout.panel import Panel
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
    panels: Sequence[Union[Panel, Mapping[str, Any]]],
    region: Optional[RegionTuple],
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Mapping[str, Any]] = None,
    *,
    titles: Optional[Sequence[Optional[str]]] = None,
    variant_positions: Optional[Sequence[float]] = None,
    species: Optional[str] = None,
    build: Optional[str] = None,
    log=None,
):
    """Draw ``panels`` top to bottom over ``region`` (genome-wide when ``None``) and return the figure.

    Parameters
    ----------
    panels : sequence
        :class:`Panel` (layers with prepared data; ``Panel.height_ratio`` sets relative
        heights) or panel-kind entries ``{kind: ..., ...}`` with in-memory values
        (``gwaslab.viz.panels.kinds``).
    region : tuple, optional
        ``(chromosome, start, end)``; the shared x domain in bp. ``None``: a genome-wide
        figure of ``association`` panels.
    style, style_overrides
        Theme name or resolved :class:`Style`, plus dotted overrides.
    titles : sequence of str, optional
        Y-axis label per panel (``None`` keeps a layer's own label).
    variant_positions : sequence of float, optional
        bp positions marked by a vertical line on every panel (``tracks.variant_*``).
    species, build
        Chromosome names; genome build for ``anno="GENENAME"``.

    Returns
    -------
    matplotlib.figure.Figure
    """
    from gwaslab.common.log import Log
    from gwaslab.viz.panels.kinds import StackContext, build_stack

    if not panels:
        raise ValueError("plot_panels needs at least one panel")
    items = []
    for i, panel in enumerate(panels):
        title = titles[i] if titles is not None and i < len(titles) else None
        if isinstance(panel, Panel):
            if title:
                panel.ylabel = title
            if _draws_triangle(panel):
                panel.marks = False
        elif title:
            panel = {**panel, "title": title}
        items.append(panel)
    with style_context(resolve_style(style, style_overrides)) as st:
        marks = None
        if variant_positions:
            from gwaslab.viz.layers.signal_track import variant_lines

            marks = lambda ax: variant_lines(ax, variant_positions, st.section("tracks"))  # noqa: E731
        ctx = StackContext(style=st, region=tuple(region) if region is not None else None, species=species,
                           build=build, log=log or Log(verbose=False))
        stack = build_stack(items, ctx, extra_marks=marks)
        stack.aspect = max(0.25, ASPECT_PER_PANEL * sum(p.height_ratio for p in stack.panels))
        fig, axes = compose(stack, st)
        for ax, panel in zip(axes, stack.panels):
            for call in panel.layers:
                if _has_scored_arcs(call):
                    _arc_colorbar(fig, ax, call.data, st)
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
