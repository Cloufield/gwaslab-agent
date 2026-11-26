"""Stacked region panels: a vertical stack of :class:`~gwaslab_agent.viz.layout.panel.Panel` on one
genomic x axis (ARCHITECTURE.md §3 L3 viz, rule 8).

``plot_panels`` is the L3 function behind ``gl.plot_panels`` (YAML layouts), ``gl.plot_track``
and ``gl.plot_arc``. It takes panels of prepared layer data (never paths), draws them with
one resolved style through ``layout.compose`` on a ``coords.RegionCoord`` (Mb ticks on the
bottom panel). Arc panels coloured by score get a colour bar, LD block panels an r2 colour
bar and contact maps a colour bar of their values, as keys the panel core places
(``layout.keys``).
"""

from __future__ import annotations

from dataclasses import replace
from typing import Any, List, Mapping, Optional, Sequence, Tuple, Union

from gwaslab_agent.viz.layers.legend import register_key
from gwaslab_agent.viz.layout.compose import compose
from gwaslab_agent.viz.layout.keys import Key
from gwaslab_agent.viz.layout.panel import TRIANGLE_RATIO, Panel
from gwaslab_agent.viz.themes import Style, resolve_style, style_context

RegionTuple = Tuple[int, int, int]

#: Default figure height / width per unit of panel height ratio.
ASPECT_PER_PANEL = 0.14


def _arc_colorbar(fig, ax, data, style: Style) -> None:
    """Horizontal colour bar at the top right of an arc panel coloured by score, in a band
    added above the arcs (title left of the bar, ticks below), so it covers none."""
    import matplotlib
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from matplotlib.ticker import MaxNLocator

    raw = data["raw_score"].dropna()
    if raw.empty or style["colorbar.position"] == "none":
        return
    lo, hi = float(raw.min()), float(raw.max())
    sm = ScalarMappable(norm=Normalize(lo, hi if hi > lo else lo + 1),
                        cmap=matplotlib.colormaps[style["arcs.cmap"]])
    font = float(style["font.size"])
    width, bar_h = _bar_size(fig, ax, style, COLORBAR_MAX_LENGTH)
    height_pt = max(ax.get_position().height * fig.get_figheight() * 72.0, 1.0)
    thickness_pt = bar_h * height_pt
    band = min((thickness_pt + font * COLORBAR_LINE_EM + COLORBAR_PAD_PT) / height_pt, COLORBAR_MAX_BAND)
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0, y0 + (y1 - y0) / (1.0 - band))
    cax = ax.inset_axes([1.0 - width, 1.0 - bar_h, width, bar_h])
    cax.set_gid("gl-key:arc_score")
    register_key(ax, "arc_score", cax)
    bar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    bar.locator = MaxNLocator(nbins=COLORBAR_TICKS - 1)
    bar.update_ticks()
    bar.outline.set_linewidth(style["axes.linewidth"])
    cax.tick_params(labelsize=font, width=style["axes.tick_width"], pad=1)
    if data.attrs.get("score_col"):
        cax.set_ylabel(data.attrs["score_col"], fontsize=font, rotation=0, ha="right", va="center", labelpad=2)


#: Arc colour bar: tick count, line height of the tick labels (font sizes), padding (pt),
#: the largest share of the panel height and of the panel width (length).
COLORBAR_TICKS = 3
COLORBAR_LINE_EM, COLORBAR_PAD_PT, COLORBAR_MAX_BAND, COLORBAR_MAX_LENGTH = 1.2, 3.0, 0.5, 0.6


def _bar_size(fig, ax, style: Style, max_length: float) -> Tuple[float, float]:
    """Length and thickness of a panel colour bar in axes fractions, from
    ``colorbar.length`` / ``colorbar.thickness`` (mm); the length at most ``max_length``."""
    w_in, h_in = fig.get_size_inches()
    pos = ax.get_position()
    width_mm = max(pos.width * w_in * 25.4, 1e-6)
    height_mm = max(pos.height * h_in * 25.4, 1e-6)
    return (min(float(style["colorbar.length"]) / width_mm, max_length),
            float(style["colorbar.thickness"]) / height_mm)


def _corner_inset(fig, ax, style: Style):
    """Inset axes of a colour bar in the empty lower-right corner beside a downward triangle,
    right-aligned at ``CORNER_RIGHT`` with its bottom at ``CORNER_BOTTOM``."""
    width, height = _bar_size(fig, ax, style, CORNER_MAX_LENGTH)
    return ax.inset_axes((CORNER_RIGHT - width, CORNER_BOTTOM, width, height))


def _r2_colorbar(fig, ax, style: Style) -> None:
    """Binned r2 colour bar in the empty lower-right corner beside the LD triangle."""
    from matplotlib.cm import ScalarMappable

    from gwaslab_agent.viz.layers.ld_block import ld_colormap

    if style["colorbar.position"] == "none":
        return
    cmap, norm = ld_colormap(style.section("ld"))
    cax = _corner_inset(fig, ax, style)
    cax.set_gid("gl-key:r2")
    register_key(ax, "r2", cax)
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    bar.outline.set_linewidth(style["axes.linewidth"])
    bar.set_ticks([0.0] + list(style["ld.bins"])[1::2])
    cax.tick_params(labelsize=style["font.size"], width=style["axes.tick_width"])
    cax.set_title("$r^2$", fontsize=style["font.size"])


def _chromatin_key(ax, data, style: Style, slot: str) -> None:
    """Legend of the chromatin states present in the panel (``chromatin.state_names``)."""
    from matplotlib.patches import Patch

    from gwaslab_agent.viz.layers.legend import draw_key

    if data is None or len(data) == 0:
        return
    colors, names = style["chromatin.colors"], style["chromatin.state_names"]
    states = sorted({int(s) for s in data["state"]})
    handles = [Patch(facecolor=colors[(s - 1) % len(colors)], edgecolor=style["axes.label_color"],
                     linewidth=style["axes.linewidth"]) for s in states]  # outlined: Quies is white
    labels = [names[s - 1] if 0 < s <= len(names) else str(s) for s in states]
    draw_key(ax, handles, labels, name="chromatin", title="Chromatin state", style=style, slot=slot)


def _contact_colorbar(fig, ax, data, style: Style) -> None:
    """Colour bar of a contact map (``contact.cmap``, matrix minimum to maximum) in the empty
    lower-right corner beside the downward triangle."""
    import matplotlib
    import numpy as np
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from matplotlib.ticker import MaxNLocator

    values = np.asarray(data["values"], dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0 or style["colorbar.position"] == "none":
        return
    lo, hi = float(finite.min()), float(finite.max())
    sm = ScalarMappable(norm=Normalize(lo, hi if hi > lo else lo + 1),
                        cmap=matplotlib.colormaps[style["contact.cmap"]])
    cax = _corner_inset(fig, ax, style)
    cax.set_gid("gl-key:contact")
    register_key(ax, "contact", cax)
    bar = fig.colorbar(sm, cax=cax, orientation="horizontal")
    bar.locator = MaxNLocator(nbins=COLORBAR_TICKS - 1)
    bar.update_ticks()
    bar.outline.set_linewidth(style["axes.linewidth"])
    cax.tick_params(labelsize=style["font.size"], width=style["axes.tick_width"], pad=1)


#: Colour bar in the lower-right corner beside a downward triangle (axes fractions): right
#: edge, bottom, and the longest bar that stays clear of the triangle.
CORNER_RIGHT, CORNER_BOTTOM, CORNER_MAX_LENGTH = 0.98, 0.12, 0.36


#: Layers drawn in rank / matrix space below the genomic axis; variant lines skip them.
_TRIANGLE_LAYERS = frozenset({"ld_block", "ld_block_positions", "contact_map"})



def _layer_name(call) -> Optional[str]:
    return getattr(call.resolve()[0], "layer_name", None)


def _draws_triangle(panel: Panel) -> bool:
    return any(_layer_name(c) in _TRIANGLE_LAYERS for c in panel.layers)


def default_height_ratio(calls) -> float:
    """Height ratio of a panel of ``calls`` (``LayerCall``) whose layout gives none."""
    return TRIANGLE_RATIO if any(_layer_name(c) in _TRIANGLE_LAYERS for c in calls) else 1.0


def _has_scored_arcs(call) -> bool:
    data = call.data
    return (getattr(call.resolve()[0], "layer_name", None) == "arcs" and data is not None and len(data) > 0
            and "raw_score" in data.columns and data["raw_score"].notna().any())


def plot_panels(
    panels: Sequence[Union[Panel, Mapping[str, Any]]],
    region: Optional[RegionTuple],
    style: Union[str, Style] = "gwaslab",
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
        (``gwaslab_agent.viz.panels.kinds``).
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
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.viz.panels.kinds import StackContext, build_stack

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
            from gwaslab_agent.viz.layers.signal_track import variant_lines

            marks = lambda ax: variant_lines(ax, variant_positions, st.section("tracks"))  # noqa: E731
        ctx = StackContext(style=st, region=tuple(region) if region is not None else None, species=species,
                           build=build, log=log or Log(verbose=False))
        stack = build_stack(items, ctx, extra_marks=marks)
        stack.aspect = max(0.25, ASPECT_PER_PANEL * sum(p.height_ratio for p in stack.panels))
        stack.panels = [replace(p, keys=[*p.keys, *layer_keys(p)]) for p in stack.panels]
        fig, _ = compose(stack, st)
    return fig


def layer_keys(panel: Panel) -> List[Key]:
    """Colour bars and legends of ``panel``'s layers: arc scores (``top`` band), r² of an LD
    block and the values of a contact map (``corner``), chromatin states (``right``)."""
    keys: List[Key] = []
    for call in panel.layers:
        if _has_scored_arcs(call):
            keys.append(Key(lambda fig, ax, st, slot, data=call.data: _arc_colorbar(fig, ax, data, st), slot="top"))
        elif _layer_name(call) == "ld_block":
            keys.append(Key(lambda fig, ax, st, slot: _r2_colorbar(fig, ax, st), slot="corner"))
        elif _layer_name(call) == "chromatin" and call.data is not None:
            keys.append(Key(lambda fig, ax, st, slot, data=call.data: _chromatin_key(ax, data, st, slot),
                            slot="right", group="chromatin"))
        elif _layer_name(call) == "contact_map" and call.data is not None:
            keys.append(Key(lambda fig, ax, st, slot, data=call.data: _contact_colorbar(fig, ax, data, st),
                            slot="corner"))
    return keys


def layer_section(name: str) -> str:
    """Style section a registered layer reads (``default_section``, else its name)."""
    from gwaslab_agent.viz.layers import get_layer

    return getattr(get_layer(name), "default_section", name)


def single_panel(layer: str, data: Any, *, section: Optional[str] = None, height_ratio: float = 1.0,
                 **kwargs: Any) -> Panel:
    """A one-layer :class:`Panel` (``plot_track`` / ``plot_arc``)."""
    return Panel(height_ratio=height_ratio).add(layer, data, section=section or layer_section(layer), **kwargs)


__all__ = ["ASPECT_PER_PANEL", "layer_keys", "layer_section", "plot_panels", "single_panel"]
