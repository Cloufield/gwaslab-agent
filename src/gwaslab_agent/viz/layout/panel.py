"""Panels: one Axes = an ordered list of layers, plus an optional draw step (ARCHITECTURE.md §3 L3 viz, rule 8).

Builders in :mod:`gwaslab_agent.viz.panels` turn prepared data into a :class:`Panel`;
:func:`gwaslab_agent.viz.layout.compose.compose` stacks panels on one coordinate
(``gwaslab_agent.viz.coords``). ``plot_manhattan``, ``plot_miami``, ``plot_region``,
``plot_stacked`` and ``plot_panels(layout)`` all draw this way. A figure resolves one
style for all panels; panels cannot carry their own theme.

    panels = [
        Panel(layers=[LayerCall(scatter, data=pts, section="scatter"),
                      LayerCall(thresholds, data=[7.3], section="thresholds")], height_ratio=3),
        Panel(layers=[LayerCall("genes", data=genes, section="genes")]),
    ]
    with style_context("gwaslab") as style:
        fig, axes = compose(Stack(panels, RegionCoord(7, start, end)), style)

``gl.plot_panels(layout)`` builds these panels from YAML (``gwaslab_agent.api.panels``) and draws them
with ``gwaslab_agent.viz.plots.panels.plot_panels`` on one genomic x axis.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

from gwaslab_agent.viz.themes import Style

LayerFn = Callable[..., None]


@dataclass
class LayerCall:
    """One layer drawn on a panel.

    Attributes
    ----------
    layer : callable or str
        A layer function ``layer(ax, data, style_section, **kwargs)`` or the name it is
        registered under in :mod:`gwaslab_agent.viz.layers`.
    data : Any
        Prepared data (DataFrame, arrays, ...); never a path.
    section : str, optional
        Style section passed as ``style_section`` (``"scatter"`` -> ``style.section("scatter")``);
        defaults to the layer name.
    kwargs : dict
        Content arguments of the layer (not visual values; those come from the style).
    """

    layer: Union[LayerFn, str]
    data: Any = None
    section: Optional[str] = None
    kwargs: Dict[str, Any] = field(default_factory=dict)

    def resolve(self) -> Tuple[LayerFn, str]:
        if callable(self.layer):
            fn = self.layer
            name = getattr(fn, "layer_name", fn.__name__)
        else:
            from gwaslab_agent.viz.layers import get_layer

            fn, name = get_layer(self.layer), self.layer
        return fn, self.section or name


#: Height ratio of a panel holding an LD or contact triangle (other panels: 1), so the
#: triangle is not squashed beside one-unit tracks.
TRIANGLE_RATIO = 3.0


@dataclass
class Panel:
    """One Axes of a figure.

    Attributes
    ----------
    layers : list of LayerCall
        Drawn in order (later layers on top).
    xdomain : tuple of float, optional
        ``(xmin, xmax)`` in data units; ``None`` keeps the figure's coordinate.
    height_ratio : float
        Relative height in a vertical stack.
    draw : callable, optional
        ``draw(ax, style)`` after the layers: a multi-layer panel with computed y limits
        (Manhattan, regional association).
    ylabel : str, optional
        y-axis title (``None`` keeps a layer's own).
    marks : bool
        Receives the figure-wide vertical lines (lead variants, ``variants:``); False for
        panels drawn in another space (LD triangle) or that mark their own lead.
    labels : list of str
        Text of the labels drawn above the panel (the stack leaves room for them).
    side : Panel, optional
        A panel beside this one in a stack, on its own x (the QQ panel of a Manhattan
        row); the stack gets a second, narrower column.
    keys : list of Key
        Legends and colour bars (:mod:`gwaslab_agent.viz.layout.keys`), drawn by the core after
        every panel, in the slot it gives them.
    heading : str, optional
        Panel title at its top left (``font.label_size``), apart from the y title.
    aspect : float, optional
        Preferred height / width of the panel, the width being its column's share of the
        figure (QQ and heatmaps 1, a genome-wide Manhattan 0.4). When every row of a grid has
        a panel with one and the plot gives no figure aspect, the core sizes the rows and the
        figure from them (:func:`gwaslab_agent.viz.layout.compose.compose_grid`).
    """

    layers: List[LayerCall] = field(default_factory=list)
    xdomain: Optional[Tuple[float, float]] = None
    height_ratio: float = 1.0
    draw: Optional[Callable[[Any, Style], None]] = None
    ylabel: Optional[str] = None
    marks: bool = True
    labels: List[str] = field(default_factory=list)
    side: Optional["Panel"] = None
    keys: List[Any] = field(default_factory=list)
    heading: Optional[str] = None
    aspect: Optional[float] = None

    def add(self, layer: Union[LayerFn, str], data: Any = None, section: Optional[str] = None,
            **kwargs: Any) -> "Panel":
        self.layers.append(LayerCall(layer, data, section, kwargs))
        return self


def draw_panel(ax, panel: Panel, style: Style) -> None:
    """Draw every layer of ``panel`` on ``ax``, then its draw step, y label and x-domain.

    The x-domain is also set before drawing, so layers placed in points (labels) see it.
    """
    if panel.xdomain is not None:
        ax.set_xlim(*panel.xdomain)
    for call in panel.layers:
        fn, section = call.resolve()
        fn(ax, call.data, style.section(section), **call.kwargs)
    if panel.draw is not None:
        panel.draw(ax, style)
    if panel.ylabel:
        ax.set_ylabel(panel.ylabel)
    if panel.heading:
        ax.set_title(panel.heading, loc="left", fontsize=style["font.label_size"])
    if panel.xdomain is not None:
        ax.set_xlim(*panel.xdomain)
