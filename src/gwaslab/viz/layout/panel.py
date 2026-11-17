"""Panels: one Axes = an x-domain + an ordered list of layers (ARCHITECTURE.md §3 L3 viz, rule 8).

``plot_mqq``, ``plot_miami``, ``plot_stacked`` are fixed lists of :class:`Panel` in code;
``plot_panels(layout)`` builds the same list from YAML. A figure resolves one style for
all panels; panels cannot carry their own theme.

    panels = [
        Panel(layers=[LayerCall(scatter, data=pts, section="scatter"),
                      LayerCall(thresholds, data=[7.3], section="thresholds")],
              height_ratio=3, xdomain=(0, xmax)),
        Panel(layers=[LayerCall("genes", data=genes, section="genes")], xdomain=(0, xmax)),
    ]
    with style_context("academic") as style:
        fig, axes = plot_panel_layout(panels, style, aspect=0.6)

``gl.plot_panels(layout)`` builds these panels from YAML (``gwaslab.api.panels``) and draws them
with ``gwaslab.viz.plots.panels.plot_panels`` on one genomic x axis.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.themes import Style

LayerFn = Callable[..., None]


@dataclass
class LayerCall:
    """One layer drawn on a panel.

    Attributes
    ----------
    layer : callable or str
        A layer function ``layer(ax, data, style_section, **kwargs)`` or the name it is
        registered under in :mod:`gwaslab.viz.layers`.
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
            from gwaslab.viz.layers import get_layer

            fn, name = get_layer(self.layer), self.layer
        return fn, self.section or name


@dataclass
class Panel:
    """One Axes of a figure.

    Attributes
    ----------
    layers : list of LayerCall
        Drawn in order (later layers on top).
    xdomain : tuple of float, optional
        ``(xmin, xmax)`` in data units (genome x from ``prepare.genome`` or bp in a
        region); ``None`` lets the layers set it.
    height_ratio : float
        Relative height in a vertical stack.
    """

    layers: List[LayerCall] = field(default_factory=list)
    xdomain: Optional[Tuple[float, float]] = None
    height_ratio: float = 1.0

    def add(self, layer: Union[LayerFn, str], data: Any = None, section: Optional[str] = None,
            **kwargs: Any) -> "Panel":
        self.layers.append(LayerCall(layer, data, section, kwargs))
        return self


def draw_panel(ax, panel: Panel, style: Style) -> None:
    """Draw every layer of ``panel`` on ``ax`` and apply its x-domain."""
    for call in panel.layers:
        fn, section = call.resolve()
        fn(ax, call.data, style.section(section), **call.kwargs)
    if panel.xdomain is not None:
        ax.set_xlim(*panel.xdomain)


def draw_panels(axes: Sequence, panels: Sequence[Panel], style: Style) -> None:
    if len(axes) != len(panels):
        raise ValueError(f"{len(panels)} panels for {len(axes)} axes")
    for ax, panel in zip(axes, panels):
        draw_panel(ax, panel, style)


def plot_panel_layout(panels: Sequence[Panel], style: Style, *, aspect: Optional[float] = None,
                      sharex: bool = True):
    """Stack ``panels`` vertically in one figure and draw them.

    Call inside :func:`gwaslab.viz.themes.style_context`.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of matplotlib.axes.Axes
    """
    fig, axes = make_figure(style, height_ratios=[p.height_ratio for p in panels], aspect=aspect,
                            sharex=sharex)
    draw_panels(axes, panels, style)
    return fig, axes
