"""One legend style for every plot (ARCHITECTURE.md §3 L3 viz, "Visual style": Legends).

Every legend of every plot is drawn by :func:`draw_key`, so all look and sit alike
(``legend.*`` style keys): no frame, the theme font size, the title on its own line above
the entries, outside the axes. ``legend.position``:

- ``above`` (default) — a row over the axes, left-aligned with them; a row wider than the
  axes wraps (entries filled left to right); several keys of one axes sit side by side,
  a new block above when they do not fit. With another panel directly above in the same
  column the keys go ``right`` instead.
- ``right`` — a column beside the axes (clear of a right y axis), keys stacked downward.
- ``below`` — under the x-axis label.
- ``inside`` — in the axes at ``legend.inside_loc``.
- ``none`` — no legends; ``legend.hide`` drops single keys by name. A name no plot draws
  (not in :data:`KEY_NAMES`) gets a warning, once per figure, when a key is drawn or the
  figure is saved.

Each key is a :class:`matplotlib.legend.Legend` with ``gid="gl-key:<name>"``, so the keys
of a returned figure can be found (:func:`find_keys`) and moved or restyled.

A layer or plot hands its handles to :func:`draw_key`; :func:`arrange_all` places the keys
again with the final layout (``layout.save.save_figure`` calls it).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, List, Optional, Sequence

from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.themes import Style

#: Where :func:`draw_key` can put a key (``legend.position``).
POSITIONS = ("above", "right", "below", "inside")
#: Gap between the axes (or its decorations) and the keys, and between stacked keys (pt).
GAP_PT = 4.0
_ATTR = "_gl_keys"
_CHECKED_ATTR = "_gl_hide_checked"
#: Every key name a plot can draw (``legend.hide`` entries). Which of them a figure draws
#: depends on its data (r2 only with LD), so names are checked against this global set.
KEY_NAMES = frozenset({
    "arc_score", "chromatin", "color", "contact", "credible_set", "curve", "difference", "flagged",
    "group", "hue", "maf", "model", "power", "r2", "scale", "series", "shape", "significance", "size",
})
_EXTRA_ATTR = "_gl_extra_keys"


@dataclass
class _KeySpec:
    name: str
    handles: list
    labels: list
    title: Optional[str]
    slot: Optional[str]
    span: str
    lift: float
    kwargs: dict
    legend: Any = None


def draw_key(ax, handles: Sequence[Any], labels: Sequence[str], *, name: str, style: Optional[Style] = None,
             title: Optional[str] = None, slot: Optional[str] = None, span: str = "axes",
             lift: float = 0.0, **legend_kw):
    """Draw a legend on ``ax`` in the theme's one key style and place it (``legend.*``).

    Parameters
    ----------
    handles, labels : sequence
        Legend handles and their texts.
    name : str
        Key name: ``legend.hide`` entries drop it; the legend gets ``gid="gl-key:<name>"``.
    style : Style, optional
        The plot's style; the active :func:`~gwaslab_agent.viz.themes.style_context` when omitted.
    title : str, optional
        Written on its own line above the entries.
    slot : {"above", "right", "below", "inside"}, optional
        Fixed place (the panel core's slot); ``legend.position`` otherwise.
    span : {"axes", "figure"}
        Width a row may take before it wraps: the axes, or from the axes left edge to the
        figure's right edge (figure-level keys, e.g. the phenogram).
    lift : float
        Extra space between the axes top and an ``above`` key (pt), e.g. over column titles.
    **legend_kw
        Passed to :class:`~matplotlib.legend.Legend` (``markerscale``, ``handler_map``, ...).

    Returns
    -------
    matplotlib.legend.Legend or None
        The legend, or None when it is hidden. The keys of ``ax`` are re-placed when another
        is added and before saving, so look them up with :func:`find_keys` after that.
    """
    if style is None:
        from gwaslab_agent.viz.themes import active_style

        style = active_style()
    _check_hidden(ax.figure, style)
    if not len(handles) or name in (style["legend.hide"] or []):
        return None
    if (slot or style["legend.position"]) == "none":
        return None
    specs: List[_KeySpec] = getattr(ax, _ATTR, None) or []
    specs.append(_KeySpec(name, list(handles), [str(t) for t in labels], title or None, slot, span, float(lift),
                          dict(legend_kw)))
    setattr(ax, _ATTR, specs)
    arrange_keys(ax, style)
    return specs[-1].legend


def find_keys(fig) -> dict:
    """Keys of ``fig``: ``{name: Legend}`` for those drawn by :func:`draw_key`, and the
    inset axes of keys drawn otherwise (:func:`register_key`, e.g. the r² colour bar)."""
    keys = {name: artist for ax in fig.axes for name, artist in (getattr(ax, _EXTRA_ATTR, None) or {}).items()}
    keys.update({spec.name: spec.legend for ax in fig.axes for spec in getattr(ax, _ATTR, None) or []
                 if spec.legend is not None})
    return keys


def key_hidden(name: str, style: Optional[Style] = None) -> bool:
    """A key ``name`` drawn without :func:`draw_key` is off: in ``legend.hide``, or
    ``legend.position`` is ``none`` (``style``: the active style when omitted)."""
    if style is None:
        from gwaslab_agent.viz.themes import active_style

        style = active_style()
    return name in (style["legend.hide"] or []) or style["legend.position"] == "none"


def _check_hidden(fig, style: Style) -> None:
    """Warn once per figure about ``legend.hide`` names that no plot draws.

    Plots do not pass their Log to the legend layer, so the warning goes through a new
    :class:`~gwaslab_agent.common.log.Log` (shown in the same stream, or the active ``log_to`` sink).
    """
    if fig is None or getattr(fig, _CHECKED_ATTR, False):
        return
    setattr(fig, _CHECKED_ATTR, True)
    unknown = [name for name in style["legend.hide"] or [] if name not in KEY_NAMES]
    if unknown:
        Log().warning(f"legend.hide: no plot draws a key named {', '.join(map(repr, unknown))}; "
                      f"key names are {', '.join(sorted(KEY_NAMES))}")


def register_key(ax, name: str, artist) -> None:
    """Record ``artist`` (an inset axes or other artist) as the key ``name`` of ``ax`` for
    :func:`find_keys`; for keys not drawn by :func:`draw_key`, such as colour bars."""
    extra = getattr(ax, _EXTRA_ATTR, None) or {}
    extra[name] = artist
    setattr(ax, _EXTRA_ATTR, extra)


def arrange_all(fig, style: Style) -> None:
    """Place the keys of every axes again with the final layout (called before saving)."""
    _check_hidden(fig, style)
    for ax in fig.axes:
        if getattr(ax, _ATTR, None):
            arrange_keys(ax, style)


def covered(ax) -> bool:
    """Another panel (not a twin, inset or colour bar) sits directly above ``ax`` in its column."""
    b = ax.get_position()
    for other in ax.figure.axes:
        if other is ax or other in ax.child_axes or other.get_label() == "<colorbar>":
            continue
        o = other.get_position()
        if abs(o.x0 - b.x0) < 1e-6 and abs(o.y0 - b.y0) < 1e-6:
            continue  # twin axes
        if o.width < 0.02 or o.height < 0.02:
            continue  # colour bars, insets
        if o.y0 >= b.y1 - 1e-3 and o.x0 < b.x1 - 1e-3 and o.x1 > b.x0 + 1e-3:
            return True
    return False


def _legend_kw(style: Style, extra: dict) -> dict:
    font = style["font.size"]
    kw = dict(frameon=False, fontsize=font, title_fontsize=font, handlelength=style["legend.handle_length"],
              handleheight=0.8, handletextpad=0.5, columnspacing=style["legend.spacing"], borderaxespad=0.0,
              borderpad=0.0, labelspacing=0.3, alignment="left")
    kw.update(extra)
    return kw


def _pt(fig, px: float) -> float:
    return px * 72.0 / fig.dpi


def _make(ax, spec: _KeySpec, style: Style, *, ncol: int, loc: str, anchor, transform):
    from matplotlib.legend import Legend

    n = len(spec.handles)
    nrow = -(-n // ncol)
    # matplotlib fills legends column by column: reorder so rows read left to right
    order = [r * ncol + c for c in range(ncol) for r in range(nrow) if r * ncol + c < n]
    leg = Legend(ax, [spec.handles[i] for i in order], [spec.labels[i] for i in order], title=spec.title,
                 loc=loc, ncol=ncol, bbox_to_anchor=anchor, bbox_transform=transform,
                 **_legend_kw(style, spec.kwargs))
    leg.set_gid(f"gl-key:{spec.name}")
    ax.add_artist(leg)
    leg.set_clip_on(False)
    spec.legend = leg
    return leg


def _offset(ax, x_pt: float, y_pt: float, x: float = 0.0, y: float = 1.0):
    from matplotlib.transforms import Affine2D, ScaledTranslation

    fig = ax.figure
    return (0.0, 0.0), (Affine2D().translate(x, y) + ax.transAxes
                        + ScaledTranslation(x_pt / 72.0, y_pt / 72.0, fig.dpi_scale_trans))


def _decorations(ax, renderer):
    """Bounding box of ``ax`` with its twins' tick labels and axis labels, no keys (pixels)."""
    from matplotlib.transforms import Bbox

    pos = ax.get_position()
    boxes = []
    for other in ax.figure.axes:
        o = other.get_position()
        if other is ax or (abs(o.x0 - pos.x0) < 1e-6 and abs(o.y0 - pos.y0) < 1e-6
                           and abs(o.width - pos.width) < 1e-6):
            box = other.get_tightbbox(renderer, bbox_extra_artists=[])
            if box is not None:
                boxes.append(box)
    return Bbox.union(boxes) if boxes else ax.get_window_extent(renderer)


def arrange_keys(ax, style: Style) -> None:
    """Remove and redraw the keys of ``ax`` at their places (see the module docstring)."""
    specs: List[_KeySpec] = getattr(ax, _ATTR, None) or []
    for spec in specs:
        if spec.legend is not None:
            spec.legend.remove()
            spec.legend = None
    if not specs:
        return
    fig = ax.figure
    renderer = fig._get_renderer()
    by_place: dict = {}
    for spec in specs:
        place = spec.slot or style["legend.position"]
        if place == "above" and spec.slot is None and covered(ax):
            place = "right"
        by_place.setdefault(place, []).append(spec)
    for place, group in by_place.items():
        if place == "above":
            _arrange_rows(ax, group, style, renderer, above=True)
        elif place == "below":
            _arrange_rows(ax, group, style, renderer, above=False)
        elif place == "right":
            _arrange_column(ax, group, style, renderer)
        elif place == "inside":
            _arrange_inside(ax, group, style, renderer)
    _lift_title(ax, specs, renderer)


def _row_width_pt(ax, spec: _KeySpec, renderer) -> float:
    fig = ax.figure
    axes_box = ax.get_window_extent(renderer)
    right = fig.bbox.x1 if spec.span == "figure" else axes_box.x1
    return _pt(fig, right - axes_box.x0)


def _arrange_rows(ax, group: List[_KeySpec], style: Style, renderer, *, above: bool) -> None:
    """Keys side by side over (or under) ``ax``; a new block further out when one does not fit."""
    fig = ax.figure
    gap = float(style["legend.key_gap"])
    if above:
        y0 = GAP_PT + max(spec.lift for spec in group)
    else:
        box, axes_box = _decorations(ax, renderer), ax.get_window_extent(renderer)
        y0 = _pt(fig, axes_box.y0 - box.y0) + GAP_PT
    x, y, block = 0.0, y0, 0.0
    for spec in group:
        width = _row_width_pt(ax, spec, renderer)
        w, h = _row(ax, spec, style, renderer, x, y, width - x, above=above)
        if x > 0 and x + w > width * 1.02:  # does not fit beside the previous key
            spec.legend.remove()
            y += block + GAP_PT
            x, block = 0.0, 0.0
            w, h = _row(ax, spec, style, renderer, x, y, width, above=above)
        x += w + gap
        block = max(block, h)


def _row(ax, spec: _KeySpec, style: Style, renderer, x_pt: float, y_pt: float, room_pt: float, *,
         above: bool):
    fig = ax.figure
    n = len(spec.handles)
    ncol = min(int(style["legend.ncol"]), n) if style["legend.ncol"] else n
    anchor, transform = _offset(ax, x_pt, y_pt if above else -y_pt, 0.0, 1.0 if above else 0.0)
    while True:
        leg = _make(ax, spec, style, ncol=ncol, loc="lower left" if above else "upper left",
                    anchor=anchor, transform=transform)
        w = _pt(fig, leg.get_window_extent(renderer).width)
        if ncol <= 1 or style["legend.ncol"] or w <= max(room_pt, 1.0) * 1.02:
            break
        leg.remove()
        ncol -= 1
    e = leg.get_window_extent(renderer)
    return _pt(fig, e.width), _pt(fig, e.height)


def _arrange_column(ax, group: List[_KeySpec], style: Style, renderer) -> None:
    """Keys stacked downward right of ``ax``, clear of a right y axis."""
    fig = ax.figure
    box, axes_box = _decorations(ax, renderer), ax.get_window_extent(renderer)
    x = max(_pt(fig, box.x1 - axes_box.x1), 0.0) + GAP_PT * 1.5
    y = 0.0
    for spec in group:
        anchor, transform = _offset(ax, x, -y, 1.0, 1.0)
        leg = _make(ax, spec, style, ncol=1, loc="upper left", anchor=anchor, transform=transform)
        y += _pt(fig, leg.get_window_extent(renderer).height) + 2 * GAP_PT


def _arrange_inside(ax, group: List[_KeySpec], style: Style, renderer) -> None:
    """Keys at ``legend.inside_loc``, the next one under (or, at the bottom, over) the last."""
    fig = ax.figure
    loc = style["legend.inside_loc"]
    down = not str(loc).startswith("lower")
    y = 0.0
    for spec in group:
        _, transform = _offset(ax, 0.0, -y if down else y, 0.0, 0.0)
        spec.kwargs.setdefault("borderaxespad", 0.6)
        leg = _make(ax, spec, style, ncol=1, loc=loc, anchor=(0.0, 0.0, 1.0, 1.0), transform=transform)
        y += _pt(fig, leg.get_window_extent(renderer).height) + 2 * GAP_PT


def _lift_title(ax, specs: List[_KeySpec], renderer) -> None:
    """Raise the axes title over keys placed above."""
    above = [s.legend for s in specs if s.legend is not None
             and s.legend.get_window_extent(renderer).y0 >= ax.get_window_extent(renderer).y1 - 1]
    if not above or not any(t.get_text() for t in (ax.title, ax._left_title, ax._right_title)):
        return
    fig = ax.figure
    top = max(leg.get_window_extent(renderer).y1 for leg in above)
    pad = _pt(fig, top - ax.get_window_extent(renderer).y1) + GAP_PT
    ax._set_title_offset_trans(pad)


__all__ = ["KEY_NAMES", "POSITIONS", "arrange_all", "covered", "draw_key", "find_keys", "key_hidden", "register_key"]
