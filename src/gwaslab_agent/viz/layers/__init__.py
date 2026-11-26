"""Layers: draw one thing on one Axes (ARCHITECTURE.md §3 L3 viz, rule 2).

Contract — every layer is a plain function::

    @register_layer("scatter")
    def scatter(ax: Axes, data: pd.DataFrame, style_section: dict, **content) -> None:
        ...

- ``ax`` — the one Axes it draws on. A layer never touches other Axes, the Figure, or
  pyplot state (no ``plt.gca()``, ``plt.show()``, ``plt.rcParams`` writes).
- ``data`` — already prepared (``gwaslab_agent.viz.prepare``): plot-ready columns such as
  ``x``/``i``, ``MLOG10P``, ``R2``, gene rows. A layer computes no statistics (no
  P -> MLOG10P, no LD, no lead finding), runs no QC, never modifies ``data`` and reads no
  files (paths are loaded by the op through ``gwaslab_agent.io``).
- ``style_section`` — ``Style.section("<name>")`` of the resolved theme, e.g.
  ``{"size": 3, "marker": "o", "alpha": 1.0, "edgewidth": 0, "rasterized": True}`` for
  ``scatter``. Every colour, font, size and line width comes from here (or another
  section passed by the plot); a layer contains no visual literals.
- ``**content`` — content choices only (which column holds the label text, which ids
  to highlight, the threshold values), never visual values.
- Returns ``None``. Layers are tested on artist properties (counts, colours, positions).

Layers are registered by name so ``plot_panels`` (YAML layouts) and
:class:`gwaslab_agent.viz.layout.panel.LayerCall` can refer to them by string. Planned modules
(§8 step 8b.2): scatter, thresholds, highlight, labels, ld, recombination, genes,
ld_block, arcs, signal_track, chromatin, ideogram.
"""

from __future__ import annotations

from typing import Callable, Dict, List

from gwaslab_agent.common.errors import UsageError

LayerFn = Callable[..., None]
_LAYERS: Dict[str, LayerFn] = {}


def register_layer(name: str) -> Callable[[LayerFn], LayerFn]:
    """Decorator: register a layer function under ``name`` (also its default style section)."""

    def deco(fn: LayerFn) -> LayerFn:
        if name in _LAYERS and _LAYERS[name] is not fn:
            raise ValueError(f"layer {name!r} is already registered")
        fn.layer_name = name  # type: ignore[attr-defined]
        _LAYERS[name] = fn
        return fn

    return deco


def get_layer(name: str) -> LayerFn:
    """Registered layer by name; :class:`UsageError` listing the known layers otherwise."""
    _load_builtin_layers()
    try:
        return _LAYERS[name]
    except KeyError:
        known = ", ".join(sorted(_LAYERS)) or "none yet"
        raise UsageError(f"unknown layer {name!r}; layers: {known}") from None


def list_layers() -> List[str]:
    _load_builtin_layers()
    return sorted(_LAYERS)


def _load_builtin_layers() -> None:
    """Import the layer modules of this package so their ``@register_layer`` runs."""
    import importlib
    import pkgutil

    for info in pkgutil.iter_modules(__path__):
        importlib.import_module(f"{__name__}.{info.name}")
