"""L4 helper for forwarding plot keyword dictionaries to plot ops (ARCHITECTURE.md §3 ``viz``).

``report(mqq_plot_kwargs=...)`` and the report pipeline pass one dictionary per plot;
:func:`split_plot_kwargs` separates the op's own parameters from dotted style keys
(``themes/style_schema.yaml``), which go to ``style_overrides``.
"""

from __future__ import annotations

import inspect
from pathlib import Path
from typing import Any, Callable, Mapping


def split_plot_kwargs(method: Callable[..., Any], kwargs: Mapping[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Split v4 plot keyword arguments into the op's parameters and ``style_overrides``.

    Used where v4-style dictionaries (``report(mqq_plot_kwargs=...)``) are forwarded to a
    plot op. Keys the op sets itself (``__style_fixed__``, e.g. ``mode``) are dropped.
    """
    own = set(inspect.signature(inspect.unwrap(method)).parameters) - {"self"}
    replaced = getattr(method, "__style_replaced__", {}) or {}
    fixed = getattr(method, "__style_fixed__", frozenset())
    explicit: dict[str, Any] = {}
    style: dict[str, Any] = {}
    for key, value in kwargs.items():
        if key in fixed:
            continue
        if key == "save":
            explicit["out"] = Path(value) if value not in (None, False, True) else None
        elif key in own:
            explicit[key] = value
        elif key in replaced:
            explicit[replaced[key]] = value
        else:
            style[key] = value
    return explicit, style
