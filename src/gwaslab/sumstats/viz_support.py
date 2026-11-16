"""L4 helpers for the plot ops (ARCHITECTURE.md §3 ``viz``, §4.1).

Transitional until the viz rebuild (§8 step 8b): a plot op has an explicit signature for
its common parameters plus ``style_overrides``, which passes the remaining v4 keyword
arguments of the plot through the v4 viz parameter registry. 8b replaces
``style_overrides`` with the dotted keys of ``themes/style_schema.yaml``.
"""

from __future__ import annotations

import inspect
from pathlib import Path
from typing import Any, Callable, Mapping, Optional

from gwaslab.common.errors import UsageError

#: Keys an op sets itself; never accepted in ``style_overrides``.
_OP_OWNED = frozenset({"save", "log", "verbose", "out", "style_overrides", "insumstats", "sumstats"})

STYLE_OVERRIDES_DOC = (
    "Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under "
    "Other Parameters, for example ``{\"skip\": 2, \"save_kwargs\": {\"dpi\": 300}}``. "
    "Keys that are parameters of this op are rejected."
)


def style_params(
    op_name: str,
    style_overrides: Optional[Mapping[str, Any]],
    values: Mapping[str, Any],
    *,
    renamed: Optional[Mapping[str, str]] = None,
    out: Optional[Path] = None,
) -> dict[str, Any]:
    """Merge ``style_overrides`` with the v4 values of an op's explicit parameters.

    Parameters
    ----------
    op_name : str
        Op id for error messages.
    style_overrides : mapping, optional
        v4 keyword arguments given by the caller.
    values : mapping
        v4 keyword -> value of the op's explicit parameters.
    renamed : mapping, optional
        v4 keyword -> op parameter, for parameters renamed by §5.8.
    out : Path, optional
        Output path; passed to the plot as ``save``.

    Returns
    -------
    dict
        Keyword arguments for the v4 parameter registry and the plot function.
    """
    renamed = dict(renamed or {})
    overrides = dict(style_overrides or {})
    for key in overrides:
        if key in renamed:
            raise UsageError(f"{op_name}: style_overrides key {key!r} is the parameter {renamed[key]!r}")
        if key in values or key in _OP_OWNED or key in renamed.values():
            raise UsageError(f"{op_name}: {key!r} is not a style key; pass it as a parameter of the op")
    params = {**overrides, **values}
    params["save"] = str(out) if out is not None else False
    return params


def save_if_missing(fig: Any, out: Optional[Path]) -> None:
    """Write ``fig`` to ``out`` when the plot function did not (it saves through ``save``)."""
    if out is not None and not Path(out).exists():
        fig.savefig(out, bbox_inches="tight")


def viz_op_doc(
    key: str,
    mode: Optional[str] = None,
    *,
    replaced: Optional[Mapping[str, str]] = None,
    fixed: tuple[str, ...] = (),
) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Append the ``style_overrides`` keys of a plot op as an ``Other Parameters`` section.

    The op's own docstring (summary, ``Parameters``, ``Returns``) is kept; the section lists
    the v4 keywords allowed for ``key``/``mode`` in the viz parameter registry, minus the
    op's own parameters, the v4 names in ``replaced`` (v4 name -> renamed op parameter) and
    the v4 names in ``fixed`` (set by the op itself, e.g. ``mode`` of ``plot_manhattan``).
    """

    def deco(func: Callable[..., Any]) -> Callable[..., Any]:
        from gwaslab.viz.components.doc import build_style_override_entries

        own = frozenset(inspect.signature(inspect.unwrap(func)).parameters) - {"self"}
        entries = build_style_override_entries(
            key, mode, exclude=own | frozenset(replaced or {}) | frozenset(fixed) | {"save", "log", "verbose"},
        )
        doc = inspect.cleandoc(func.__doc__ or "")
        if entries:
            doc = doc.rstrip() + "\n\nOther Parameters\n----------------\n" + "\n".join(entries)
        func.__doc__ = doc + "\n"
        func.__style_replaced__ = dict(replaced or {})  # type: ignore[attr-defined]
        func.__style_fixed__ = frozenset(fixed)  # type: ignore[attr-defined]
        wrapped = getattr(func, "__wrapped__", None)
        if wrapped is not None:
            wrapped.__doc__ = func.__doc__
        return func

    return deco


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
