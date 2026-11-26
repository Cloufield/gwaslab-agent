"""Panel builders: prepared data -> :class:`gwaslab_agent.viz.layout.panel.Panel` (ARCHITECTURE.md §3 L3 viz).

Builders are shared by the fixed plots (``plot_manhattan``, ``plot_miami``,
``plot_region``, ``plot_stacked``) and the YAML layouts of ``gl.plot_panels``:

- :mod:`.association` — genome-wide -log10(P) panel (Manhattan; Miami halves).
- :mod:`.regional` — LD-coloured regional panel, gene track, PIP panel.
- :mod:`.kinds` — the built-in panel kinds and ``build_stack`` (``plot_stacked``, layouts).

A *panel kind* is a whole panel a layout can ask for by name
(``panels: [{kind: regional, data: t2d, ld_vcf: ref.vcf.gz}]``). Kinds are registered
with :func:`register_panel`, which records the parameters a layout entry may carry
(checked when the layout is read, listed by :func:`describe_panel`)::

    @register_panel("my_kind", params={"data": "sumstats name", "color": "a colour"})
    def build(entry, ctx) -> Panel: ...

``ctx`` is the layout context of ``gwaslab_agent.api.panels`` (region, ``data=`` mapping, log).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Mapping

from gwaslab_agent.common.errors import UsageError


@dataclass(frozen=True)
class PanelKind:
    """A registered panel kind: its builder and the parameters a layout entry may use."""

    name: str
    build: Callable[[Dict[str, Any], Any], Any]
    params: Mapping[str, str]
    doc: str = ""


_KINDS: Dict[str, PanelKind] = {}


def register_panel(kind: str, *, params: Mapping[str, str], doc: str = "") -> Callable:
    """Register ``build(entry, ctx) -> Panel`` (or a list of panels) as the panel kind ``kind``.

    Parameters
    ----------
    kind : str
        Name used as ``kind:`` in a layout.
    params : mapping
        Allowed entry keys -> one-line description (``kind``, ``title`` and
        ``height_ratio`` are always allowed).
    doc : str
        One line shown by :func:`describe_panel`.
    """

    def deco(fn):
        _KINDS[kind] = PanelKind(kind, fn, dict(params), doc or (fn.__doc__ or "").strip().split("\n")[0])
        return fn

    return deco


def get_panel(kind: str) -> PanelKind:
    _load_builtin()
    if kind not in _KINDS:
        raise UsageError(f"unknown panel kind {kind!r}; kinds: {', '.join(sorted(_KINDS))}")
    return _KINDS[kind]


def list_panels() -> List[str]:
    _load_builtin()
    return sorted(_KINDS)


def describe_panel(kind: str) -> str:
    """``kind: doc`` and one line per parameter."""
    k = get_panel(kind)
    lines = [f"{k.name}: {k.doc}"] + [f"  {p}: {d}" for p, d in k.params.items()]
    return "\n".join(lines)


def check_entry(kind: str, entry: Mapping[str, Any]) -> None:
    """UsageError for keys of a layout entry that ``kind`` does not take."""
    k = get_panel(kind)
    extra = sorted(set(entry) - set(k.params) - {"kind", "title", "height_ratio"})
    if extra:
        raise UsageError(f"panel kind {kind!r}: unknown key(s) {', '.join(extra)}; "
                         f"allowed: {', '.join(k.params)}")


def _load_builtin() -> None:
    from gwaslab_agent.viz.panels import kinds  # noqa: F401  (registers the built-in kinds)


__all__ = ["PanelKind", "check_entry", "describe_panel", "get_panel", "list_panels", "register_panel"]
