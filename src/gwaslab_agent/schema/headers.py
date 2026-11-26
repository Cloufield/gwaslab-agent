"""L0 schema: the reserved-column registry (ARCHITECTURE.md §3 `schema/headers`).

A kind says how a value behaves (dtype, accepted dtype classes, sanity range, allele flip);
a header names a column, its kind and only what differs. Headers are declared in packs under
``data/headers/`` and merged here at import; extensions add packs with :func:`register`.

Consumers ask the registry instead of holding column lists: :func:`canonical_dtype`,
:func:`is_valid_dtype`, :func:`cast_frame`, :func:`sanity_range`, :func:`flip_plan`,
:func:`order`, :func:`load_keywords`, :func:`table`.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Optional

import pandas as pd

from gwaslab_agent.common.package_data import DATA_DIR

HEADER_DIR = DATA_DIR / "headers"
PACKS = ("core", "meta", "qtl", "finemap", "annotation", "provenance")

FLIP_OPS = ("none", "negate", "invert", "complement", "reverse")
ACCEPT_CLASSES = ("int", "int64", "float", "string", "arrow_string", "category", "bool")
_STUDY_SUFFIX = re.compile(r"^(.+)_(\d+)$")


@dataclass(frozen=True)
class Kind:
    name: str
    dtype: str
    polars: str
    accept: tuple[str, ...]
    range: Optional[tuple[float, float]]
    flip: str
    description: str = ""


@dataclass(frozen=True)
class Header:
    name: str
    kind: Kind
    group: str
    pack: str
    description: str = ""
    keyword: Optional[str] = None
    dtype: str = ""
    accept: tuple[str, ...] = ()
    range: Optional[tuple[float, float]] = None
    bound: Optional[tuple[str, str]] = None  # (estimate, "lower" | "upper")
    pair: Optional[str] = None
    deprecated: Optional[str] = None  # the header that replaces this one
    values: tuple[str, ...] = ()

    @property
    def polars(self) -> str:
        return self.kind.polars

    @property
    def flip(self) -> str:
        """Allele-flip rule: "swap" for a pair, else the kind's rule."""
        return "swap" if self.pair else self.kind.flip


class HeaderError(ValueError):
    """A pack contradicts the registry (duplicate name or keyword, unknown kind, dangling reference)."""


def _range(value: Any) -> Optional[tuple[float, float]]:
    if value is None:
        return None
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise HeaderError(f"range must be [low, high] or null, got {value!r}")
    return tuple(float("inf") if v == "Inf" else float("-inf") if v == "-Inf" else v for v in value)


_UNSET = object()


class Registry:
    """Kinds, groups and headers merged from packs; checked on every :meth:`add_pack`."""

    def __init__(self, kinds_doc: Mapping[str, Any]):
        self.groups: dict[str, bool] = {g["name"]: bool(g.get("shared")) for g in kinds_doc["groups"]}
        self.kinds: dict[str, Kind] = {}
        for name, k in kinds_doc["kinds"].items():
            accept = tuple(k["accept"])
            if k["flip"] not in FLIP_OPS:
                raise HeaderError(f"kind {name}: unknown flip {k['flip']!r}")
            if not set(accept) <= set(ACCEPT_CLASSES):
                raise HeaderError(f"kind {name}: unknown accept class in {accept}")
            if not _dtype_in_classes(k["dtype"], accept):
                raise HeaderError(f"kind {name}: dtype {k['dtype']} is outside its accept classes {accept}")
            self.kinds[name] = Kind(name, k["dtype"], k["polars"], accept, _range(k.get("range")), k["flip"],
                                    k.get("description", ""))
        self.headers: dict[str, Header] = {}
        self.passthrough: set[str] = set()

    def add_pack(self, pack: str, headers: Mapping[str, Mapping[str, Any]],
                 passthrough: Iterable[str] = ()) -> None:
        new: dict[str, Header] = {}
        for name, spec in headers.items():
            if name in self.headers or name in new:
                raise HeaderError(f"{pack}: header {name} is already registered")
            kind = self.kinds.get(spec.get("kind"))
            if kind is None:
                raise HeaderError(f"{pack}: header {name} has unknown kind {spec.get('kind')!r}")
            if spec.get("group") not in self.groups:
                raise HeaderError(f"{pack}: header {name} has unknown group {spec.get('group')!r}")
            accept = tuple(spec.get("accept", kind.accept))
            dtype = spec.get("dtype", kind.dtype)
            if not set(accept) <= set(ACCEPT_CLASSES) or not _dtype_in_classes(dtype, accept):
                raise HeaderError(f"{pack}: header {name} dtype {dtype} is outside its accept classes {accept}")
            rng = spec.get("range", _UNSET)
            new[name] = Header(
                name=name, kind=kind, group=spec["group"], pack=pack,
                description=spec.get("description", ""), keyword=spec.get("keyword"),
                dtype=dtype, accept=accept,
                range=kind.range if rng is _UNSET else _range(rng),
                bound=tuple(spec["bound"]) if spec.get("bound") else None,
                pair=spec.get("pair"), deprecated=spec.get("deprecated"),
                values=tuple(spec.get("values", ())),
            )
        merged = {**self.headers, **new}
        _check_references(merged)
        _check_keywords(merged)
        clash = set(passthrough) & set(merged)
        if clash:
            raise HeaderError(f"{pack}: passthrough columns are registered headers: {sorted(clash)}")
        self.headers = merged
        self.passthrough |= set(passthrough)


def _check_references(headers: Mapping[str, Header]) -> None:
    for h in headers.values():
        if h.pair is not None:
            other = headers.get(h.pair)
            if other is None or other.pair != h.name:
                raise HeaderError(f"header {h.name}: pair {h.pair} must exist and point back")
        if h.bound is not None:
            estimate, side = h.bound
            if estimate not in headers or side not in ("lower", "upper"):
                raise HeaderError(f"header {h.name}: bound {h.bound} must name a header and lower/upper")
            if headers[estimate].kind.flip != h.kind.flip:
                raise HeaderError(f"header {h.name}: a bound flips like its estimate {estimate}")
        if h.deprecated is not None and h.deprecated not in headers:
            raise HeaderError(f"header {h.name}: replacement {h.deprecated} is not registered")


def _check_keywords(headers: Mapping[str, Header]) -> None:
    seen: dict[str, str] = {}
    for h in headers.values():
        if h.keyword is None:
            continue
        if h.keyword in seen:
            raise HeaderError(f"keyword {h.keyword!r} names both {seen[h.keyword]} and {h.name}")
        seen[h.keyword] = h.name


# ---- dtype classes -------------------------------------------------------------------------

def _dtype_classes(dtype: Any) -> set[str]:
    """Accept classes a dtype belongs to (``"string[pyarrow]"`` is both string and arrow_string)."""
    try:
        dtype = pd.api.types.pandas_dtype(dtype)
    except TypeError:
        return set()
    if isinstance(dtype, pd.CategoricalDtype):
        return {"category"}
    if isinstance(dtype, pd.StringDtype):
        return {"string", "arrow_string"} if dtype.storage == "pyarrow" else {"string"}
    if pd.api.types.is_bool_dtype(dtype):
        return {"bool"}
    if pd.api.types.is_integer_dtype(dtype):
        return {"int", "int64"} if dtype.itemsize == 8 else {"int"}
    if pd.api.types.is_float_dtype(dtype):
        return {"float"}
    if dtype == object:
        return {"string"}
    return set()


def _dtype_in_classes(dtype: Any, accept: Iterable[str]) -> bool:
    return bool(_dtype_classes(dtype) & set(accept))


# ---- the default registry -----------------------------------------------------------------

def _read(name: str) -> Any:
    return json.loads((HEADER_DIR / f"{name}.json").read_text(encoding="utf-8"))


def _default_registry() -> Registry:
    reg = Registry(_read("kinds"))
    for pack in PACKS:
        reg.add_pack(pack, _read(pack)["headers"])
    reg.add_pack("passthrough", {}, _read("passthrough")["columns"])
    return reg


REGISTRY = _default_registry()


def register(pack: str, headers: Mapping[str, Mapping[str, Any]], passthrough: Iterable[str] = ()) -> None:
    """Add an extension pack to the registry, under the same checks as the shipped packs."""
    REGISTRY.add_pack(pack, headers, passthrough)


# ---- API ---------------------------------------------------------------------------------------

def get(column: str) -> Optional[Header]:
    """Header of a column, resolving a study suffix (``BETA_2`` -> BETA); None if unregistered."""
    if not isinstance(column, str):
        return None
    h = REGISTRY.headers.get(column)
    if h is not None:
        return h
    m = _STUDY_SUFFIX.match(column)
    return REGISTRY.headers.get(m.group(1)) if m else None


def study_suffix(column: str) -> str:
    """``"_2"`` for ``BETA_2``, ``""`` for a registered or unregistered plain name."""
    if not isinstance(column, str) or column in REGISTRY.headers:
        return ""
    m = _STUDY_SUFFIX.match(column)
    return f"_{m.group(2)}" if m and m.group(1) in REGISTRY.headers else ""


def is_passthrough(column: str) -> bool:
    return column in REGISTRY.passthrough


def canonical_dtype(column: str) -> Optional[str]:
    """The only cast target of a reserved column; None if unregistered."""
    h = get(column)
    return h.dtype if h else None


def is_valid_dtype(column: str, dtype: Any) -> bool:
    """Whether ``dtype`` is in an accept class of the column (unregistered columns: always)."""
    h = get(column)
    return True if h is None else _dtype_in_classes(dtype, h.accept)


def cast_frame(frame: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, str]]:
    """Cast registered columns outside their accept classes to the canonical dtype.

    Returns the frame and ``{column: "old -> new"}`` for each cast; a column whose values do
    not fit is left as read and reported as ``"old -> new failed"``.
    """
    changes: dict[str, str] = {}
    for col in frame.columns:
        if not isinstance(col, str) or is_valid_dtype(col, frame[col].dtype):
            continue
        target = canonical_dtype(col)
        before = str(frame[col].dtype)
        try:
            frame[col] = frame[col].astype(target)
            changes[col] = f"{before} -> {target}"
        except (TypeError, ValueError):
            changes[col] = f"{before} -> {target} failed"
    return frame, changes


def sanity_range(column: str) -> Optional[tuple[float, float]]:
    h = get(column)
    return h.range if h else None


def flip_plan(columns: Iterable[str]) -> list[tuple[str, str, Optional[str]]]:
    """How swapping EA and NEA changes each present column.

    Entries are ``(column, op, source)``: the new value of ``column`` is ``op`` applied to the
    old value of ``source`` (``None`` means the column itself). Bounds take the opposite bound
    as source under negate/invert; a bound whose opposite is absent gets op ``"unknown"``
    (its new value cannot be computed). Pairs use op ``"swap"``. Columns that do not change
    are left out. Study suffixes are kept (``BETA_95L_2`` reads ``BETA_95U_2``).
    """
    present = list(columns)
    names = set(present)
    plan = []
    for col in present:
        h = get(col)
        if h is None or h.flip == "none":
            continue
        suffix = study_suffix(col)
        if h.flip == "swap":
            if h.pair + suffix in names:
                plan.append((col, "swap", h.pair + suffix))
            continue
        source = None
        if h.bound is not None and h.flip in ("negate", "invert"):
            estimate, side = h.bound
            other = next((o.name for o in REGISTRY.headers.values()
                          if o.bound == (estimate, "upper" if side == "lower" else "lower")), None)
            source = other + suffix if other and other + suffix in names else None
            if source is None:
                plan.append((col, "unknown", None))
                continue
        plan.append((col, h.flip, source))
    return plan


def order(columns: Iterable[str]) -> list[str]:
    """Registered columns by group, then declaration order; then the others as given."""
    cols = list(columns)
    rank = {name: i for i, name in enumerate(REGISTRY.headers)}
    group_rank = {g: i for i, g in enumerate(REGISTRY.groups)}
    known = [c for c in cols if c in REGISTRY.headers]
    known.sort(key=lambda c: (group_rank[REGISTRY.headers[c].group], rank[c]))
    return known + [c for c in cols if c not in REGISTRY.headers]


def shared_columns() -> tuple[str, ...]:
    """Columns that appear once in a wide multi-study table (groups marked shared)."""
    return tuple(h.name for h in REGISTRY.headers.values() if REGISTRY.groups[h.group])


def load_keywords() -> dict[str, str]:
    """``load`` column parameter -> header."""
    return {h.keyword: h.name for h in REGISTRY.headers.values() if h.keyword}


def table() -> list[dict[str, Any]]:
    """One row per header, for the docs page, agent references and the CLI."""
    return [{"header": h.name, "kind": h.kind.name, "group": h.group, "pack": h.pack, "dtype": h.dtype,
             "range": list(h.range) if h.range else None, "flip": h.flip, "keyword": h.keyword,
             "description": h.description, "deprecated": h.deprecated}
            for h in REGISTRY.headers.values()]
