"""Plot themes: one validated style mapping for every plot (ARCHITECTURE.md §3 L3 viz, rule 5, 11).

Files (package data):

- ``style_schema.yaml`` — every style key, as a dotted name with its type.
- ``gwaslab.yaml`` — the theme (GWASLab v4 colours on journal sizes); sets every key.

A user theme is a YAML file passed as ``style=`` — a sparse override of ``gwaslab.yaml``.

API::

    style = resolve_style("gwaslab", {"scatter.size": 4, "figure.width": "double"})
    style["font.size"]          # 7
    style.section("scatter")    # {"size": 4, "marker": "o", ...}
    with style_context(style):  # plt.rc_context; nothing leaks into global rcParams
        fig, axes = make_figure(style, height_ratios=[3, 1])   # gwaslab_agent.viz.layout.figure

Layers registered outside gwaslab add their own section with
:func:`register_style_section`. Unknown keys, unknown themes and wrong value types raise
:class:`gwaslab_agent.common.errors.UsageError` naming the key and the closest valid keys.
"""

from __future__ import annotations

import contextlib
import contextvars
import difflib
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Mapping, Optional, Union

import yaml

from gwaslab_agent.common.errors import UsageError

THEMES_DIR = Path(__file__).resolve().parent
SCHEMA_FILE = THEMES_DIR / "style_schema.yaml"
BASE_THEME = "gwaslab"
#: Named figure widths in mm (Nature: 89 mm single, 120 mm 1.5-column, 183 mm double).
FIGURE_WIDTHS_MM = {"single": 89.0, "onehalf": 120.0, "double": 183.0}
_THEME_KEY = "theme"  # top-level block of a theme file holding its description


# --------------------------------------------------------------------------- schema / files

@lru_cache(maxsize=1)
def _file_schema() -> Dict[str, Dict[str, Any]]:
    with open(SCHEMA_FILE, encoding="utf-8") as f:
        return yaml.safe_load(f)


#: Sections added by :func:`register_style_section` (plugin layers): schema and defaults.
_EXTRA_SCHEMA: Dict[str, Dict[str, Any]] = {}
_EXTRA_DEFAULTS: Dict[str, Any] = {}


def style_schema() -> Dict[str, Dict[str, Any]]:
    """Dotted style key -> spec (``type``, ``doc``, optional ``nullable``, ``choices``, ...)."""
    if not _EXTRA_SCHEMA:
        return _file_schema()
    return {**_file_schema(), **_EXTRA_SCHEMA}


def register_style_section(name: str, schema: Mapping[str, Mapping[str, Any]],
                           defaults: Mapping[str, Any]) -> None:
    """Add a style section for a layer registered outside gwaslab (``@register_layer``).

    Parameters
    ----------
    name : str
        Section name (``style.section(name)``); must not be a built-in section.
    schema : mapping
        Key within the section -> spec, as in ``style_schema.yaml``
        (``{"color": {"type": "color", "doc": "bar colour"}}``).
    defaults : mapping
        A value for every key of ``schema`` (what ``gwaslab`` uses; a theme file and
        ``style_overrides`` may change them as ``"<name>.<key>"``).

    Raises
    ------
    UsageError
        Built-in section, missing or unknown defaults, or a default of the wrong type.
    """
    if any(k == name or k.startswith(name + ".") for k in _file_schema()):
        raise UsageError(f"style section {name!r} is built in; choose another name")
    missing = sorted(set(schema) - set(defaults))
    extra = sorted(set(defaults) - set(schema))
    if missing or extra:
        raise UsageError(f"register_style_section({name!r}): defaults missing {missing}, unknown {extra}")
    old = {k: v for k, v in _EXTRA_SCHEMA.items() if k.startswith(name + ".")}
    for k in old:
        _EXTRA_SCHEMA.pop(k)
        _EXTRA_DEFAULTS.pop(k, None)
    _EXTRA_SCHEMA.update({f"{name}.{k}": dict(v) for k, v in schema.items()})
    try:
        for k, v in defaults.items():
            _EXTRA_DEFAULTS[f"{name}.{k}"] = validate_value(f"{name}.{k}", v, where=f"style section {name!r}")
    except UsageError:
        for k in schema:
            _EXTRA_SCHEMA.pop(f"{name}.{k}", None)
            _EXTRA_DEFAULTS.pop(f"{name}.{k}", None)
        _EXTRA_SCHEMA.update(old)
        raise
    _base_values.cache_clear()


def style_keys(prefix: Optional[str] = None) -> List[str]:
    """All style keys, or those of one section (``style_keys("scatter")``)."""
    keys = list(style_schema())
    if prefix is None:
        return keys
    return [k for k in keys if k == prefix or k.startswith(prefix + ".")]


def list_themes() -> List[Dict[str, str]]:
    """Installed themes: ``[{"name", "description", "base"}]`` (just ``gwaslab``)."""
    out = []
    for path in sorted(THEMES_DIR.glob("*.yaml")):
        if path == SCHEMA_FILE:
            continue
        raw = _read_yaml(path)
        meta = raw.get(_THEME_KEY) or {}
        out.append({"name": path.stem, "description": str(meta.get("description", "")),
                    "base": "" if path.stem == BASE_THEME else BASE_THEME})
    out.sort(key=lambda t: (t["name"] != BASE_THEME, t["name"]))
    return out


def _read_yaml(path: Path) -> Dict[str, Any]:
    with open(path, encoding="utf-8") as f:
        data = yaml.safe_load(f) or {}
    if not isinstance(data, dict):
        raise UsageError(f"theme file {path} must be a mapping")
    return data


def flatten(mapping: Mapping[str, Any], prefix: str = "") -> Dict[str, Any]:
    """Nested mapping -> dotted keys; lists and scalars are leaves.

    A key that is itself a style key (``palette``) is a leaf even if its value were a
    mapping; keys already dotted (``"scatter.size"``) pass through.
    """
    schema = style_schema()
    out: Dict[str, Any] = {}
    for key, value in mapping.items():
        dotted = f"{prefix}{key}"
        if isinstance(value, Mapping) and dotted not in schema:
            out.update(flatten(value, dotted + "."))
        else:
            out[dotted] = value
    return out


def _theme_values(name_or_path: Union[str, Path]) -> Dict[str, Any]:
    path = Path(name_or_path)
    if path.suffix in (".yaml", ".yml"):
        if not path.exists():
            raise UsageError(f"theme file not found: {path}", hint_command="gwaslab-agent list styles")
    else:
        path = THEMES_DIR / f"{name_or_path}.yaml"
        if not path.exists() or path == SCHEMA_FILE:
            names = [t["name"] for t in list_themes()]
            raise UsageError(f"unknown style {name_or_path!r}; themes: {', '.join(names)}"
                             + _suggest(str(name_or_path), names), hint_command="gwaslab-agent list styles")
    raw = _read_yaml(path)
    raw.pop(_THEME_KEY, None)
    return flatten(raw)


# --------------------------------------------------------------------------- validation

def _suggest(key: str, candidates: List[str]) -> str:
    close = difflib.get_close_matches(key, candidates, n=3, cutoff=0.5)
    if not close:  # same section, e.g. "scatter.sise" -> scatter.*
        head = key.split(".")[0]
        close = [c for c in candidates if c.split(".")[0] == head][:5]
    return f"; did you mean {', '.join(close)}?" if close else ""


def _is_color(value: Any) -> bool:
    from matplotlib.colors import is_color_like

    return isinstance(value, str) and is_color_like(value)


def _check_scalar(kind: str, value: Any) -> bool:
    if kind == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if kind == "int":
        return isinstance(value, int) and not isinstance(value, bool)
    if kind == "bool":
        return isinstance(value, bool)
    if kind == "str":
        return isinstance(value, str)
    if kind == "color":
        return _is_color(value)
    raise AssertionError(f"unknown schema type {kind}")


def validate_value(key: str, value: Any, where: str = "style_overrides") -> Any:
    """Check one value against the schema; return it normalised (tuples -> lists).

    Raises
    ------
    UsageError
        Unknown key (with the closest keys) or a value of the wrong type.
    """
    schema = style_schema()
    if key not in schema:
        raise UsageError(f"unknown style key {key!r} in {where}" + _suggest(key, list(schema)),
                         hint_command="gwaslab-agent describe viz.<plot>")
    spec = schema[key]
    kind = spec["type"]
    if value is None:
        if spec.get("nullable"):
            return None
        raise UsageError(f"style key {key!r} in {where} cannot be null ({spec.get('doc', kind)})")
    ok = True
    if kind == "width":
        ok = (isinstance(value, str) and value in FIGURE_WIDTHS_MM) or _check_scalar("number", value)
        if ok and not isinstance(value, str) and value <= 0:
            ok = False
    elif kind == "enum":
        ok = value in spec["choices"]
    elif kind.startswith("list["):
        inner = kind[5:-1]
        if isinstance(value, tuple):
            value = list(value)
        ok = isinstance(value, list) and all(_check_scalar(inner, v) for v in value)
        if ok and "length" in spec and len(value) != spec["length"]:
            ok = False
        if ok and len(value) < spec.get("min_length", 0):
            ok = False
        if ok and spec.get("increasing") and any(b <= a for a, b in zip(value, value[1:])):
            ok = False
    else:
        ok = _check_scalar(kind, value)
    if ok and kind in ("number", "int"):
        if "min" in spec and value < spec["min"] or "max" in spec and value > spec["max"]:
            ok = False
    if not ok:
        detail = kind
        if kind == "enum":
            detail = "one of " + ", ".join(map(str, spec["choices"]))
        elif kind == "width":
            detail = "single, onehalf, double or a positive number (mm)"
        if "length" in spec:
            detail += f" of length {spec['length']}"
        if "min_length" in spec:
            detail += f" of at least {spec['min_length']} value(s)"
        if spec.get("increasing"):
            detail += ", strictly increasing"
        if "min" in spec or "max" in spec:
            detail += f" in [{spec.get('min', '-inf')}, {spec.get('max', 'inf')}]"
        raise UsageError(f"style key {key!r} in {where} must be {detail}; got {value!r}")
    return value


# --------------------------------------------------------------------------- Style

class Style(Mapping[str, Any]):
    """A resolved, validated theme: read-only mapping of dotted key -> value.

    Attributes
    ----------
    name : str
        Theme the values came from (``"gwaslab"`` or a theme file path).
    explicit : frozenset of str
        Keys set by a theme file or by overrides (not inherited from ``gwaslab``);
        plots with their own default for a key (:func:`genome_wide`) keep these.
    """

    __slots__ = ("name", "_values", "explicit")

    def __init__(self, name: str, values: Dict[str, Any], explicit: Iterable[str] = ()) -> None:
        self.name = name
        self._values = dict(values)
        self.explicit = frozenset(explicit)

    def __getitem__(self, key: str) -> Any:
        try:
            return self._values[key]
        except KeyError:
            raise UsageError(f"unknown style key {key!r}" + _suggest(key, list(self._values))) from None

    def __iter__(self) -> Iterator[str]:
        return iter(self._values)

    def __len__(self) -> int:
        return len(self._values)

    def __repr__(self) -> str:
        return f"Style({self.name!r}, {len(self)} keys)"

    def section(self, prefix: str) -> Dict[str, Any]:
        """Values of one section without the prefix: ``section("ld") -> {"bins": ..., "colors": ...}``.

        This is what a layer receives as ``style_section``.
        """
        n = len(prefix) + 1
        return {k[n:]: v for k, v in self._values.items() if k.startswith(prefix + ".")}

    def with_overrides(self, overrides: Optional[Mapping[str, Any]], where: str = "style_overrides") -> "Style":
        """New style with validated overrides (dotted or nested keys); ``where`` names
        their source in error messages."""
        if overrides is None:
            return self
        if not isinstance(overrides, Mapping):
            raise UsageError(f"{where} must be a mapping of style keys to values, e.g. {{'scatter.size': 4}}; "
                             f"got {type(overrides).__name__} {overrides!r}")
        if not overrides:
            return self
        values = dict(self._values)
        flat = flatten(overrides)
        for key, value in flat.items():
            values[key] = validate_value(key, value, where=where)
        return Style(self.name, values, self.explicit | set(flat))

    def as_dict(self) -> Dict[str, Any]:
        return dict(self._values)

    def rc_params(self) -> Dict[str, Any]:
        """matplotlib rcParams for this style (applied by :func:`style_context`)."""
        from cycler import cycler

        v = self._values
        spines = set(v["axes.spines"])
        rc: Dict[str, Any] = {
            # the theme families by name, so a figure drawn after the context exits
            # (Jupyter display, fig.savefig) keeps them; sans-serif as the fallback
            "font.family": [*v["font.family"], "sans-serif"],
            "font.sans-serif": list(v["font.family"]),
            "font.size": v["font.size"],
            "axes.labelsize": v["font.label_size"],
            "axes.titlesize": v["font.title_size"],
            "xtick.labelsize": v["font.size"],
            "ytick.labelsize": v["font.size"],
            "legend.fontsize": v["font.size"],
            "legend.title_fontsize": v["font.size"],
            "legend.frameon": False,
            "mathtext.default": "regular",
            "axes.linewidth": v["axes.linewidth"],
            "axes.grid": v["axes.grid"],
            "axes.facecolor": v["axes.facecolor"],
            "axes.edgecolor": v["axes.label_color"],
            "axes.labelcolor": v["axes.label_color"],
            "xtick.color": v["axes.label_color"],
            "ytick.color": v["axes.label_color"],
            "axes.prop_cycle": cycler(color=list(v["palette"])),
            "figure.facecolor": v["figure.facecolor"],
            "errorbar.capsize": v["errorbar.capsize"],
            "lines.linewidth": v["axes.linewidth"],
            "savefig.dpi": v["save.dpi"],
            "savefig.facecolor": v["save.facecolor"],
            "savefig.transparent": v["save.transparent"],
            "savefig.bbox": "tight" if v["save.bbox"] == "tight" else "standard",
            "pdf.fonttype": v["save.pdf_fonttype"],
            "ps.fonttype": v["save.pdf_fonttype"],
            "svg.fonttype": v["save.svg_fonttype"],
        }
        for side in ("left", "bottom", "right", "top"):
            rc[f"axes.spines.{side}"] = side in spines
        for axis in ("xtick", "ytick"):
            rc[f"{axis}.direction"] = v["axes.tick_direction"]
            rc[f"{axis}.major.width"] = v["axes.tick_width"]
            rc[f"{axis}.minor.width"] = v["axes.tick_width"]
            rc[f"{axis}.major.size"] = v["axes.tick_length"]
            rc[f"{axis}.minor.size"] = v["axes.tick_length"] / 2
        return rc


def resolve_style(style: Union[str, Path, Style, None] = BASE_THEME,
                  overrides: Optional[Mapping[str, Any]] = None, where: str = "style_overrides") -> Style:
    """Resolve a theme name (or ``.yaml`` path) plus overrides into a validated :class:`Style`.

    Parameters
    ----------
    style : str or Path or Style, optional
        ``"gwaslab"`` (the theme; also for None), a theme YAML file (a sparse override of
        ``gwaslab.yaml``), or an already resolved Style.
    overrides : dict, optional
        Dotted keys from ``style_schema.yaml`` (``{"scatter.size": 4}``); nested
        mappings (``{"scatter": {"size": 4}}``) are accepted too.
    where : str
        Source of ``overrides`` named in error messages (``"layout figure"``).

    Raises
    ------
    UsageError
        Unknown theme, unknown key, wrong type, or ``overrides`` not a mapping.
    """
    if style is None:
        style = BASE_THEME
    if isinstance(style, Style):
        return style.with_overrides(overrides, where=where)
    if not isinstance(style, (str, Path)):
        raise UsageError(f"style must be a theme name, a theme .yaml file or a resolved Style; got {style!r}",
                         hint_command="gwaslab-agent list styles")
    base = _base_values()
    values = dict(base)
    name = str(style)
    theme: Dict[str, Any] = {}
    if name != BASE_THEME:
        theme = _theme_values(style)
        for key, value in theme.items():
            values[key] = validate_value(key, value, where=f"theme {name!r}")
    return Style(name, values, theme).with_overrides(overrides, where=where)


def ordered_colors(style: Style, n: int) -> List[str]:
    """``n`` colours from light to dark along ``sequential.colors`` (ordered series).

    One series gets the dark end. Used where the series have an order (power levels,
    sample sizes), so the colour shows it.
    """
    from matplotlib.colors import LinearSegmentedColormap, to_hex

    light, dark = style["sequential.colors"]
    if n <= 1:
        return [dark][:max(n, 0)] or []
    cmap = LinearSegmentedColormap.from_list("sequential", [light, dark])
    return [to_hex(cmap(i / (n - 1))) for i in range(n)]


#: Width of genome-wide figures (Manhattan, MQQ, Miami, stacked Manhattan, SNP density)
#: unless the theme or the caller sets ``figure.width``.
GENOME_WIDE_WIDTH = "double"

#: Marker diameters (pt) of genome-wide figures unless the theme or the caller sets them:
#: a million points on one page width merge into bars at the base ``scatter.size``.
GENOME_WIDE_SIZES = {"scatter.size": 1.6, "highlight.size": 2.0}


def genome_wide(style: Style) -> Style:
    """``style`` with the genome-wide width and marker sizes, unless set explicitly.

    Twenty-odd chromosomes and their labels need a full page width
    (:data:`GENOME_WIDE_WIDTH`), and a million points need small markers
    (:data:`GENOME_WIDE_SIZES`); a theme or ``style_overrides`` setting a key wins.
    """
    defaults = {"figure.width": GENOME_WIDE_WIDTH, **GENOME_WIDE_SIZES}
    changes = {k: v for k, v in defaults.items() if k not in style.explicit}
    if not changes:
        return style
    return Style(style.name, {**style.as_dict(), **changes}, style.explicit)


@lru_cache(maxsize=1)
def _base_values() -> Dict[str, Any]:
    values = _theme_values(THEMES_DIR / f"{BASE_THEME}.yaml")
    for key, value in values.items():
        validate_value(key, value, where=f"theme {BASE_THEME!r}")
    values.update(_EXTRA_DEFAULTS)
    missing = [k for k in style_schema() if k not in values]
    if missing:  # package bug, not a user error
        raise AssertionError(f"{BASE_THEME}.yaml does not set {missing}")
    return values


_ACTIVE: "contextvars.ContextVar[Optional[Style]]" = contextvars.ContextVar("gwaslab_style", default=None)


@contextlib.contextmanager
def style_context(style: Union[Style, str, None] = None,
                  overrides: Optional[Mapping[str, Any]] = None) -> Iterator[Style]:
    """Apply a style through ``matplotlib.pyplot.rc_context`` (no global rcParams change).

    Create the figure and draw every layer inside the block: matplotlib reads rcParams
    when artists are created. Yields the resolved :class:`Style`.
    """
    import matplotlib.pyplot as plt

    resolved = resolve_style(style if style is not None else BASE_THEME, overrides)
    token = _ACTIVE.set(resolved)
    try:
        with plt.rc_context(resolved.rc_params()):
            yield resolved
    finally:
        _ACTIVE.reset(token)


def active_style() -> Style:
    """The style of the innermost :func:`style_context` (the base theme outside one); for
    code that gets only a style section, such as a layer drawing a legend."""
    style = _ACTIVE.get()
    return style if style is not None else resolve_style(BASE_THEME)


__all__ = [
    "FIGURE_WIDTHS_MM", "GENOME_WIDE_SIZES", "GENOME_WIDE_WIDTH", "Style", "active_style", "flatten", "genome_wide", "list_themes", "ordered_colors", "register_style_section", "resolve_style",
    "style_context", "style_keys", "style_schema", "validate_value",
]
