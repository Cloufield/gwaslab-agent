"""L0 common: the ``@op`` decorator, op schemas and the ops manifest (ARCHITECTURE.md §4.1, §4.7).

An op is declared once, in L4, with ``@op``. Everything else (the CLI parser, ``describe``,
pipeline validation, the skill references) reads the schema extracted here, through the
committed manifest ``gwaslab/data/ops_manifest.json``.
"""

from __future__ import annotations

import contextvars
import datetime
import enum
import functools
import hashlib
import importlib.util
import inspect
import json
import os
import re
import shutil
import time
import typing
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional, Sequence

from gwaslab.common.errors import DependencyError, InputError, UsageError
from gwaslab.common.extras import extra_of, missing_extra
from gwaslab.common.package_data import DATA_DIR

MANIFEST_PATH = DATA_DIR / "ops_manifest.json"

GROUPS = ("io", "qc", "harmonize", "ops", "analysis", "viz", "multi", "reference", "config")
INPUTS = ("none", "sumstats", "multi")
OUTPUTS = ("sumstats", "multi", "table", "figure", "value", "files")
REQUIRE_PREFIXES = ("tool:", "extra:", "ref:")

#: Parameters of implementation functions that never become op parameters.
IMPLEMENTATION_ONLY = frozenset({
    "self", "sumstats_obj", "sumstats", "insumstats", "insumstats_or_dataframe", "log", "meta",
    "sumstats_or_dataframe", "data_or_dataframe", "gls", "common_sumstats",
})

#: Parameter names reserved for the CLI or forbidden by §5.8.
FORBIDDEN_PARAMS = frozenset({"inplace", "engine"})
#: v4 names replaced by the vocabulary of §5.8.
VOCABULARY = {
    "windowsizekb": "window_kb",
    "windowsize": "window_kb",
    "highlight_windowkb": "highlight_window_kb",
    "threshold": "sig_level",
}
#: Column-name parameters (§5.8): functions read reserved names instead.
COLUMN_PARAMS = frozenset({
    "snpid", "rsid", "chrom", "pos", "ea", "nea", "eaf", "beta", "se", "p", "mlog10p", "z", "n",
    "or_", "status", "ref", "alt",
})

OP_ATTR = "__gwaslab_op__"


@dataclass(frozen=True)
class OpMeta:
    """Declaration of one op, attached to the decorated function."""

    group: str
    input: str
    output: str
    name: Optional[str] = None
    n_inputs: Optional[str] = None
    needs: tuple[str, ...] = ()
    produces: tuple[str, ...] = ()
    requires: tuple[str, ...] = ()
    topic: Optional[str] = None
    see_also: Optional[str] = None
    params_from: Optional[Callable[..., Any]] = field(default=None, compare=False, repr=False)


def op(
    *,
    group: str,
    input: str,
    output: str,
    name: Optional[str] = None,
    n_inputs: Optional[str | int] = None,
    needs: Sequence[str] = (),
    produces: Sequence[str] = (),
    requires: Sequence[str] = (),
    topic: Optional[str] = None,
    see_also: Optional[str] = None,
    params_from: Optional[Callable[..., Any]] = None,
) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Declare an op.

    Parameters
    ----------
    group : str
        CLI group (one of ``GROUPS``).
    input : str
        ``none``, ``sumstats`` or ``multi``.
    output : str
        One of ``OUTPUTS``.
    name : str, optional
        Op name; defaults to the function name.
    n_inputs : str or int, optional
        ``2`` or ``">=2"``; only with ``input="multi"``.
    needs : sequence of str
        Reserved columns that must exist before the op runs.
    produces : sequence of str
        Reserved columns the op creates or rewrites.
    requires : sequence of str
        ``tool:<binary>``, ``tool:R:<package>``, ``extra:<module>``, ``ref:<name>`` or ``network``.
    topic : str
        Task category for the feature explorer, one of ``gwaslab/data/op_topics.yaml``.
    see_also : str, optional
        A second topic under which the op is also listed.
    params_from : callable, optional
        Transitional (until §8 step 5): the implementation whose signature defines the
        parameters of a method that still takes ``**kwargs``.
    """
    if group not in GROUPS:
        raise ValueError(f"unknown op group {group!r}")
    if input not in INPUTS:
        raise ValueError(f"unknown op input {input!r}")
    if output not in OUTPUTS:
        raise ValueError(f"unknown op output {output!r}")
    if n_inputs is not None and input != "multi":
        raise ValueError("n_inputs is only valid with input='multi'")
    if n_inputs is not None and str(n_inputs) not in ("2", ">=2"):
        raise ValueError("n_inputs must be 2 or '>=2'")
    if output == "figure" and "extra:matplotlib" not in requires:  # every figure needs gwaslab[viz]
        requires = (*requires, "extra:matplotlib")
    for req in requires:
        if req != "network" and not req.startswith(REQUIRE_PREFIXES):
            raise ValueError(f"bad requires entry {req!r}")
    meta = OpMeta(
        group=group, input=input, output=output, name=name,
        n_inputs=None if n_inputs is None else str(n_inputs),
        needs=tuple(needs), produces=tuple(produces), requires=tuple(requires),
        topic=topic, see_also=see_also, params_from=params_from,
    )

    def decorate(fn: Callable[..., Any]) -> Callable[..., Any]:
        op_id = f"{meta.group}.{meta.name or fn.__name__}"

        @functools.wraps(fn)
        def wrapper(*args: Any, **kwargs: Any) -> Any:
            try:
                return _run(*args, **kwargs)
            except ModuleNotFoundError as exc:  # optional package imported inside the op (§5.1)
                if extra_of(exc.name) is None:
                    raise
                raise missing_extra(exc.name) from exc

        def _run(*args: Any, **kwargs: Any) -> Any:
            if meta.requires:
                check_requires(meta.requires, given=kwargs)
            if meta.needs and meta.input in ("sumstats", "multi") and args:
                check_needs(args[0], meta.needs, op_name=op_id)
            outer = _DEPTH.get() == 0
            token = _DEPTH.set(_DEPTH.get() + 1)
            try:
                if not outer:
                    return fn(*args, **kwargs)
                obj = args[0] if meta.input in ("sumstats", "multi") and args else None
                rows_in = _rows(obj)
                started = time.time()
                result = fn(*args, **kwargs)
                target = obj if obj is not None else result
                record_step(target, op_id, _bound_params(fn, args, kwargs), started=started, rows_in=rows_in,
                            rows_out=_rows(result if hasattr(result, "data") else obj))
                return result
            finally:
                _DEPTH.reset(token)

        setattr(wrapper, OP_ATTR, meta)
        return wrapper

    return decorate


_DEPTH: contextvars.ContextVar[int] = contextvars.ContextVar("gwaslab_op_depth", default=0)
_FINGERPRINT_CHUNK = 1 << 20


def _rows(obj: Any) -> Optional[int]:
    try:  # instance attribute only: objects with a custom __getattr__ may recurse
        data = object.__getattribute__(obj, "data") if obj is not None else None
    except AttributeError:
        return None
    import pandas as pd

    return int(data.shape[0]) if isinstance(data, pd.DataFrame) else None


def fingerprint(path: str | Path) -> Optional[str]:
    """Fingerprint a file: blake2b of its size plus its first and last 1 MB (§4.9)."""
    p = Path(path)
    if not p.is_file():
        return None
    size = p.stat().st_size
    h = hashlib.blake2b(str(size).encode(), digest_size=16)
    with p.open("rb") as fh:
        h.update(fh.read(_FINGERPRINT_CHUNK))
        if size > _FINGERPRINT_CHUNK:
            fh.seek(max(size - _FINGERPRINT_CHUNK, _FINGERPRINT_CHUNK))
            h.update(fh.read(_FINGERPRINT_CHUNK))
    return h.hexdigest()


def _record_value(value: Any) -> Any:
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _record_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_record_value(v) for v in value]
    return f"<{type(value).__name__}>"


def record_step(obj: Any, op_id: str, params: dict[str, Any], *, started: float,
                rows_in: Optional[int], rows_out: Optional[int]) -> None:
    """Append a step record to ``obj.meta["gwaslab"]["steps"]`` (ARCHITECTURE.md §4.9).

    Objects without a ``meta`` dict (DataFrames, figures) are left alone.
    """
    meta_dict = getattr(obj, "meta", None)
    if not isinstance(meta_dict, dict):
        return
    from gwaslab.common.version import gwaslab_info

    resolved = {k: _record_value(v) for k, v in params.items() if k not in IMPLEMENTATION_ONLY}
    inputs = {}
    for k, v in params.items():
        if isinstance(v, (str, Path)) and len(str(v)) < 4096 and k not in ("out", "fmt"):
            fp = fingerprint(v) if os.path.sep in str(v) or Path(str(v)).suffix else None
            if fp:
                inputs[k] = {"path": str(v), "blake2b": fp}
    finished = time.time()
    record = {
        "op": op_id,
        "params": resolved,
        "inputs": inputs,
        "gwaslab_version": gwaslab_info().get("version"),
        "start": _iso(started),
        "end": _iso(finished),
        "elapsed_s": round(finished - started, 3),
        "rows_in": rows_in,
        "rows_out": rows_out,
    }
    meta_dict.setdefault("gwaslab", {}).setdefault("steps", []).append(record)


def _bound_params(fn: Callable[..., Any], args: tuple, kwargs: dict[str, Any]) -> dict[str, Any]:
    """The call's explicit arguments by name (defaults are not recorded)."""
    try:
        bound = inspect.signature(fn).bind_partial(*args, **kwargs)
    except TypeError:
        return dict(kwargs)
    params = dict(bound.arguments)
    for name, p in inspect.signature(fn).parameters.items():
        if p.kind is inspect.Parameter.VAR_KEYWORD and name in params:
            params.update(params.pop(name))
    return params


def _iso(ts: float) -> str:
    return datetime.datetime.fromtimestamp(ts, tz=datetime.timezone.utc).isoformat(timespec="seconds")


def check_requires(requires: Sequence[str], given: Optional[dict[str, Any]] = None) -> None:
    """Raise ``DependencyError`` when a tool or optional package is missing.

    A ``tool:<name>`` requirement is satisfied by an explicit path passed as the
    parameter of the same name (``plink2="/opt/plink2"``) as well as by ``PATH``.
    """
    given = given or {}
    for req in requires:
        if req.startswith("tool:") and not req.startswith("tool:R:") and given.get(req[5:]):
            continue
        if req.startswith("tool:R:"):
            if shutil.which("Rscript") is None:
                raise DependencyError(f"R is required (package {req[7:]}) but Rscript is not on PATH")
        elif req.startswith("tool:"):
            if shutil.which(req[5:]) is None:
                raise DependencyError(f"{req[5:]} is required but not found on PATH")
        elif req.startswith("extra:"):
            if importlib.util.find_spec(req[6:]) is None:
                raise missing_extra(req[6:])


def check_needs(obj: Any, needs: Sequence[str], *, op_name: str) -> None:
    """Raise ``InputError`` when columns in ``needs`` are missing from ``obj.data``."""
    columns = set(getattr(getattr(obj, "data", None), "columns", ()))
    missing = [c for c in needs if c not in columns]
    if missing:
        producer = _producer_of(missing[0])
        raise InputError(
            f"{op_name} needs column(s) {', '.join(missing)}",
            hint_op=producer,
            hint_command=(f"gwaslab {producer.replace('.', ' ', 1).replace('_', '-')} --in IN.gsf --out IN.gsf"
                          if producer else None),
        )


_PRODUCERS: dict[str, str] = {}


def _producer_of(column: str) -> Optional[str]:
    if not _PRODUCERS and MANIFEST_PATH.exists():
        register_producers(load_manifest(MANIFEST_PATH))
    return _PRODUCERS.get(column)


# --------------------------------------------------------------------------- schema


def _numpy_param_docs(doc: Optional[str]) -> dict[str, str]:
    """Map parameter name -> description from a NumPy ``Parameters`` section."""
    if not doc:
        return {}
    lines = inspect.cleandoc(doc).splitlines()
    out: dict[str, str] = {}
    in_section = False
    current: Optional[str] = None
    base_indent = 0
    for i, line in enumerate(lines):
        stripped = line.strip()
        nxt = lines[i + 1].strip() if i + 1 < len(lines) else ""
        if nxt and set(nxt) == {"-"} and stripped:
            in_section = stripped.lower() in ("parameters", "other parameters")
            current = None
            continue
        if set(stripped) == {"-"}:
            continue
        if not in_section:
            continue
        indent = len(line) - len(line.lstrip())
        m = re.match(r"^([A-Za-z_][\w, *]*?)\s*:\s*(.*)$", stripped)
        if m and (current is None or indent <= base_indent):
            base_indent = indent
            names = [n.strip().lstrip("*") for n in m.group(1).split(",")]
            current = names[0]
            for n in names:
                out.setdefault(n, "")
            continue
        if current is not None and stripped:
            out[current] = (out[current] + " " + stripped).strip()
    return out


def _summary(doc: Optional[str]) -> str:
    if not doc:
        return ""
    for line in inspect.cleandoc(doc).splitlines():
        if line.strip():
            return line.strip()
    return ""


def _type_of(annotation: Any, default: Any) -> tuple[str, Optional[list[Any]]]:
    """Return (schema type, choices) for an annotation; ``any`` when not representable."""
    if annotation is inspect.Parameter.empty:
        if isinstance(default, bool):
            return "bool", None
        if isinstance(default, int):
            return "int", None
        if isinstance(default, float):
            return "float", None
        if isinstance(default, str):
            return "str", None
        return "any", None
    if isinstance(annotation, str):
        text = annotation.replace("typing.", "").replace(" ", "")
        text = re.sub(r"^Optional\[(.*)\]$", r"\1", text)
        text = re.sub(r"\|None$|^None\|", "", text)
        simple = {"bool": "bool", "int": "int", "float": "float", "str": "str", "Path": "path",
                  "pathlib.Path": "path"}
        if text in simple:
            return simple[text], None
        if re.match(r"^(List|list)\[(str|int|float)\]$", text):
            return "list[" + re.match(r"^(?:List|list)\[(\w+)\]$", text).group(1) + "]", None
        if re.match(r"^(Dict|dict)\[str,", text):
            return "dict", None
        m = re.match(r"^Literal\[(.*)\]$", text)
        if m:
            try:
                return "str", [json.loads(v.replace("'", '"')) for v in m.group(1).split(",")]
            except ValueError:
                return "any", None
        return "any", None
    origin = typing.get_origin(annotation)
    args = [a for a in typing.get_args(annotation) if a is not type(None)]
    if origin is typing.Union or (origin is not None and type(None) in typing.get_args(annotation)):
        if len(args) == 1:
            return _type_of(args[0], default)
        return "any", None
    if annotation is bool:
        return "bool", None
    if annotation is int:
        return "int", None
    if annotation is float:
        return "float", None
    if annotation is str:
        return "str", None
    if annotation is Path:
        return "path", None
    if origin is typing.Literal:
        return "str", list(typing.get_args(annotation))
    if origin in (list, typing.List) and args and args[0] in (str, int, float):
        return f"list[{args[0].__name__}]", None
    if origin in (dict, typing.Dict):
        return "dict", None
    return "any", None


def _jsonable(value: Any) -> Any:
    if value is inspect.Parameter.empty:
        return None
    if isinstance(value, enum.Enum):
        value = value.value
    try:
        json.dumps(value)
        return value
    except (TypeError, ValueError):
        return repr(value)


def _param_schema(name: str, p: inspect.Parameter, docs: dict[str, str]) -> dict[str, Any]:
    required = p.default is inspect.Parameter.empty
    ptype, choices = _type_of(p.annotation, None if required else p.default)
    return {
        "name": name,
        "flag": "--" + name.replace("_", "-"),
        "type": ptype,
        "default": None if required else _jsonable(p.default),
        "required": required,
        "choices": choices,
        "description": docs.get(name, ""),
    }


def op_schema(fn: Callable[..., Any], *, qualname: str) -> dict[str, Any]:
    """Extract the manifest entry of one op from its signature and docstring."""
    meta: OpMeta = getattr(fn, OP_ATTR)
    target = inspect.unwrap(fn)
    sig = inspect.signature(target)
    docs = _numpy_param_docs(fn.__doc__)
    params: list[dict[str, Any]] = []
    seen: set[str] = set()
    has_var_kw = False
    for pname, p in sig.parameters.items():
        if pname in IMPLEMENTATION_ONLY:
            continue
        if p.kind is inspect.Parameter.VAR_KEYWORD:
            has_var_kw = True
            continue
        if p.kind is inspect.Parameter.VAR_POSITIONAL:
            continue
        params.append(_param_schema(pname, p, docs))
        seen.add(pname)
    if has_var_kw and meta.params_from is not None:
        impl_sig = inspect.signature(inspect.unwrap(meta.params_from))
        impl_docs = {**_numpy_param_docs(meta.params_from.__doc__), **docs}
        for pname, p in impl_sig.parameters.items():
            if pname in IMPLEMENTATION_ONLY or pname in seen:
                continue
            if p.kind in (inspect.Parameter.VAR_KEYWORD, inspect.Parameter.VAR_POSITIONAL):
                continue
            params.append(_param_schema(pname, p, impl_docs))
            seen.add(pname)
    return {
        "name": meta.name or fn.__name__,
        "group": meta.group,
        "id": f"{meta.group}.{meta.name or fn.__name__}",
        "command": f"gwaslab {meta.group} {(meta.name or fn.__name__).replace('_', '-')}",
        "qualname": qualname,
        "summary": _summary(fn.__doc__),
        "input": meta.input,
        "n_inputs": meta.n_inputs,
        "output": meta.output,
        "needs": list(meta.needs),
        "produces": list(meta.produces),
        "requires": list(meta.requires),
        "topic": meta.topic,
        "see_also": meta.see_also,
        "accepts_kwargs": has_var_kw,
        "params": params,
    }


# --------------------------------------------------------------------------- discovery


def iter_ops(owners: Sequence[Any]) -> list[tuple[str, Callable[..., Any]]]:
    """Return (qualname, function) for every ``@op`` on the given classes and modules."""
    found: list[tuple[str, Callable[..., Any]]] = []
    for owner in owners:
        if inspect.isclass(owner):
            prefix = f"{owner.__module__}:{owner.__qualname__}"
            members: dict[str, Any] = {}
            for klass in reversed(owner.__mro__):  # mixins (§3 L4) contribute their ops
                if klass is not object:
                    members.update(vars(klass))
            for attr, value in members.items():
                if callable(value) and hasattr(value, OP_ATTR):
                    found.append((f"{prefix}.{attr}", value))
        else:
            for attr, value in vars(owner).items():
                if callable(value) and hasattr(value, OP_ATTR) and getattr(value, "__module__", None) == owner.__name__:
                    found.append((f"{owner.__name__}:{attr}", value))
    return found


def build_manifest(owners: Sequence[Any], *, version: str) -> dict[str, Any]:
    """Build the manifest dict for the ops found on ``owners``."""
    ops = [op_schema(fn, qualname=q) for q, fn in iter_ops(owners)]
    ops.sort(key=lambda o: (o["group"], o["name"], o["input"]))
    return {"gwaslab_version": version, "manifest_version": 1, "ops": ops}


def check_manifest(manifest: dict[str, Any], *, reserved_columns: Optional[set[str]] = None,
                   topics: Optional[set[str]] = None) -> list[str]:
    """Return rule violations of §4.1/§5.8 found in a manifest (report mode until §8 step 12)."""
    issues: list[str] = []
    ids: dict[str, str] = {}
    summaries: dict[str, str] = {}
    for o in manifest["ops"]:
        oid = o["id"]
        if oid in ids:
            issues.append(f"{oid}: duplicate op id (also {ids[oid]})")
        ids[oid] = o["qualname"]
        if not o["summary"]:
            issues.append(f"{oid}: missing docstring summary")
        elif o["summary"] in summaries:
            issues.append(f"{oid}: summary duplicates {summaries[o['summary']]}")
        else:
            summaries[o["summary"]] = oid
        if o["accepts_kwargs"]:
            issues.append(f"{oid}: takes **kwargs")
        if topics is not None:
            if o.get("topic") not in topics:
                issues.append(f"{oid}: topic {o.get('topic')!r} is not in op_topics.yaml")
            if o.get("see_also") is not None and (o["see_also"] not in topics or o["see_also"] == o.get("topic")):
                issues.append(f"{oid}: see_also {o['see_also']!r} is not another topic in op_topics.yaml")
        for col in o["needs"] + o["produces"]:
            if reserved_columns is not None and col not in reserved_columns:
                issues.append(f"{oid}: {col} is not a reserved column")
        for p in o["params"]:
            pn = p["name"]
            if pn in FORBIDDEN_PARAMS:
                issues.append(f"{oid}: parameter {pn} is not allowed")
            if pn in VOCABULARY:
                issues.append(f"{oid}: parameter {pn} should be {VOCABULARY[pn]}")
            if pn in COLUMN_PARAMS and oid != "io.load":  # renaming happens only in load (§5.8)
                issues.append(f"{oid}: column-name parameter {pn}")
            if p["type"] == "any":
                issues.append(f"{oid}: parameter {pn} has no supported type")
            if p["required"] is False and p["default"] is not None and isinstance(p["default"], str) and p["default"].startswith("<"):
                issues.append(f"{oid}: parameter {pn} has an object default {p['default']}")
            if not p["description"]:
                issues.append(f"{oid}: parameter {pn} is undocumented")
    return issues


def load_manifest(path: Path) -> dict[str, Any]:
    """Read a manifest file."""
    return json.loads(Path(path).read_text(encoding="utf-8"))


def find_op(manifest: dict[str, Any], group: str, name: str) -> dict[str, Any]:
    """Return the manifest entry for ``<group>.<name>``; ``UsageError`` if unknown."""
    for o in manifest["ops"]:
        if o["group"] == group and o["name"] == name:
            return o
    raise UsageError(f"unknown op {group}.{name}; run `gwaslab list ops`")


def register_producers(manifest: dict[str, Any]) -> None:
    """Fill the column -> producing op map used in ``needs`` hints."""
    for o in manifest["ops"]:
        for col in o["produces"]:
            _PRODUCERS.setdefault(col, o["id"])

