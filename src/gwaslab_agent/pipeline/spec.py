"""Pipeline YAML: loading, ``${var}`` substitution and validation (ARCHITECTURE.md §4.4).

A pipeline is data. Validation happens before the first step runs and checks every step
against the ops manifest: the op exists, its parameters exist and type-check, required
pipeline params are set, ``requires`` are met.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from gwaslab_agent.common.errors import DependencyError, InputError, UsageError
from gwaslab_agent.common.package_data import DATA_DIR

PIPELINE_DIR = DATA_DIR / "pipelines"
PARAM_TYPES = ("str", "int", "float", "bool", "path", "list")
STEP_KEYS = ("op", "checkpoint", "on")
INPUT_KEYS = ("kind", "fmt", "load")
#: io.load parameters an input's ``load`` mapping may not set (the input itself decides them).
LOAD_RESERVED = ("path", "fmt", "verbose")
_VAR = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}")


@dataclass
class Step:
    """One resolved step."""

    index: int
    op: str
    params: dict[str, Any]
    checkpoint: bool = False
    on: Optional[list[str]] = None


@dataclass
class Pipeline:
    """A loaded pipeline before or after substitution."""

    name: str
    version: int
    description: str
    params: dict[str, dict[str, Any]]
    inputs: dict[str, dict[str, Any]]
    steps: list[dict[str, Any]]
    source: Optional[str] = None
    resolved_steps: list[Step] = field(default_factory=list)
    resolved_params: dict[str, Any] = field(default_factory=dict)


def builtin_names() -> list[str]:
    """Names of the built-in pipelines in ``gwaslab_agent/data/pipelines``."""
    return sorted(p.stem for p in PIPELINE_DIR.glob("*.yaml"))


def load(source: str | Path) -> Pipeline:
    """Load a pipeline from a YAML path or a built-in name."""
    import yaml

    path = Path(source)
    if not path.exists():
        builtin = PIPELINE_DIR / f"{source}.yaml"
        if not builtin.exists():
            raise InputError(f"pipeline not found: {source}; built-ins: {', '.join(builtin_names())}")
        path = builtin
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        raise InputError(f"{path}: invalid YAML: {exc}") from exc
    return from_dict(raw, source=str(path))


def from_dict(raw: Any, *, source: Optional[str] = None) -> Pipeline:
    """Check the top-level structure and build a ``Pipeline``."""
    where = source or "pipeline"
    if not isinstance(raw, dict):
        raise UsageError(f"{where}: top level must be a mapping")
    unknown = set(raw) - {"pipeline", "version", "description", "params", "inputs", "steps"}
    if unknown:
        raise UsageError(f"{where}: unknown keys {sorted(unknown)}")
    for key in ("pipeline", "steps"):
        if key not in raw:
            raise UsageError(f"{where}: missing '{key}'")
    try:
        version = int(raw.get("version", 1))
    except (TypeError, ValueError):
        raise UsageError(f"{where}: version must be an integer, got {raw.get('version')!r}") from None
    params = _mapping(raw, "params", where)
    for name, p in params.items():
        if not isinstance(p, dict) or p.get("type") not in PARAM_TYPES:
            raise UsageError(f"{where}: param {name} needs type in {PARAM_TYPES}")
        if not p.get("required") and "default" not in p:
            p["default"] = None
    inputs = _mapping(raw, "inputs", where)
    for name, spec in inputs.items():
        if not isinstance(spec, dict) or spec.get("kind") not in ("sumstats", "multi"):
            raise UsageError(f"{where}: input {name} needs kind sumstats or multi")
        unknown = set(spec) - set(INPUT_KEYS)
        if unknown:
            raise UsageError(f"{where}: input {name}: unknown keys {sorted(unknown)}; allowed: {list(INPUT_KEYS)}")
        if not isinstance(spec.get("load", {}), dict):
            raise UsageError(f"{where}: input {name}: load must be a mapping of io.load parameters")
        spec.setdefault("fmt", "auto")
    steps = raw["steps"]
    if not isinstance(steps, list) or not steps:
        raise UsageError(f"{where}: steps must be a non-empty list")
    for i, s in enumerate(steps, 1):
        if not isinstance(s, dict) or "op" not in s:
            raise UsageError(f"{where}: step {i} needs 'op'")
        if any(k is True for k in s) and "on" not in s:  # YAML 1.1 reads an unquoted `on:` key as true
            s["on"] = s.pop(True)
        bad_keys = [k for k in s if not isinstance(k, str)]
        if bad_keys:
            raise UsageError(f"{where}: step {i}: keys must be names, got {bad_keys}")
        if not isinstance(s["op"], str):
            raise UsageError(f"{where}: step {i}: op must be an op id such as qc.basic_check, got {s['op']!r}")
        if not isinstance(s.get("checkpoint", False), bool):
            raise UsageError(f"{where}: step {i}: checkpoint must be true or false, got {s['checkpoint']!r}")
        on = s.get("on")
        if on is not None and not (isinstance(on, str) or (isinstance(on, list) and on
                                                          and all(isinstance(n, str) for n in on))):
            raise UsageError(f"{where}: step {i}: 'on' must be an input name or a list of input names, got {on!r}")
    return Pipeline(name=str(raw["pipeline"]), version=version,
                    description=str(raw.get("description", "")), params=params, inputs=inputs,
                    steps=steps, source=source)


def _mapping(raw: dict[str, Any], key: str, where: str) -> dict[str, Any]:
    value = raw.get(key) or {}
    if not isinstance(value, dict):
        raise UsageError(f"{where}: {key} must be a mapping of name to spec, got {value!r}")
    return value


def _coerce(name: str, kind: str, value: Any) -> Any:
    if value is None:
        return None
    try:
        if kind == "int":
            return int(value)
        if kind == "float":
            return float(value)
        if kind == "bool":
            if isinstance(value, str):
                if value.lower() in ("true", "1", "yes"):
                    return True
                if value.lower() in ("false", "0", "no"):
                    return False
                raise ValueError(value)
            return bool(value)
        if kind == "list":
            return list(value) if not isinstance(value, str) else [v for v in value.split(",") if v]
        return str(value)
    except (TypeError, ValueError) as exc:
        raise UsageError(f"param {name}: expected {kind}, got {value!r}") from exc


def resolve_params(pipe: Pipeline, overrides: dict[str, Any]) -> dict[str, Any]:
    """Pipeline params with ``--set`` overrides applied; ``UsageError`` for missing or unknown."""
    unknown = set(overrides) - set(pipe.params)
    if unknown:
        raise UsageError(f"unknown pipeline params {sorted(unknown)}; declared: {sorted(pipe.params)}")
    values: dict[str, Any] = {}
    for name, p in pipe.params.items():
        if name in overrides:
            values[name] = _coerce(name, p["type"], overrides[name])
        elif p.get("required"):
            raise UsageError(f"pipeline param {name} is required (--set {name}=...)")
        else:
            values[name] = _coerce(name, p["type"], p.get("default"))
    return values


def substitute(value: Any, variables: dict[str, Any]) -> Any:
    """Replace ``${name}`` in strings (recursively in lists and dicts).

    A string that is exactly ``${name}`` takes the variable's value with its type
    (``None`` included); otherwise the variable is formatted into the string.
    """
    if isinstance(value, str):
        whole = _VAR.fullmatch(value)
        if whole:
            key = whole.group(1)
            if key not in variables:
                raise UsageError(f"unknown variable ${{{key}}}")
            return variables[key]

        def repl(m: re.Match[str]) -> str:
            key = m.group(1)
            if key not in variables:
                raise UsageError(f"unknown variable ${{{key}}}")
            if variables[key] is None:
                raise UsageError(f"variable ${{{key}}} is null inside {value!r}")
            return str(variables[key])

        return _VAR.sub(repl, value)
    if isinstance(value, list):
        return [substitute(v, variables) for v in value]
    if isinstance(value, dict):
        return {k: substitute(v, variables) for k, v in value.items()}
    return value


def _type_ok(ptype: str, value: Any, choices: Optional[list[Any]]) -> bool:
    if choices and value not in choices:
        return False
    if ptype == "bool":
        return isinstance(value, bool)
    if ptype == "int":
        return isinstance(value, int) and not isinstance(value, bool)
    if ptype == "float":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if ptype in ("str", "path"):
        return isinstance(value, str)
    if ptype.startswith("list"):
        return isinstance(value, list)
    if ptype == "dict":
        return isinstance(value, dict)
    return True


def resolve(pipe: Pipeline, *, inputs: dict[str, str], out_dir: str | Path,
            overrides: Optional[dict[str, Any]] = None, manifest: Optional[dict[str, Any]] = None) -> Pipeline:
    """Substitute variables and validate every step against the manifest.

    ``inputs`` maps input names to paths. Fills ``pipe.resolved_steps``.
    """
    from gwaslab_agent.common.registry import (
        MANIFEST_PATH,
        check_requires,
        load_manifest,
    )

    manifest = manifest or load_manifest(MANIFEST_PATH)
    by_id = {o["id"]: o for o in manifest["ops"]}
    missing_inputs = set(pipe.inputs) - set(inputs)
    if missing_inputs:
        raise UsageError(f"pipeline inputs not given: {sorted(missing_inputs)} (--in NAME=PATH)")
    unknown_inputs = set(inputs) - set(pipe.inputs)
    if unknown_inputs:
        raise UsageError(f"unknown pipeline inputs {sorted(unknown_inputs)}; declared: {sorted(pipe.inputs)}")
    pipe.resolved_params = resolve_params(pipe, overrides or {})
    variables: dict[str, Any] = dict(pipe.resolved_params)
    variables.update(inputs)
    variables["out_dir"] = str(out_dir)
    errors: list[str] = []
    load_schema = {p["name"]: p for p in by_id["io.load"]["params"]}
    for name, spec in pipe.inputs.items():
        try:
            spec["fmt"] = substitute(spec.get("fmt", "auto"), variables)
        except UsageError as exc:
            errors.append(f"input {name}: {exc}")
            continue
        errors += _check_fmt(f"input {name}", spec["fmt"], save=False)
        errors += _resolve_load(name, spec, variables, load_schema)

    steps: list[Step] = []
    for i, raw in enumerate(pipe.steps, 1):
        op_id = raw["op"]
        entry = by_id.get(op_id)
        if entry is None:
            errors.append(f"step {i}: unknown op {op_id}")
            continue
        file_step = (entry["output"] == "files" and raw.get("out") is not None
                     and any(p["name"] == "out" for p in entry["params"]))
        if entry["input"] == "none" and entry["output"] not in ("value", "table", "figure") and not file_step:
            errors.append(f"step {i}: {op_id} needs a value, table, figure or a file operation with an explicit out path")
            continue
        if entry["input"] != "none" and not pipe.inputs:
            errors.append(f"step {i}: {op_id} requires a declared study input")
            continue
        try:
            values = {k: substitute(v, variables) for k, v in raw.items() if k not in STEP_KEYS}
        except UsageError as exc:
            errors.append(f"step {i}: {exc}")
            continue
        values = {k: v for k, v in values.items() if v is not None}
        schema = {p["name"]: p for p in entry["params"]}
        for k, v in values.items():
            p = schema.get(k)
            if p is None and k == "out":
                if not isinstance(v, str):
                    errors.append(f"step {i} ({op_id}): out expects path, got {v!r}")
                continue  # every op may write its output to `out`, like the CLI --out
            if p is None:
                errors.append(f"step {i} ({op_id}): unknown parameter {k}")
            elif not _type_ok(p["type"], v, p.get("choices")):
                errors.append(f"step {i} ({op_id}): {k} expects {p['type']}"
                              + (f" in {p['choices']}" if p.get("choices") else "") + f", got {v!r}")
        for p in entry["params"]:
            if p.get("required") and p["name"] not in values:
                errors.append(f"step {i} ({op_id}): missing required parameter {p['name']}")
        if op_id == "io.save" and isinstance(values.get("fmt"), str):
            errors += _check_fmt(f"step {i} ({op_id})", values["fmt"], save=True)
        on = raw.get("on")
        on = [on] if isinstance(on, str) else on
        errors += _check_on(i, op_id, entry["input"], on, pipe.inputs)
        try:
            check_requires(entry.get("requires", []), given=values)
        except DependencyError as exc:  # reported with the other problems
            errors.append(f"step {i} ({op_id}): {exc}")
        steps.append(Step(index=i, op=op_id, params=values, checkpoint=raw.get("checkpoint", False), on=on))
    if errors:
        raise UsageError("invalid pipeline:\n  " + "\n  ".join(errors))
    pipe.resolved_steps = steps
    return pipe


def _check_on(i: int, op_id: str, kind: str, on: list[str] | None,
              inputs: dict[str, dict[str, Any]]) -> list[str]:
    """Problems with a step's ``on`` (§4.4): which declared inputs the step runs on."""
    if kind == "none":
        return [f"step {i}: {op_id} takes no study input; omit 'on'"] if on is not None else []
    if on is None:
        if len(inputs) > 1:
            return [f"step {i}: pipeline has several inputs; set 'on' ({op_id} runs on "
                    + ("one input)" if kind == "sumstats" else "two or more inputs or one multi GSF input)")]
        return []
    bad = [n for n in on if n not in inputs]
    if bad:
        return [f"step {i}: 'on' names unknown inputs {bad}"]
    if kind == "sumstats" and (len(on) != 1 or inputs[on[0]]["kind"] == "multi"):
        return [f"step {i}: {op_id} runs on one sumstats input; 'on' gives {on}"]
    if kind == "multi" and len(on) == 1 and inputs[on[0]]["kind"] != "multi":
        return [f"step {i}: {op_id} needs at least 2 inputs in 'on' or one multi input"]
    return []


def _check_fmt(where: str, fmt: Any, *, save: bool) -> list[str]:
    """Problems with an input or ``io.save`` format name (``gwaslab-agent list formats``)."""
    from gwaslab_agent.io.formatbook import get_formats_list
    from gwaslab_agent.io.registry import FORMATS

    known = get_formats_list() + [f.name for f in FORMATS
                                  if f.kind == "sumstats" and (f.writable if save else f.readable)]
    if isinstance(fmt, str) and fmt in known and not (save and fmt == "auto"):  # auto detects on reading only
        return []
    return [f"{where}: unknown format {fmt!r}; see `gwaslab-agent list formats`"]


def _resolve_load(name: str, spec: dict[str, Any], variables: dict[str, Any],
                  schema: dict[str, dict[str, Any]]) -> list[str]:
    """Substitute and type-check an input's ``load`` mapping in place; return the problems."""
    if not spec.get("load"):
        spec.pop("load", None)
        return []
    if spec["kind"] != "sumstats" or spec["fmt"] == "gsf":
        return [f"input {name}: load applies to tabular sumstats inputs, not {spec['kind']}/{spec['fmt']}"]
    try:
        values = {k: substitute(v, variables) for k, v in spec["load"].items()}
    except UsageError as exc:
        return [f"input {name}: {exc}"]
    errors = []
    for k, v in values.items():
        p = schema.get(k)
        if k in LOAD_RESERVED or p is None:
            errors.append(f"input {name}: load cannot set {k}" if k in LOAD_RESERVED
                          else f"input {name}: unknown io.load parameter {k}")
        elif v is not None and not _type_ok(p["type"], v, p.get("choices")):
            errors.append(f"input {name}: load {k} expects {p['type']}, got {v!r}")
    spec["load"] = {k: v for k, v in values.items() if v is not None}
    return errors


def describe(pipe: Pipeline) -> dict[str, Any]:
    """JSON description for ``gwaslab-agent describe <pipeline>``."""
    return {"pipeline": pipe.name, "version": pipe.version, "description": pipe.description,
            "params": pipe.params, "inputs": pipe.inputs, "steps": pipe.steps, "source": pipe.source}
