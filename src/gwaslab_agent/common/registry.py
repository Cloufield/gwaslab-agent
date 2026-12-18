"""L0 common: the ``@op`` decorator, op schemas and the ops manifest (ARCHITECTURE.md §4.1, §4.7).

An op is declared once, in L4, with ``@op``. Everything else (the CLI parser, ``describe``,
pipeline validation, the skill references) reads the schema extracted here, through the
committed manifest ``gwaslab_agent/data/ops_manifest.json``.
"""

from __future__ import annotations

import contextlib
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

from gwaslab_agent.common.errors import DependencyError, InputError, UsageError
from gwaslab_agent.common.extras import extra_of, missing_extra
from gwaslab_agent.common.package_data import DATA_DIR

MANIFEST_PATH = DATA_DIR / "ops_manifest.json"

GROUPS = ("io", "qc", "harmonize", "ops", "phenotype", "analysis", "viz", "multi", "reference", "config")
INPUTS = ("none", "sumstats", "multi")
OUTPUTS = ("sumstats", "multi", "table", "figure", "value", "files")
REQUIRE_PREFIXES = ("tool:", "extra:", "ref:")
#: ``requires`` entries without a prefix: ``network`` (always) and ``network:optional`` (only for
#: some parameter values or when a download is not cached yet; the parameter docs say which).
REQUIRE_WORDS = ("network", "network:optional")

#: Parameters that pass the object or its parts (the table, ``log``, the ``meta`` mapping) and
#: so never become op parameters; a parameter with one of these names and a scalar type
#: (``plot_forest(meta: bool)``) is a user option (:func:`implementation_only`).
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
    cite: tuple[str, ...] = ()
    cite_when: tuple[tuple[str, str], ...] = ()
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
    cite: Sequence[str] = (),
    cite_when: Optional[dict[str, str]] = None,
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
        ``tool:<binary>``, ``tool:R:<package>``, ``extra:<module>``, ``ref:<name>``, ``network``
        or ``network:optional`` (network access only for some parameter values or uncached files).
    topic : str
        Task category for the feature explorer, one of ``gwaslab_agent/data/op_topics.yaml``.
    see_also : str, optional
        A second topic under which the op is also listed.
    cite : sequence of str
        Keys of ``gwaslab_agent/data/citations.yaml`` for the published methods, tools and
        resources the op implements or calls. The op logs them when it runs; the manifest,
        the CLI result and the op reference pages list them.
    cite_when : dict of str to str, optional
        Citations that apply only to some calls, mapped to the condition in words
        (``{"dersimonian_laird": "random_effects=True"}``). The op records them with
        :func:`record_citation` when the condition holds; the manifest lists them with the
        condition, and the log and the CLI result list them for the calls that used them.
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
    if output == "figure" and "extra:matplotlib" not in requires:  # every figure needs gwaslab-agent[viz]
        requires = (*requires, "extra:matplotlib")
    for req in requires:
        if req not in REQUIRE_WORDS and not req.startswith(REQUIRE_PREFIXES):
            raise ValueError(f"bad requires entry {req!r}")
    for entry in needs:
        if entry.endswith(PER_STUDY) and input != "multi":
            raise ValueError(f"per-study needs entry {entry!r} is only valid with input='multi'")
    meta = OpMeta(
        group=group, input=input, output=output, name=name,
        n_inputs=None if n_inputs is None else str(n_inputs),
        needs=tuple(needs), produces=tuple(produces), requires=tuple(requires),
        topic=topic, see_also=see_also, cite=tuple(cite),
        cite_when=tuple((cite_when or {}).items()), params_from=params_from,
    )

    def decorate(fn: Callable[..., Any]) -> Callable[..., Any]:
        op_id = f"{meta.group}.{meta.name or fn.__name__}"
        summary = _op_title(fn)
        verbose_param = inspect.signature(fn).parameters.get("verbose")
        verbose_default = True if verbose_param is None or verbose_param.default is inspect.Parameter.empty \
            else bool(verbose_param.default)
        path_params = _path_params(fn, meta.params_from)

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
            obj = args[0] if meta.input in ("sumstats", "multi") and args else None
            return _call(fn, args, kwargs, obj=obj, op_id=op_id, summary=summary, requires=meta.requires,
                         cite=meta.cite, verbose=bool(kwargs.get("verbose", verbose_default)), path_params=path_params,
                         multi_input=meta.input == "multi")

        setattr(wrapper, OP_ATTR, meta)
        return wrapper

    return decorate


_OPTION_TYPES = frozenset({"bool", "int", "float", "str"})


def implementation_only(name: str, p: inspect.Parameter) -> bool:
    """True when parameter ``name`` passes the object or its parts and is no op parameter."""
    if name not in IMPLEMENTATION_ONLY:
        return False
    default = None if p.default is inspect.Parameter.empty else p.default
    return _type_of(p.annotation, default)[0] not in _OPTION_TYPES


def _path_params(fn: Callable[..., Any], params_from: Callable[..., Any] | None) -> frozenset[str]:
    """Names of the op's parameters typed as paths (recorded as absolute paths, §4.9)."""
    names = set()
    for target in (fn, params_from):
        if target is None:
            continue
        for name, p in inspect.signature(inspect.unwrap(target)).parameters.items():
            if _type_of(p.annotation, None)[0] == "path":
                names.add(name)
    return frozenset(names)


def _op_title(fn: Callable[..., Any]) -> str:
    """Summary line of the op's docstring without its final period (the start-line title)."""
    return _summary(fn.__doc__).rstrip(".")


def _call(fn: Callable[..., Any], args: tuple, kwargs: dict[str, Any], *, obj: Any, op_id: str, summary: str,
          requires: Sequence[str], verbose: bool, path_params: frozenset[str] = frozenset(),
          multi_input: bool = False, cite: Sequence[str] = ()) -> Any:
    """Run one op call inside its log section; the outermost call on an object records a step (§4.9, §5.4)."""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.common.version import _get_version

    outer = _DEPTH.get() == 0
    log = getattr(obj, "log", None)
    own_log = not isinstance(log, Log)
    if own_log:  # no object: the call's lines go to a log merged into a returned object's log
        log = Log()
    steps = _steps_of(obj) if outer else None
    index = len(steps) if steps is not None else None
    previous_step = log.step
    if index is not None:
        log.step = index
    before = table_shape(obj)
    first_record = len(log.records)
    started = time.time()
    token = _DEPTH.set(_DEPTH.get() + 1)
    parent_cited = _CITED.get()
    cited = list(cite)
    cited_token = _CITED.set(cited)
    if outer:
        _LAST_CITED.set(())
    resolved_token = _RESOLVED.set({}) if outer else None
    inputs_token = _INPUTS.set({}) if outer else None
    try:
        with log.section(f"{op_id}: {summary}" if summary else op_id, op=op_id,
                         version=_get_version() if outer else None, verbose=verbose) as section:
            _log_tool_versions(requires, log, verbose)
            with log.muted() if not verbose else contextlib.nullcontext():  # verbose is applied to the Log
                result = fn(*args, **kwargs)
            after = table_shape(obj if obj is not None else result)
            section.detail = _shape_detail(before, after)
            if cited:
                from gwaslab_agent.common.citations import log_citations

                with log.muted_if(not verbose):
                    log_citations(log, list(dict.fromkeys(cited)))
        resolved = _RESOLVED.get() or {}
        chosen_inputs = _INPUTS.get() or {}
    finally:
        _DEPTH.reset(token)
        _CITED.reset(cited_token)
        if parent_cited is not None:  # a nested op's citations belong to the calling op too
            parent_cited.extend(k for k in cited if k not in parent_cited)
        elif outer:
            _LAST_CITED.set(tuple(dict.fromkeys(cited)))
        if resolved_token is not None:
            _RESOLVED.reset(resolved_token)
        if inputs_token is not None:
            _INPUTS.reset(inputs_token)
        log.step = previous_step
    if own_log and isinstance(getattr(result, "log", None), Log):
        result.log.records = log.records[:1] + result.log.records + log.records[1:]
    if outer:
        target = obj if obj is not None else result
        events = [e for e in log.events if e.get("step") == index] if index is not None else []
        if index is not None:
            log.events = [e for e in log.events if e.get("step") != index]
        params = {**_bound_params(fn, args, kwargs), **resolved}
        record_step(target, op_id, params, started=started,
                    rows_in=before[0] if before else None, rows_out=after[0] if after else None,
                    changes=table_changes(before, after), events=events, path_params=path_params,
                    chosen_inputs=chosen_inputs)
        if multi_input and result is not obj and not own_log:
            _record_on_result(result, log.records[first_record:], op_id, params, started=started,
                              rows_in=before[0] if before else None, events=events, path_params=path_params)
    return result


def _record_on_result(result: Any, records: list[dict[str, Any]], op_id: str, params: dict[str, Any], *,
                      started: float, rows_in: int | None, events: list[dict[str, Any]],
                      path_params: frozenset[str]) -> None:
    """A multi-input op that returns a new object (``run_meta_analysis``): the new object gets the
    step record and the op's log lines too, so a GSF written from it has its history (§4.9)."""
    from gwaslab_agent.common.log import Log

    result_log = getattr(result, "log", None)
    steps = _steps_of(result)
    if steps is None or not isinstance(result_log, Log):
        return
    index = len(steps)
    lines = [{**r, "step": index} for r in records]
    result_log.records = lines[:1] + result_log.records + lines[1:]
    after = table_shape(result)
    record_step(result, op_id, params, started=started, rows_in=rows_in, rows_out=after[0] if after else None,
                events=events, path_params=path_params)


def record_resolved(**params: Any) -> None:
    """Inside an op: record parameter values the op chose itself, such as a seed drawn because
    none was given, so the step record replays the same result (ARCHITECTURE.md §4.9).
    Only the outermost op records (a nested op's choices are not the outer op's parameters);
    elsewhere this does nothing."""
    resolved = _RESOLVED.get()
    if resolved is not None and _DEPTH.get() == 1:
        resolved.update(params)


def record_input(name: str, path: str | Path) -> None:
    """Inside an op: record a file the op chose itself (a bundled chain, a registry reference)
    under ``inputs`` of the step record, with its path and fingerprint, so ``history()`` shows
    which file was read. Parameters are unchanged, so a replay chooses again. Nested ops record
    into the outermost op's step; the first file recorded under a name is kept."""
    chosen = _INPUTS.get()
    if chosen is not None and name not in chosen:
        fp = fingerprint(path)
        if fp:
            chosen[name] = {"path": os.path.abspath(str(path)), "blake2b": fp}


def in_op() -> bool:
    """True while an op is running (its body may change the table without a manual-edit record)."""
    return _DEPTH.get() > 0


def _steps_of(obj: Any) -> Optional[list]:
    meta_dict = getattr(obj, "meta", None)
    if not isinstance(meta_dict, dict):
        return None
    return (meta_dict.get("gwaslab") or {}).get("steps") or []


def table_shape(obj: Any) -> Optional[tuple[int, dict[str, str]]]:
    """Rows and column dtypes of ``obj.data``, or None."""
    try:  # instance attribute only: objects with a custom __getattr__ may recurse
        data = object.__getattribute__(obj, "data") if obj is not None else None
    except AttributeError:
        return None
    import pandas as pd

    if not isinstance(data, pd.DataFrame):
        return None
    return int(data.shape[0]), {str(c): str(t) for c, t in data.dtypes.items()}


def _shape_detail(before: Optional[tuple], after: Optional[tuple]) -> str:
    if before is None or after is None:
        return ""
    return f"{before[0]:,} → {after[0]:,} rows, {len(before[1])} → {len(after[1])} columns"


def table_changes(before: Optional[tuple], after: Optional[tuple]) -> dict[str, Any]:
    """Columns added, removed and changed in dtype between two ``_shape`` results."""
    if before is None or after is None:
        return {}
    old, new = before[1], after[1]
    return {
        "columns_added": [c for c in new if c not in old],
        "columns_removed": [c for c in old if c not in new],
        "dtype_changed": {c: [old[c], new[c]] for c in new if c in old and old[c] != new[c]},
    }


def _log_tool_versions(requires: Sequence[str], log: Any, verbose: bool) -> None:
    """Write the version of each required external tool found (§5.4 step lifecycle)."""
    tools = [r[5:] for r in requires if r.startswith("tool:") and not r.startswith("tool:R:")]
    if not tools:
        return
    from gwaslab_agent.common.tools import tool_version

    for tool in tools:
        log.write(f" -{tool}: {tool_version(tool) or 'version unknown'}", verbose=verbose)


_DEPTH: contextvars.ContextVar[int] = contextvars.ContextVar("gwaslab_op_depth", default=0)
# values an op chose itself during the outermost call (a drawn seed), merged into its step record
_RESOLVED: contextvars.ContextVar[Optional[dict]] = contextvars.ContextVar("gwaslab_op_resolved", default=None)
# files an op chose itself during the outermost call (record_input), merged into ``inputs``
_INPUTS: contextvars.ContextVar[Optional[dict]] = contextvars.ContextVar("gwaslab_op_inputs", default=None)
# citation keys of the running op: its ``cite`` plus those recorded by record_citation
_CITED: contextvars.ContextVar[Optional[list]] = contextvars.ContextVar("gwaslab_op_cited", default=None)
# citation keys of the last finished outermost op call (read by the CLI and the pipeline runner)
_LAST_CITED: contextvars.ContextVar[tuple] = contextvars.ContextVar("gwaslab_op_last_cited", default=())
_FINGERPRINT_CHUNK = 1 << 20


def record_citation(*keys: str) -> None:
    """Inside an op: cite ``keys`` (from ``citations.yaml``) for this call, because an option
    that uses that method, tool or resource is in effect. The op declares them in
    ``@op(cite_when=...)``; they are logged at the end of the op and returned by
    :func:`last_citations`. Outside an op this only checks the keys."""
    from gwaslab_agent.common.citations import citation_entries

    citation_entries(keys)  # unknown key -> KeyError
    cited = _CITED.get()
    if cited is not None:
        cited.extend(k for k in keys if k not in cited)


def last_citations() -> tuple[str, ...]:
    """Citation keys of the last finished outermost op call in this context."""
    return _LAST_CITED.get()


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


def _record_value(value: Any, unrecorded: list[str] | None = None) -> Any:
    """``value`` as plain JSON data; a value that has no such form becomes ``"<type>"`` and its
    type name is appended to ``unrecorded`` (the step then cannot be replayed)."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _record_value(v, unrecorded) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_record_value(v, unrecorded) for v in value]
    import numpy as np
    import pandas as pd

    if isinstance(value, np.generic):
        return _record_value(value.item(), unrecorded)
    if isinstance(value, (pd.Series, pd.Index, np.ndarray)) and getattr(value, "ndim", 1) == 1:
        return [_record_value(v, unrecorded) for v in value.tolist()]
    if unrecorded is not None:
        unrecorded.append(type(value).__name__)
    return f"<{type(value).__name__}>"


def _absolute(value: Any) -> Any:
    """A local path given as a parameter, made absolute so a replay finds it from any directory."""
    if isinstance(value, Path) or (isinstance(value, str) and value and "://" not in value):
        return os.path.abspath(os.path.expanduser(str(value)))
    return value


def record_step(obj: Any, op_id: str, params: dict[str, Any], *, started: float,
                rows_in: Optional[int], rows_out: Optional[int], changes: Optional[dict[str, Any]] = None,
                events: Optional[list[dict[str, Any]]] = None, replayable: bool = True,
                path_params: frozenset[str] = frozenset(),
                chosen_inputs: Optional[dict[str, dict[str, str]]] = None) -> None:
    """Append a step record to ``obj.meta["gwaslab"]["steps"]`` (ARCHITECTURE.md §4.9).

    Objects without a ``meta`` dict (DataFrames, figures) are left alone. Parameters in
    ``path_params`` are recorded as absolute paths. A parameter value with no plain-data form
    (a DataFrame, an object) is recorded as ``"<type>"`` and marks the step not replayable.
    ``chosen_inputs`` (from ``record_input``) adds files the op chose itself to ``inputs``.
    """
    meta_dict = getattr(obj, "meta", None)
    if not isinstance(meta_dict, dict):
        return
    from pandas import DataFrame

    from gwaslab_agent.common.version import gwaslab_info

    unrecorded = [type(v).__name__ for k, v in params.items() if k in IMPLEMENTATION_ONLY and isinstance(v, DataFrame)]
    params = {k: _absolute(v) if k in path_params else v for k, v in params.items() if k not in IMPLEMENTATION_ONLY}
    resolved = {k: _record_value(v, unrecorded) for k, v in params.items()}
    inputs = {}
    for k, v in params.items():
        if isinstance(v, (str, Path)) and len(str(v)) < 4096 and k not in ("out", "fmt"):
            fp = fingerprint(v) if os.path.sep in str(v) or Path(str(v)).suffix else None
            if fp:
                inputs[k] = {"path": str(v), "blake2b": fp}
    for k, v in (chosen_inputs or {}).items():
        inputs.setdefault(k, dict(v))
    finished = time.time()
    steps = meta_dict.setdefault("gwaslab", {}).setdefault("steps", [])
    record = {
        "index": len(steps),
        "op": op_id,
        "params": resolved,
        "inputs": inputs,
        "gwaslab_version": gwaslab_info().get("version"),
        "start": _iso(started),
        "end": _iso(finished),
        "elapsed_s": round(finished - started, 3),
        "rows_in": rows_in,
        "rows_out": rows_out,
        "changes": changes or {},
        "events": [_record_value(e) for e in events or []],
        "replayable": replayable and not unrecorded,
    }
    steps.append(record)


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


PER_STUDY = "_*"


def needs_columns(needs: Sequence[str]) -> list[str]:
    """Reserved column names in ``needs`` entries (alternatives split, per-study suffix dropped)."""
    names = [alt for entry in needs for alt in entry.split("|")]
    return [name.removesuffix(PER_STUDY) for name in names]


def check_needs(obj: Any, needs: Sequence[str], *, op_name: str) -> None:
    """Raise ``InputError`` when columns in ``needs`` are missing from ``obj.data``.

    An entry is a column (``CHR``), alternatives of which one must be present (``MLOG10P|P``), or,
    for a multi-study object, a column every study must have (``BETA_*``: ``BETA_1`` ... ``BETA_N``).
    """
    columns = set(getattr(getattr(obj, "data", None), "columns", ()))
    n_studies = getattr(obj, "n", 0) if hasattr(obj, "suffixes") else 0
    missing: list[str] = []
    first: Optional[str] = None
    for entry in needs:
        alternatives = entry.split("|")
        for i in range(1, n_studies + 1) if entry.endswith(PER_STUDY) else (None,):
            names = [a[:-len(PER_STUDY)] + f"_{i}" for a in alternatives] if i else alternatives
            if not any(name in columns for name in names):
                missing.append(" or ".join(names))
                first = first or needs_columns([alternatives[0]])[0]
    if missing:
        producer = _producer_of(first)
        raise InputError(
            f"{op_name} needs column(s) {', '.join(missing)}",
            hint_op=producer,
            hint_command=_hint_command(producer, first) if producer else None,
        )


_PRODUCERS: dict[str, str] = {}
_COMMANDS: dict[str, str] = {}
_REQUIRED: dict[str, list[str]] = {}


def _hint_command(producer: str, column: str) -> Optional[str]:
    """A runnable command for ``producer`` that adds ``column``, or None when it needs choices.

    The producer's required parameters are filled when they name the column (``--cols``);
    any other required parameter is the user's choice, so only ``hint_op`` is given.
    """
    command = _COMMANDS.get(producer)
    if not command:
        return None
    extra = ""
    for name in _REQUIRED.get(producer, []):
        if name != "cols":
            return None
        extra += f" --cols {column}"
    return f"{command} --in IN.gsf{extra} --out IN.gsf"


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
        if set(text.split("|")) == {"Path", "pd.DataFrame"}:
            return "path", None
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


def _citations(keys: Sequence[str]) -> list[dict[str, str]]:
    from gwaslab_agent.common.citations import citation_entries

    return citation_entries(keys) if keys else []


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
        if implementation_only(pname, p):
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
            if implementation_only(pname, p) or pname in seen:
                continue
            if p.kind in (inspect.Parameter.VAR_KEYWORD, inspect.Parameter.VAR_POSITIONAL):
                continue
            params.append(_param_schema(pname, p, impl_docs))
            seen.add(pname)
    return {
        "name": meta.name or fn.__name__,
        "group": meta.group,
        "id": f"{meta.group}.{meta.name or fn.__name__}",
        "command": f"gwaslab-agent {meta.group} {(meta.name or fn.__name__).replace('_', '-')}",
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
        "citations": _citations(meta.cite),
        "citations_when": [{**entry, "when": when} for entry, (_, when)
                           in zip(_citations([k for k, _ in meta.cite_when]), meta.cite_when)],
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
                if callable(value) and hasattr(value, OP_ATTR) and attr == value.__name__:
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
        for col in needs_columns(o["needs"]) + o["produces"]:
            if reserved_columns is not None and col not in reserved_columns:
                issues.append(f"{oid}: {col} is not a reserved column")
        for p in o["params"]:
            pn = p["name"]
            if pn in FORBIDDEN_PARAMS:
                issues.append(f"{oid}: parameter {pn} is not allowed")
            if pn in VOCABULARY:
                issues.append(f"{oid}: parameter {pn} should be {VOCABULARY[pn]}")
            if pn in COLUMN_PARAMS and p["type"] != "bool" and oid != "io.load":  # column renaming (§5.8)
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
    raise UsageError(f"unknown op {group}.{name}; run `gwaslab-agent list ops`")


def register_producers(manifest: dict[str, Any]) -> None:
    """Fill the column -> producing op map (and the ops' CLI commands) used in ``needs`` hints."""
    for o in manifest["ops"]:
        _COMMANDS.setdefault(o["id"], o["command"])
        _REQUIRED.setdefault(o["id"], [p["name"] for p in o["params"] if p.get("required")])
        for col in o["produces"]:
            _PRODUCERS.setdefault(col, o["id"])

