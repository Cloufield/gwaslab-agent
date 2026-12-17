"""Run one op from the command line (ARCHITECTURE.md §4.3, §4.5).

Imports ``gwaslab`` only after the command line is validated and ``POLARS_MAX_THREADS``
is set. The op's log goes to stderr; stdout carries the one JSON result.
"""

from __future__ import annotations

import importlib
import io
import os
import sys
import time
from pathlib import Path
from typing import Any

from gwaslab_agent_cli.build_parser import (
    CliUsageError,
    NoneArg,
    build_op_parser,
    op_params,
)


def _resolve(qualname: str) -> tuple[Any, list[str]]:
    module_name, _, attr_path = qualname.partition(":")
    obj: Any = importlib.import_module(module_name)
    parts = attr_path.split(".")
    for part in parts[:-1]:
        obj = getattr(obj, part)
    return obj, parts


def _accepts_none(entry: dict[str, Any], name: str) -> bool:
    """Whether the op's Python signature allows ``None`` for ``name`` (``Optional[...]`` or default None)."""
    import inspect
    import typing

    owner, parts = _resolve(entry["qualname"])
    fn = inspect.unwrap(getattr(owner, parts[-1]))
    param = inspect.signature(fn).parameters.get(name)
    if param is None:
        return False
    if param.default is None:
        return True
    hint = param.annotation
    if isinstance(hint, str):  # postponed annotations: read the text, other names may not resolve
        import re

        return re.search(r"\bOptional\[|\bNone\b", hint) is not None
    return hint is type(None) or type(None) in typing.get_args(hint)


def _resolve_none(entry: dict[str, Any], params: dict[str, Any]) -> None:
    """Turn ``none``/``null`` (``NoneArg``) into ``None`` where the op accepts it; text stays text."""
    by_name = {p["name"]: p for p in entry["params"]}
    for name, value in list(params.items()):
        is_list = isinstance(value, list)
        if not (isinstance(value, NoneArg) or (is_list and any(isinstance(v, NoneArg) for v in value))):
            continue
        p = by_name[name]
        if (not is_list or len(value) == 1) and _accepts_none(entry, name):
            params[name] = None
        elif p["type"] in ("str", "path", "list[str]", "list[path]") and not p["choices"]:
            params[name] = [str(v) for v in value] if is_list else str(value)
        else:
            raise CliUsageError(f"{p['flag']} does not accept {value[0] if is_list else value!s}")


def _rows(obj: Any) -> int | None:
    data = getattr(obj, "data", None)
    return None if data is None else int(len(data))


def _load_inputs(entry: dict[str, Any], paths: list[str], load: dict[str, Any]) -> Any:
    """Load one study, one multi GSF, or several single-study GSFs."""
    from gwaslab_agent.common.errors import InputError, UsageError
    from gwaslab_agent.sumstats.multi import SumstatsMulti, is_multi_gsf, load_multi_gsf
    from gwaslab_agent.sumstats.sumstats import load_gsf

    for p in paths:
        if not Path(p).exists():
            raise InputError(f"input file not found: {p}")
    if entry["input"] == "sumstats":
        if load and load["fmt"] != "gsf":
            from gwaslab_agent.api.io import load as load_sumstats
            from gwaslab_agent.io.formatbook import get_formats_list

            if load["fmt"] not in get_formats_list():
                raise UsageError(f"unknown --input-format {load['fmt']!r}; run `gwaslab-agent list formats`")
            try:
                return load_sumstats(paths[0], verbose=False, **load)
            except (ValueError, OSError) as exc:
                raise InputError(f"cannot read summary statistics {paths[0]}: {exc}") from exc
        if is_multi_gsf(paths[0]):
            raise UsageError(f"{entry['id']} runs on one study, but {paths[0]} is a multi GSF",
                             hint_op="multi.to_long")
        return read_gsf_input(load_gsf, paths[0])
    multi = [p for p in paths if is_multi_gsf(p)]
    if multi:
        if len(paths) != 1:
            raise UsageError(f"{entry['id']}: give either one multi GSF or several single-study GSFs, not both")
        obj = read_gsf_input(load_multi_gsf, paths[0])
    else:
        if len(paths) < 2:
            raise UsageError(f"{entry['id']} needs at least 2 studies (--in a.gsf --in b.gsf, or one multi GSF)")
        obj = SumstatsMulti([read_gsf_input(load_gsf, p) for p in paths], verbose=False)
    if entry["n_inputs"] == "2" and obj.n != 2:
        raise UsageError(f"{entry['id']} is pairwise and needs exactly 2 studies, got {obj.n}")
    return obj


def read_gsf_input(loader: Any, path: str) -> Any:
    """``loader(path)``; a file that cannot be read as GSF (corrupt, unreadable, a folder) is an ``InputError``."""
    from gwaslab_agent.common.errors import GwaslabError, InputError

    try:
        return loader(path, verbose=False)
    except GwaslabError:
        raise
    except Exception as exc:  # pyarrow/polars/OS errors of a bad file
        raise InputError(f"cannot read GSF {path}: {exc}") from exc


def check_out_path(path: str, flag: str, *, create_parents: bool = True) -> None:
    """Fail before running when ``path`` cannot be written (exit 2).

    The parent folder must exist (``create_parents=False``) or its nearest existing
    ancestor must be a folder this process can write (the writers create the rest).
    """
    parent = Path(path).parent
    if Path(path).is_dir() and not create_parents:
        raise CliUsageError(f"{flag} {path} is a directory")
    ancestor = parent
    while not ancestor.exists() and create_parents and ancestor.parent != ancestor:
        ancestor = ancestor.parent
    if not ancestor.is_dir():
        reason = "is not a directory" if ancestor.exists() else "does not exist"
        raise CliUsageError(f"{flag} {path}: folder {ancestor} {reason}")
    if not os.access(ancestor, os.W_OK | os.X_OK):
        where = f"folder {ancestor} is not writable" if ancestor == parent else (
            f"folder {parent} does not exist and {ancestor} is not writable")
        raise CliUsageError(f"{flag} {path}: {where}")


def _load_settings(entry: dict[str, Any], paths: list[str], ns: Any) -> dict[str, Any]:
    options = entry["cli"]["input_options"]
    if not options:
        return {}
    if len(paths) != 1:
        raise CliUsageError(f"{entry['id']} takes exactly one --in file")
    path = Path(paths[0])
    if ns.g_input_format == "gsf" or path.suffix.lower() == ".gsf" or path.is_dir():
        if ns.g_input_build is not None or ns.g_input_table_format is not None or ns.g_input_format not in (
            None, "auto", "gsf",
        ):
            raise CliUsageError("GSF already supplies its format and metadata; raw input options require a raw table")
        return {"fmt": "gsf"}
    return {option["loader_param"]: getattr(ns, "g_" + option["flag"][2:].replace("-", "_")) or option["default"]
            for option in options}


def run_op(entry: dict[str, Any], argv: list[str]) -> dict[str, Any]:
    """Parse ``argv`` for ``entry``, run the op, write outputs and return the result dict."""
    parser = build_op_parser(entry)
    ns = parser.parse_args(argv)
    params = op_params(ns)
    in_paths: list[str] = getattr(ns, "g_in", [])
    out: str | None = getattr(ns, "g_out", None) or params.get("out")
    if entry["input"] == "none" and in_paths:
        raise CliUsageError(f"{entry['id']} takes no --in")
    if entry["input"] != "none" and not in_paths:
        raise CliUsageError(f"{entry['id']} needs --in")
    if ns.g_threads is not None:
        if ns.g_threads < 1:
            raise CliUsageError(f"--threads must be at least 1, got {ns.g_threads}")
        os.environ["POLARS_MAX_THREADS"] = str(ns.g_threads)  # before gwaslab (and polars) is imported
        if any(p["name"] == "threads" for p in entry["params"]):
            params["threads"] = ns.g_threads
    _resolve_none(entry, params)
    load = _load_settings(entry, in_paths, ns)
    if entry["output"] in ("sumstats", "multi") and out is None:
        raise CliUsageError(f"{entry['id']} writes a GSF; --out is required")
    if out is not None:
        check_out_path(out, "--out")
    if ns.g_log:
        check_out_path(ns.g_log, "--log", create_parents=False)
    if params.get("as_pipeline") is not None:
        check_out_path(str(params["as_pipeline"]), "--as-pipeline", create_parents=False)
    if ns.g_dry_run:
        missing = [p for p in in_paths if not Path(p).exists()]
        if missing:
            from gwaslab_agent.common.errors import InputError

            raise InputError(f"input file not found: {', '.join(missing)}")
        call = {"qualname": entry["qualname"], "inputs": in_paths, "out": out, "params": params}
        if load:
            call["load"] = load
        return {"op": entry["id"], "status": "ok", "dry_run": True,
                "call": call,
                "outputs": {}, "value": None, "warnings": []}

    log_buffer = io.StringIO()
    log_stream: Any = io.StringIO() if ns.g_quiet else sys.stderr
    start = time.perf_counter()
    outputs: dict[str, str] = {}
    from gwaslab_agent.common.log import log_to

    try:
        with log_to(_Tee(log_stream, log_buffer) if ns.g_log else log_stream):
            obj, result, rows_in = _call(entry, in_paths, load, params)
            from gwaslab_agent.common.citations import citation_entries
            from gwaslab_agent.common.registry import last_citations

            citations = citation_entries(last_citations())
            value = _save(entry, obj, result, out, outputs)
            if params.get("as_pipeline") is not None:  # io.history --as-pipeline FILE
                outputs["as_pipeline"] = str(params["as_pipeline"])
    finally:
        if ns.g_log:
            write_log(ns.g_log, log_buffer.getvalue())
    summary: dict[str, Any] = {}
    if obj is not None:
        summary = {"rows_in": rows_in, "rows_out": _rows_out(entry, obj, result)}
    return {"op": entry["id"], "status": "ok", "outputs": outputs, "value": value,
            "summary": summary, "warnings": [], "citations": citations,
            "elapsed_s": round(time.perf_counter() - start, 3)}


def _call(entry: dict[str, Any], in_paths: list[str], load: dict[str, Any],
          params: dict[str, Any]) -> tuple[Any, Any, int | None]:
    """Load the input (if any) and run the op; return ``(object, result, rows before the op)``."""
    if entry["input"] == "none":
        owner, parts = _resolve(entry["qualname"])
        return None, getattr(owner, parts[-1])(**params), None
    obj = _load_inputs(entry, in_paths, load)
    rows_in = _rows(obj)
    _, parts = _resolve(entry["qualname"])
    return obj, getattr(obj, parts[-1])(**params), rows_in


def _save(entry: dict[str, Any], obj: Any, result: Any, out: str | None, outputs: dict[str, str]) -> Any:
    """``save_output``; a file system error while writing is a bad ``--out`` (exit 2)."""
    from gwaslab_agent.pipeline.outputs import save_output
    from gwaslab_agent_cli.result import _missing_tool

    try:
        return save_output(entry, obj, result, out, outputs)
    except OSError as exc:
        if _missing_tool(exc):
            raise
        raise CliUsageError(f"cannot write output {out}: {exc}") from exc


def _rows_out(entry: dict[str, Any], obj: Any, result: Any) -> int | None:
    """Rows of the output: the table a table op returns, else the (new or changed) sumstats."""
    if entry["output"] == "table":
        table = result[0] if isinstance(result, tuple) and result else result
        return len(table) if hasattr(table, "columns") else None
    returned = result if result is not None and hasattr(result, "data") else obj
    return _rows(returned)


def write_log(path: str, text: str) -> None:
    try:
        Path(path).write_text(text, encoding="utf-8")
    except OSError as exc:
        raise CliUsageError(f"cannot write --log {path}: {exc}") from exc


class _Tee(io.TextIOBase):
    def __init__(self, *streams: Any) -> None:
        self._streams = streams

    def write(self, text: str) -> int:
        for s in self._streams:
            s.write(text)
        return len(text)

    def flush(self) -> None:
        for s in self._streams:
            s.flush()
