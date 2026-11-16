"""Run one op from the command line (ARCHITECTURE.md §4.3, §4.5).

Imports ``gwaslab`` only after the command line is validated and ``POLARS_MAX_THREADS``
is set. The op's log goes to stderr; stdout carries the one JSON result.
"""

from __future__ import annotations

import contextlib
import importlib
import io
import os
import sys
import time
from pathlib import Path
from typing import Any

from gwaslab_cli.build_parser import CliUsageError, build_op_parser, op_params


def _resolve(qualname: str) -> tuple[Any, list[str]]:
    module_name, _, attr_path = qualname.partition(":")
    obj: Any = importlib.import_module(module_name)
    parts = attr_path.split(".")
    for part in parts[:-1]:
        obj = getattr(obj, part)
    return obj, parts


def _rows(obj: Any) -> int | None:
    data = getattr(obj, "data", None)
    return None if data is None else int(len(data))


def _write_table(table: Any, out: str) -> None:
    if out.endswith(".parquet"):
        table.to_parquet(out, index=False)
    else:
        table.to_csv(out, sep="\t", index=False)


def _load_inputs(entry: dict[str, Any], paths: list[str]) -> Any:
    from gwaslab.common.errors import InputError, UsageError
    from gwaslab.sumstats.sumstats import load_gsf

    for p in paths:
        if not Path(p).exists():
            raise InputError(f"input file not found: {p}")
    if entry["input"] == "sumstats":
        if len(paths) != 1:
            raise UsageError(f"{entry['id']} takes exactly one --in GSF file")
        return load_gsf(paths[0], verbose=False)
    studies = [load_gsf(p, verbose=False) for p in paths]
    if entry["n_inputs"] == "2" and len(studies) != 2:
        raise UsageError(f"{entry['id']} needs exactly 2 studies, got {len(studies)}")
    if len(studies) < 2:
        raise UsageError(f"{entry['id']} needs at least 2 studies")
    owner, _ = _resolve(entry["qualname"])
    if owner.__name__ == "SumstatsPair":
        return owner(studies[0], studies[1], verbose=False)
    return owner(studies, verbose=False)


def _save_output(entry: dict[str, Any], obj: Any, result: Any, out: str | None, outputs: dict) -> Any:
    from gwaslab.common.errors import UsageError

    kind = entry["output"]
    has_out_param = any(p["name"] == "out" for p in entry["params"])
    if kind == "sumstats":
        if isinstance(result, tuple) and result and hasattr(result[0], "data"):
            result = result[0]  # transitional: v4 functions returning (Sumstats, extras)
        target = result if result is not None and hasattr(result, "data") else obj
        if out is None:
            raise UsageError(f"{entry['id']} writes sumstats; --out is required")
        target.to_gsf(out, verbose=False)
        outputs["out"] = out
        return None
    if kind == "multi":
        raise UsageError("multi-study outputs need the multi GSF format (migration step 7)")
    if kind == "table":
        if out is not None and not has_out_param and result is not None:
            tables = list(result) if isinstance(result, tuple) else [result]
            for i, table in enumerate(t for t in tables if hasattr(t, "to_csv")):
                path = out if i == 0 else str(Path(out).with_name(f"{Path(out).stem}.{i + 1}{Path(out).suffix}"))
                _write_table(table, path)
                outputs["out" if i == 0 else f"out_{i + 1}"] = path
            return None
        return None if out is not None else _preview_table(result)
    if kind == "figure":
        fig = result[0] if isinstance(result, tuple) else result
        if out is not None and not has_out_param and hasattr(fig, "savefig"):
            fig.savefig(out, bbox_inches="tight")
        if out is not None:
            outputs["out"] = out
        if hasattr(fig, "savefig"):
            import matplotlib.pyplot as plt

            plt.close(fig)
        return None
    if kind == "files":
        if isinstance(result, dict):
            outputs.update({k: str(v) for k, v in result.items()})
        elif out is not None:
            outputs["out"] = out
        return None
    return _jsonable(result)


def _preview_table(table: Any) -> Any:
    if table is None:
        return None
    return {"rows": int(len(table)), "columns": [str(c) for c in getattr(table, "columns", [])]}


def _jsonable(value: Any) -> Any:
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    to_dict = getattr(value, "to_dict", None)
    if callable(to_dict):
        try:
            return _jsonable(to_dict(orient="records"))
        except TypeError:
            return _jsonable(to_dict())
    item = getattr(value, "item", None)
    if callable(item):
        return item()
    return str(value)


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
    if ns.g_dry_run:
        missing = [p for p in in_paths if not Path(p).exists()]
        if missing:
            raise CliUsageError(f"input file not found: {', '.join(missing)}")
        return {"op": entry["id"], "status": "ok", "dry_run": True,
                "call": {"qualname": entry["qualname"], "inputs": in_paths, "out": out, "params": params},
                "outputs": {}, "value": None, "warnings": []}
    if ns.g_threads:
        os.environ["POLARS_MAX_THREADS"] = str(ns.g_threads)

    log_stream: Any = io.StringIO() if ns.g_quiet else sys.stderr
    start = time.perf_counter()
    outputs: dict[str, str] = {}
    log_buffer = io.StringIO()
    tee = _Tee(log_stream, log_buffer) if ns.g_log else log_stream
    with contextlib.redirect_stdout(tee):
        if entry["input"] == "none":
            owner, parts = _resolve(entry["qualname"])
            obj = None
            result = getattr(owner, parts[-1])(**params)
        else:
            obj = _load_inputs(entry, in_paths)
            rows_in = _rows(obj)
            _, parts = _resolve(entry["qualname"])
            result = getattr(obj, parts[-1])(**params)
        value = _save_output(entry, obj, result, out, outputs)
    if ns.g_log:
        Path(ns.g_log).write_text(log_buffer.getvalue(), encoding="utf-8")
    summary: dict[str, Any] = {}
    if obj is not None:
        returned = result if result is not None and hasattr(result, "data") else obj
        summary = {"rows_in": rows_in, "rows_out": _rows(returned)}
    return {"op": entry["id"], "status": "ok", "outputs": outputs, "value": value,
            "summary": summary, "warnings": [], "elapsed_s": round(time.perf_counter() - start, 3)}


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
