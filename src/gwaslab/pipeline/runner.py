"""Run a validated pipeline in memory, with checkpoints and resume (ARCHITECTURE.md §4.4, §4.10).

``run.json`` in the output directory is rewritten after every step. Steps with
``checkpoint: true`` also write every input object as GSF under ``checkpoints/``;
``resume=True`` reloads the last checkpoint and skips the steps before it.
"""

from __future__ import annotations

import hashlib
import importlib
import json
import time
from pathlib import Path
from typing import Any, Optional

from gwaslab.common.errors import GwaslabError, InputError, UsageError
from gwaslab.pipeline import spec as spec_mod
from gwaslab.pipeline.outputs import jsonable, save_output, table_checksum
from gwaslab.sumstats.multi import SumstatsMulti

RUN_FILE = "run.json"


def _resolve_attr(qualname: str) -> tuple[Any, str]:
    module_name, _, attr_path = qualname.partition(":")
    obj: Any = importlib.import_module(module_name)
    parts = attr_path.split(".")
    for part in parts[:-1]:
        obj = getattr(obj, part)
    return obj, parts[-1]


def _load_input(path: str, fmt: str, verbose: bool, load: Optional[dict[str, Any]] = None,
                kind: Optional[str] = None) -> Any:
    """Load one pipeline input; ``fmt``, ``load`` and ``kind`` are its spec entries (§4.4)."""
    if not Path(path).exists():
        raise InputError(f"input file not found: {path}")
    if fmt == "gsf" or str(path).endswith(".gsf"):
        from gwaslab.sumstats.multi import is_multi_gsf, load_multi_gsf
        from gwaslab.sumstats.sumstats import load_gsf

        if is_multi_gsf(path):
            return load_multi_gsf(path, verbose=verbose)
        return load_gsf(path, verbose=verbose)
    from gwaslab.api.io import load as load_fn

    return load_fn(path, fmt=fmt, verbose=verbose, **(load or {}))


def _fingerprint_steps(pipe: spec_mod.Pipeline, inputs: dict[str, str]) -> str:
    payload = json.dumps({"steps": [(s.op, s.params, s.on) for s in pipe.resolved_steps], "inputs": inputs,
                          "input_specs": pipe.inputs},
                         sort_keys=True, default=str)
    return hashlib.blake2b(payload.encode(), digest_size=12).hexdigest()


def _check_needs_chain(pipe: spec_mod.Pipeline, objects: dict[str, Any], by_id: dict[str, Any],
                       start: int) -> None:
    columns = {name: set(map(str, getattr(obj.data, "columns", ()))) for name, obj in objects.items()}
    errors = []
    for step in pipe.resolved_steps:
        if step.index < start:
            continue
        entry = by_id[step.op]
        names = step.on or list(objects)[:1]
        for name in names if entry["input"] == "sumstats" else []:
            missing = [c for c in entry.get("needs", []) if c not in columns[name]]
            if missing:
                errors.append(f"step {step.index} ({step.op}) needs {missing} on input {name}, "
                              "not produced by the input or an earlier step")
            columns[name].update(entry.get("produces", []))
    if errors:
        raise InputError("pipeline cannot run:\n  " + "\n  ".join(errors))


def _write_checkpoints(objects: dict[str, Any], directory: Path, step: int, *, verbose: bool) -> dict[str, str]:
    directory.mkdir(exist_ok=True)
    files = {}
    for name, obj in objects.items():
        path = str(directory / f"step{step}.{name}.gsf")
        if isinstance(obj, SumstatsMulti):
            obj.to_gsf(path, verbose=False)
        else:
            obj.save(fmt="gsf", out=path, verbose=verbose)
        files[name] = path
    return files


def run(source: str | Path, *, inputs: dict[str, str], out_dir: str | Path,
        overrides: Optional[dict[str, Any]] = None, resume: bool = False,
        verbose: bool = True) -> dict[str, Any]:
    """Run a pipeline and return the run result (one JSON-serialisable dict).

    Parameters
    ----------
    source : str or Path
        Pipeline YAML path or built-in name (``gwaslab list pipelines``).
    inputs : dict
        Input name → file path.
    out_dir : str or Path
        Directory for ``run.json``, checkpoints and ``${out_dir}`` outputs.
    overrides : dict, optional
        Values for pipeline params (``--set KEY=VALUE``).
    resume : bool
        Skip steps completed before the last checkpoint of a previous run in ``out_dir``.
    verbose : bool
        Write progress to the log.
    """
    from gwaslab.common.registry import MANIFEST_PATH, load_manifest

    manifest = load_manifest(MANIFEST_PATH)
    by_id = {o["id"]: o for o in manifest["ops"]}
    pipe = spec_mod.load(source)
    spec_mod.resolve(pipe, inputs=inputs, out_dir=out_dir, overrides=overrides, manifest=manifest)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    run_path = out_dir / RUN_FILE
    fingerprint = _fingerprint_steps(pipe, inputs)
    started = time.perf_counter()

    records: list[dict[str, Any]] = []
    start_index = 1
    checkpoint_files: dict[str, str] = {}
    if resume and run_path.exists():
        previous = json.loads(run_path.read_text(encoding="utf-8"))
        if previous.get("fingerprint") != fingerprint:
            raise UsageError(f"{run_path} belongs to a different pipeline or inputs; cannot resume")
        done = [r for r in previous.get("steps", []) if r.get("status") == "ok"]
        last_ckpt = None
        for r in done:
            if r["index"] != len(records) + 1:
                break
            records.append(r)
            if "checkpoint" in r:
                last_ckpt = r
        if last_ckpt is None:
            records = []
        else:
            records = [r for r in records if r["index"] <= last_ckpt["index"]]
            checkpoint_files = last_ckpt["checkpoint"]
            start_index = last_ckpt["index"] + 1

    if checkpoint_files:
        objects = {name: _load_input(p, "gsf", verbose) for name, p in checkpoint_files.items()}
    else:
        objects = {name: _load_input(path, verbose=verbose, **pipe.inputs[name]) for name, path in inputs.items()}
    _check_needs_chain(pipe, objects, by_id, start_index)

    def write_state(status: str) -> dict[str, Any]:
        state = {"pipeline": pipe.name, "source": pipe.source, "fingerprint": fingerprint,
                 "status": status, "inputs": inputs, "params": overrides or {}, "steps": records}
        run_path.write_text(json.dumps(state, indent=1, default=str), encoding="utf-8")
        return state

    for step in pipe.resolved_steps:
        if step.index < start_index:
            continue
        entry = by_id[step.op]
        names = step.on or list(objects)[:1]
        owner, attr = _resolve_attr(entry["qualname"])
        t0 = time.perf_counter()
        record: dict[str, Any] = {"index": step.index, "op": step.op, "status": "running"}
        try:
            if entry["input"] == "none":
                obj = None
            elif entry["input"] == "sumstats":
                obj = objects[names[0]]
                if isinstance(obj, SumstatsMulti):
                    raise UsageError(f"{step.op} runs on one study, but input {names[0]!r} is a multi GSF")
            elif len(names) == 1 and isinstance(objects[names[0]], SumstatsMulti):
                obj = objects[names[0]]
            else:
                if len(names) < 2:
                    raise UsageError(f"{step.op} needs at least 2 inputs in 'on' (or one multi GSF)")
                obj = SumstatsMulti([objects[n] for n in names], verbose=verbose)
            params = {p["name"] for p in entry["params"]}
            rows_in = len(obj.data) if obj is not None else None
            call = dict(step.params)
            if "out" not in params:
                call.pop("out", None)  # written below from the result
            if obj is None:
                if "verbose" in params and not verbose:
                    call["verbose"] = False
                result = getattr(owner, attr)(**call)
            else:
                with obj.log.muted_if(not verbose):
                    result = getattr(obj, attr)(**call)
            outputs: dict[str, str] = {}
            value = save_output(entry, obj, result, step.params.get("out"), outputs,
                                require_sumstats_out=False, verbose=verbose)
            if entry["output"] == "sumstats" and entry["input"] == "sumstats":
                new = result[0] if isinstance(result, tuple) else result
                if new is not None and hasattr(new, "data"):
                    objects[names[0]] = new
            record.update(status="ok", outputs=outputs, value=value, rows_in=rows_in,
                          rows_out=len(objects[names[0]].data) if entry["input"] == "sumstats" else None,
                          elapsed_s=round(time.perf_counter() - t0, 3))
            if step.checkpoint:
                record["checkpoint"] = _write_checkpoints(objects, out_dir / "checkpoints", step.index, verbose=verbose)
        except GwaslabError as exc:
            record.update(status="error", error=exc.to_dict(), elapsed_s=round(time.perf_counter() - t0, 3))
            records.append(record)
            write_state("error")
            raise
        except Exception as exc:
            record.update(status="error", error={"type": type(exc).__name__, "message": str(exc)},
                          elapsed_s=round(time.perf_counter() - t0, 3))
            records.append(record)
            write_state("error")
            raise
        records.append(record)
        write_state("running")

    write_state("ok")
    outputs = {}
    for r in records:
        for k, v in (r.get("outputs") or {}).items():
            outputs[f"step{r['index']}.{k}"] = v
    return {"op": "run", "pipeline": pipe.name, "status": "ok", "outputs": outputs,
            "value": None, "steps": jsonable(records),
            "checksums": {name: table_checksum(o) for name, o in objects.items()},
            "resumed_from": start_index if start_index > 1 else None,
            "warnings": [], "elapsed_s": round(time.perf_counter() - started, 3)}
