"""Run a validated pipeline in memory, with checkpoints and resume (ARCHITECTURE.md §4.4, §4.10).

``run.json`` in the output directory is rewritten after every step. Steps with
``checkpoint: true`` also write every input object as GSF under ``checkpoints/``;
``resume=True`` reloads the last checkpoint and skips the steps before it.
"""

from __future__ import annotations

import hashlib
import importlib
import json
import os
import time
from pathlib import Path
from typing import Any, Optional

from gwaslab_agent.common.errors import GwaslabError, InputError, UsageError
from gwaslab_agent.pipeline import spec as spec_mod
from gwaslab_agent.pipeline.outputs import jsonable, save_output, table_checksum
from gwaslab_agent.sumstats.multi import SumstatsMulti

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
        from gwaslab_agent.sumstats.multi import is_multi_gsf, load_multi_gsf
        from gwaslab_agent.sumstats.sumstats import load_gsf

        try:
            if is_multi_gsf(path):
                return load_multi_gsf(path, verbose=verbose)
            return load_gsf(path, verbose=verbose)
        except GwaslabError:
            raise
        except Exception as exc:  # pyarrow/polars/OS errors of a corrupt or unreadable file
            raise InputError(f"cannot read GSF {path}: {exc}") from exc
    from gwaslab_agent.api.io import load as load_fn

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
            missing = [c for c in entry.get("needs", []) if not columns[name] & set(c.split("|"))]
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


def _multi_key(names: list[str]) -> str:
    """Key of a carried multi object: its input names, sorted, joined by ``+`` (§4.4)."""
    return "+".join(sorted(names))


def _write_json_atomic(path: Path, state: dict[str, Any]) -> None:
    """Write ``state`` to ``path`` through a temporary file, so a reader never sees half a file."""
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(state, indent=1, default=str), encoding="utf-8")
    os.replace(tmp, path)


def _resume_point(run_path: Path, fingerprint: str) -> tuple[list[dict[str, Any]], int, dict[str, str], dict[str, str]]:
    """Records kept, first step to run, and the checkpoint files of the last checkpoint of a previous run."""
    previous = json.loads(run_path.read_text(encoding="utf-8"))
    if previous.get("fingerprint") != fingerprint:
        raise UsageError(f"{run_path} belongs to a different pipeline or inputs; cannot resume")
    records: list[dict[str, Any]] = []
    last_ckpt = None
    for r in previous.get("steps", []):
        if r.get("status") != "ok" or r["index"] != len(records) + 1:
            break
        records.append(r)
        if "checkpoint" in r:
            last_ckpt = r
    if last_ckpt is None:
        return [], 1, {}, {}
    records = [r for r in records if r["index"] <= last_ckpt["index"]]
    return records, last_ckpt["index"] + 1, last_ckpt["checkpoint"], last_ckpt.get("checkpoint_multi", {})


def _step_object(step: spec_mod.Step, entry: dict[str, Any], objects: dict[str, Any],
                 carried: dict[str, Any], verbose: bool) -> Any:
    """The object a step runs on: one input, or the multi object of the inputs in ``on``.

    A multi-input step on the same set of inputs as an earlier multi-input step uses that
    step's multi object (carried forward, like single-input steps that change their input).
    """
    names = step.on or list(objects)[:1]
    if entry["input"] == "none":
        return None
    if entry["input"] == "sumstats":
        obj = objects[names[0]]
        if isinstance(obj, SumstatsMulti):
            raise UsageError(f"{step.op} runs on one study, but input {names[0]!r} is a multi GSF")
        return obj
    if len(names) == 1 and isinstance(objects[names[0]], SumstatsMulti):
        return objects[names[0]]
    if len(names) < 2:
        raise UsageError(f"{step.op} needs at least 2 inputs in 'on' (or one multi GSF)")
    key = _multi_key(names)
    if key not in carried:
        carried[key] = SumstatsMulti([objects[n] for n in names], verbose=verbose)
    return carried[key]


def _run_step(step: spec_mod.Step, entry: dict[str, Any], objects: dict[str, Any], carried: dict[str, Any],
              record: dict[str, Any], verbose: bool) -> None:
    """Run one step, update ``objects``/``carried`` with its result and fill ``record``."""
    names = step.on or list(objects)[:1]
    owner, attr = _resolve_attr(entry["qualname"])
    obj = _step_object(step, entry, objects, carried, verbose)
    params = {p["name"] for p in entry["params"]}
    rows_in = len(obj.data) if obj is not None else None
    call = dict(step.params)
    if "out" not in params:
        call.pop("out", None)  # written below from the result
    if "verbose" in params and not verbose:
        call["verbose"] = False  # also quiets objects the op creates, which have their own log
    if obj is None:
        result = getattr(owner, attr)(**call)
    else:
        with obj.log.muted_if(not verbose):
            result = getattr(obj, attr)(**call)
    from gwaslab_agent.common.registry import last_citations

    cited = list(last_citations())  # before saving, which may run another op
    outputs: dict[str, str] = {}
    value = save_output(entry, obj, result, step.params.get("out"), outputs,
                        require_sumstats_out=False, verbose=verbose)
    new = result[0] if isinstance(result, tuple) else result
    rows_out = None
    if entry["output"] == "sumstats" and entry["input"] == "sumstats" and new is not None and hasattr(new, "data"):
        objects[names[0]] = new
    if entry["input"] == "sumstats":
        rows_out = len(objects[names[0]].data)
    elif entry["output"] == "multi" and isinstance(new, SumstatsMulti):
        if len(names) == 1:
            objects[names[0]] = new
        else:
            carried[_multi_key(names)] = new
        rows_out = len(new.data)
    record.update(status="ok", outputs=outputs, value=value, rows_in=rows_in, rows_out=rows_out)
    if cited:
        record["citations"] = cited


def run(source: str | Path, *, inputs: dict[str, str], out_dir: str | Path,
        overrides: Optional[dict[str, Any]] = None, resume: bool = False,
        verbose: bool = True) -> dict[str, Any]:
    """Run a pipeline and return the run result (one JSON-serialisable dict).

    Parameters
    ----------
    source : str or Path
        Pipeline YAML path or built-in name (``gwaslab-agent list pipelines``).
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
    from gwaslab_agent.common.registry import MANIFEST_PATH, load_manifest

    manifest = load_manifest(MANIFEST_PATH)
    by_id = {o["id"]: o for o in manifest["ops"]}
    pipe = spec_mod.load(source)
    out_dir = os.path.normpath(str(out_dir))  # "out/" must not give "out//x" in ${out_dir}/x
    spec_mod.resolve(pipe, inputs=inputs, out_dir=out_dir, overrides=overrides, manifest=manifest)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    run_path = out_dir / RUN_FILE
    fingerprint = _fingerprint_steps(pipe, inputs)
    started = time.perf_counter()

    records: list[dict[str, Any]] = []
    start_index, checkpoint_files, checkpoint_multi = 1, {}, {}
    if resume and run_path.exists():
        records, start_index, checkpoint_files, checkpoint_multi = _resume_point(run_path, fingerprint)
    if checkpoint_files:
        objects = {name: _load_input(p, "gsf", verbose) for name, p in checkpoint_files.items()}
    else:
        objects = {name: _load_input(path, verbose=verbose, **pipe.inputs[name]) for name, path in inputs.items()}
    carried = {key: _load_input(p, "gsf", verbose) for key, p in checkpoint_multi.items()}
    _check_needs_chain(pipe, objects, by_id, start_index)

    def write_state(status: str) -> None:
        _write_json_atomic(run_path, {"pipeline": pipe.name, "source": pipe.source, "fingerprint": fingerprint,
                                      "status": status, "inputs": inputs, "params": pipe.resolved_params,
                                      "steps": records})

    for step in pipe.resolved_steps:
        if step.index < start_index:
            continue
        t0 = time.perf_counter()
        record: dict[str, Any] = {"index": step.index, "op": step.op, "status": "running"}
        try:
            _run_step(step, by_id[step.op], objects, carried, record, verbose)
            record["elapsed_s"] = round(time.perf_counter() - t0, 3)
            if step.checkpoint:
                ckpt_dir = out_dir / "checkpoints"
                record["checkpoint"] = _write_checkpoints(objects, ckpt_dir, step.index, verbose=verbose)
                if carried:
                    record["checkpoint_multi"] = _write_checkpoints(carried, ckpt_dir, step.index, verbose=verbose)
        except Exception as exc:
            error = exc.to_dict() if isinstance(exc, GwaslabError) else {"type": type(exc).__name__,
                                                                          "message": str(exc)}
            record.update(status="error", error=error, elapsed_s=round(time.perf_counter() - t0, 3))
            records.append(record)
            write_state("error")
            try:  # the CLI error result carries the run so far (§4.5)
                exc.run_partial = {"pipeline": pipe.name, "steps": jsonable(records), "failed_step": step.index}
            except AttributeError:
                pass
            raise
        records.append(record)
        write_state("running")

    write_state("ok")
    outputs = {}
    for r in records:
        for k, v in (r.get("outputs") or {}).items():
            outputs[f"step{r['index']}.{k}"] = v
    from gwaslab_agent.common.citations import citation_entries

    cited = dict.fromkeys(k for r in records for k in r.get("citations", []))  # once each, step order
    citations = citation_entries(list(cited))
    return {"op": "run", "pipeline": pipe.name, "status": "ok", "outputs": outputs,
            "value": None, "steps": jsonable(records),
            "checksums": {name: table_checksum(o) for name, o in objects.items()},
            "resumed_from": start_index if start_index > 1 else None,
            "warnings": [], "citations": citations,
            "elapsed_s": round(time.perf_counter() - started, 3)}
