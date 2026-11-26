"""``gwaslab-agent run <pipeline> ...`` (ARCHITECTURE.md §4.3, §4.4, §4.10)."""

from __future__ import annotations

import io
import os
import sys
from pathlib import Path
from typing import Any

from gwaslab_agent_cli.build_parser import CliUsageError, Parser
from gwaslab_agent_cli.execute import _Tee, check_out_path, write_log
from gwaslab_agent_cli.manifest import read_pipeline


def _pairs(values: list[str], flag: str) -> dict[str, str]:
    out = {}
    for v in values:
        key, sep, val = v.partition("=")
        if not sep or not key:
            raise CliUsageError(f"{flag} expects NAME=VALUE, got {v!r}")
        out[key] = val
    return out


def _parser() -> Parser:
    p = Parser(prog="gwaslab-agent run", add_help=False)
    p.add_argument("pipeline")
    p.add_argument("--in", dest="inputs", action="append", default=[], metavar="NAME=PATH")
    p.add_argument("--out-dir", dest="out_dir", default=None)
    p.add_argument("--set", dest="sets", action="append", default=[], metavar="KEY=VALUE")
    p.add_argument("--resume", action="store_true")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--log", default=None)
    p.add_argument("--threads", type=int, default=None)
    p.add_argument("--dry-run", dest="dry_run", action="store_true")
    return p


def run_pipeline(argv: list[str]) -> dict[str, Any]:
    """Parse ``argv``, run the pipeline and return the run result."""
    ns = _parser().parse_args(argv)
    raw = read_pipeline(ns.pipeline)
    if raw is None:
        raise CliUsageError(f"unknown pipeline {ns.pipeline}; run `gwaslab-agent list pipelines`")
    declared = list((raw.get("inputs") or {}).keys())
    if len(declared) == 1 and len(ns.inputs) == 1 and "=" not in ns.inputs[0]:
        inputs = {declared[0]: ns.inputs[0]}  # one input: the name may be left out
    else:
        inputs = _pairs(ns.inputs, "--in")
    overrides = _pairs(ns.sets, "--set")
    out_dir = os.path.normpath(ns.out_dir) if ns.out_dir else "."  # "out/" must not give "out//x"
    check_out_path(os.path.join(out_dir, "run.json"), "--out-dir")
    if ns.log:
        check_out_path(ns.log, "--log", create_parents=False)
    if ns.threads is not None and ns.threads < 1:
        raise CliUsageError(f"--threads must be at least 1, got {ns.threads}")
    if ns.threads:
        os.environ["POLARS_MAX_THREADS"] = str(ns.threads)

    from gwaslab_agent.pipeline import spec
    from gwaslab_agent.pipeline.runner import run

    source = raw["source"]
    if ns.threads and "threads" not in overrides and "threads" in spec.load(source).params:
        overrides["threads"] = str(ns.threads)  # the pipeline passes ${threads} to its steps
    if ns.dry_run:
        pipe = spec.resolve(spec.load(source), inputs=inputs, out_dir=out_dir, overrides=overrides)
        missing = [p for p in inputs.values() if not Path(p).exists()]
        if missing:
            from gwaslab_agent.common.errors import InputError

            raise InputError(f"input file not found: {', '.join(missing)}")
        return {"op": "run", "pipeline": pipe.name, "status": "ok", "dry_run": True, "outputs": {},
                "value": {"steps": [{"index": s.index, "op": s.op, "params": s.params, "on": s.on,
                                     "checkpoint": s.checkpoint} for s in pipe.resolved_steps]},
                "warnings": []}

    log_stream: Any = io.StringIO() if ns.quiet else sys.stderr
    buffer = io.StringIO()
    target = _Tee(log_stream, buffer) if ns.log else log_stream
    try:
        from gwaslab_agent.common.log import log_to

        with log_to(target):
            return run(source, inputs=inputs, out_dir=out_dir, overrides=overrides,
                       resume=ns.resume, verbose=not ns.quiet or bool(ns.log))
    finally:
        if ns.log:
            write_log(ns.log, buffer.getvalue())


