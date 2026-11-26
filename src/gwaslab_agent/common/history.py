"""Turn the step records in a GSF into a pipeline (ARCHITECTURE.md §4.9).

``gwaslab-agent io history --in s.gsf --as-pipeline steps.yaml`` writes the result, so an
exploratory chain of CLI calls becomes a reproducible pipeline.
"""

from __future__ import annotations

from pathlib import PurePath
from typing import Any


def steps_of(meta: dict[str, Any]) -> list[dict[str, Any]]:
    """The step records stored in ``meta`` (oldest first)."""
    return list((meta.get("gwaslab") or {}).get("steps") or [])


def as_pipeline(records: list[dict[str, Any]], *, name: str = "replay") -> dict[str, Any]:
    """Build a pipeline dict from step records.

    A leading ``io.load`` record becomes the pipeline input ``sumstats``: its ``fmt`` becomes
    the input format and its other parameters (``build``, column mappings, ...) the input's
    ``load`` mapping; the ``path`` is left to ``--in sumstats=PATH``. Records of
    ops that take no input, and ``io.history`` reads, are skipped. An ``out`` parameter becomes
    ``${out_dir}/<file name>``, so a replay writes into its output directory; other path
    parameters are recorded as absolute paths. The pipeline stops before the first record that
    cannot be replayed (a ``manual_edit``, or a parameter value with no plain-data form), and
    its description says so.
    """
    fmt = "gsf"
    load: dict[str, Any] = {}
    steps: list[dict[str, Any]] = []
    description = "Replay of recorded steps."
    for r in records:
        if r.get("replayable", True) is False:
            why = ("the table was changed outside an op" if r["op"] == "manual_edit"
                   else "a parameter value was recorded only by its type")
            description += (f" Stopped before step {r.get('index', '?')} ({r['op']}): {why},"
                            " so this and later steps cannot be replayed.")
            break
        if r["op"] == "io.load":
            params = r.get("params", {})
            if params.get("fmt") == "gsf" or str(params.get("path", "")).endswith(".gsf"):
                continue  # a GSF carries its own history: loading it continues that history
            fmt = params.get("fmt", "auto")
            load = {k: v for k, v in params.items() if k not in ("path", "fmt", "verbose") and v is not None}
            steps = []  # a later load starts a new history
            continue
        if r["op"] == "io.history":
            continue  # reading the records changes nothing to replay
        step = {"op": r["op"]}
        step.update({k: v for k, v in r.get("params", {}).items() if k not in ("verbose",)})
        if isinstance(step.get("out"), str) and step["out"]:
            step["out"] = "${out_dir}/" + PurePath(step["out"]).name
        steps.append(step)
    return {
        "pipeline": name,
        "version": 1,
        "description": description,
        "inputs": {"sumstats": {"kind": "sumstats", "fmt": fmt, **({"load": load} if load else {})}},
        "steps": steps,
    }
