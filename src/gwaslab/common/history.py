"""Turn the step records in a GSF into a pipeline (ARCHITECTURE.md §4.9).

``gwaslab io history --in s.gsf --as-pipeline steps.yaml`` writes the result, so an
exploratory chain of CLI calls becomes a reproducible pipeline.
"""

from __future__ import annotations

from typing import Any


def steps_of(meta: dict[str, Any]) -> list[dict[str, Any]]:
    """The step records stored in ``meta`` (oldest first)."""
    return list((meta.get("gwaslab") or {}).get("steps") or [])


def as_pipeline(records: list[dict[str, Any]], *, name: str = "replay") -> dict[str, Any]:
    """Build a pipeline dict from step records.

    A leading ``io.load`` record becomes the pipeline input ``sumstats`` (its ``fmt``
    becomes the input format); the ``path`` is left to ``--in sumstats=PATH``. Records of
    ops that take no input are skipped.
    """
    fmt = "gsf"
    steps: list[dict[str, Any]] = []
    for r in records:
        if r["op"] == "io.load":
            params = r.get("params", {})
            if params.get("fmt") == "gsf" or str(params.get("path", "")).endswith(".gsf"):
                continue  # a GSF carries its own history: loading it continues that history
            fmt = params.get("fmt", "auto")
            steps = []  # a later load starts a new history
            continue
        step = {"op": r["op"]}
        step.update({k: v for k, v in r.get("params", {}).items() if k not in ("verbose",)})
        steps.append(step)
    return {
        "pipeline": name,
        "version": 1,
        "description": "Replay of recorded steps.",
        "inputs": {"sumstats": {"kind": "sumstats", "fmt": fmt}},
        "steps": steps,
    }
