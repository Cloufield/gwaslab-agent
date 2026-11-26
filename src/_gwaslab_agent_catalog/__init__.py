"""Read the installed operation catalog without importing the execution package."""

from __future__ import annotations

import importlib.util
import json
import re
from pathlib import Path
from typing import Any
from unicodedata import normalize

INPUT_KINDS = ("none", "sumstats", "multi")


def manifest_path() -> Path:
    spec = importlib.util.find_spec("gwaslab_agent")
    if spec is None or not spec.submodule_search_locations:
        raise RuntimeError("gwaslab package not found")
    return Path(next(iter(spec.submodule_search_locations))) / "data" / "ops_manifest.json"


def read_manifest() -> dict[str, Any]:
    return json.loads(manifest_path().read_text(encoding="utf-8"))


def read_topics() -> list[dict[str, Any]]:
    import yaml

    return yaml.safe_load(manifest_path().with_name("op_topics.yaml").read_text(encoding="utf-8"))["topics"]


def list_topics() -> list[dict[str, Any]]:
    """Return the task categories and their child topics in display order."""
    return read_manifest()["topics"]


def topic_keys(topics: list[dict[str, Any]]) -> dict[str, set[str]]:
    """Map each topic to the leaves to include when filtering on it."""
    leaves = {}
    for topic in topics:
        key = topic["id"]
        children = topic.get("children", [])
        leaves[key] = {child["id"] for child in children} or {key}
        leaves.update({child["id"]: {child["id"]} for child in children})
    return leaves


def normalize_query(query: str) -> str:
    return re.sub(r"[\s._-]+", " ", normalize("NFKC", query).lower()).strip()


def _summary(op: dict[str, Any]) -> dict[str, Any]:
    keys = ("id", "command", "input", "output", "summary", "topic", "n_inputs")
    return {**{key: op[key] for key in keys}, "python": op["python"]["name"]}


def list_ops() -> list[dict[str, Any]]:
    """Return summaries for all registered operations."""
    return [_summary(op) for op in read_manifest()["ops"]]


def search(query: str = "", *, topic: str | None = None, input: str | None = None) -> list[dict[str, Any]]:
    """Find operations by words and optional task and input-kind filters."""
    manifest = read_manifest()
    leaves = topic_keys(manifest["topics"])
    if topic is not None and topic not in leaves:
        raise ValueError(f"unknown topic {topic!r}; use the topic catalog to see valid ids")
    if input is not None and input not in INPUT_KINDS:
        raise ValueError(f"unknown input kind {input!r}; expected one of {', '.join(INPUT_KINDS)}")
    phrase = normalize_query(query)
    terms = phrase.split()
    matches = [
        op for op in manifest["ops"]
        if (input is None or op["input"] == input)
        and (topic is None or leaves[topic].intersection((op["topic"], op["see_also"])))
        and all(term in op["search_text"] for term in terms)
    ]
    matches.sort(key=lambda op: (phrase not in op["search_names"], op["id"]))
    return [_summary(op) for op in matches]


def list_formats() -> list[str]:
    """Sorted format names of the bundled formatbook (``gwaslab_agent.io.formatbook``'s default book).

    A fresh process has no configured book (``options.paths["formatbook"]`` is set only in a
    Python session), so the CLI reads the bundled ``data/formatbook.json``.
    """
    book = manifest_path().with_name("formatbook.json")
    return sorted(json.loads(book.read_text(encoding="utf-8")))


def pipelines_dir() -> Path:
    return manifest_path().parent / "pipelines"


def read_pipeline(name_or_path: str) -> dict[str, Any] | None:
    import yaml

    path = Path(name_or_path)
    if not (path.suffix in (".yaml", ".yml") and path.is_file()):
        path = pipelines_dir() / f"{name_or_path}.yaml"
        if not path.is_file():
            return None
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    if isinstance(raw, dict):
        raw["source"] = str(path)
        return raw
    return None


def list_pipelines() -> list[dict[str, Any]]:
    """List installed built-in workflows by name."""
    result = []
    for path in sorted(pipelines_dir().glob("*.yaml")):
        raw = read_pipeline(str(path)) or {}
        result.append({"pipeline": raw.get("pipeline", path.stem), "description": raw.get("description", ""),
                       "command": f"gwaslab-agent run {path.stem}"})
    return result


def describe(name: str) -> dict[str, Any]:
    """Return the schema of an operation ID, built-in workflow, or pipeline YAML."""
    if "." in name and not name.endswith((".yaml", ".yml")):
        for op in read_manifest()["ops"]:
            if op["id"] == name:
                return op
    else:
        pipeline = read_pipeline(name)
        if pipeline is not None:
            return pipeline
    raise ValueError(f"unknown op or pipeline {name!r}")
