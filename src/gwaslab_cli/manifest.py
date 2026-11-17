"""Locate and read the ops manifest without importing ``gwaslab`` (ARCHITECTURE.md §3 L5)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
from typing import Any

GROUPS = ("io", "qc", "harmonize", "ops", "analysis", "viz", "multi", "reference", "config")


def manifest_path() -> Path:
    """Path of ``gwaslab/data/ops_manifest.json``; ``find_spec`` does not run ``gwaslab/__init__``."""
    spec = importlib.util.find_spec("gwaslab")
    if spec is None or not spec.submodule_search_locations:
        raise RuntimeError("gwaslab package not found")
    return Path(list(spec.submodule_search_locations)[0]) / "data" / "ops_manifest.json"


def read_manifest() -> dict[str, Any]:
    """Read the committed manifest."""
    return json.loads(manifest_path().read_text(encoding="utf-8"))


def read_topics() -> list[dict[str, Any]]:
    """Top-level task categories of ``gwaslab/data/op_topics.yaml`` (with their ``children``)."""
    import yaml

    raw = yaml.safe_load((manifest_path().parent / "op_topics.yaml").read_text(encoding="utf-8"))
    return raw["topics"]


def topic_ids() -> set[str]:
    """Ids an op may name in ``topic`` / ``see_also``: the leaves of ``op_topics.yaml``."""
    ids: set[str] = set()
    for t in read_topics():
        ids.update(c["id"] for c in t.get("children", [])) if t.get("children") else ids.add(t["id"])
    return ids


def pipelines_dir() -> Path:
    """Directory of the built-in pipelines, ``gwaslab/data/pipelines``."""
    return manifest_path().parent / "pipelines"


def read_pipeline(name_or_path: str) -> dict[str, Any] | None:
    """Raw YAML of a built-in pipeline or a pipeline file; ``None`` if neither exists."""
    import yaml

    path = Path(name_or_path)
    if not (path.suffix in (".yaml", ".yml") and path.exists()):
        path = pipelines_dir() / f"{name_or_path}.yaml"
        if not path.exists():
            return None
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    if isinstance(raw, dict):
        raw["source"] = str(path)
    return raw


def list_pipelines() -> list[dict[str, Any]]:
    """Name and description of every built-in pipeline."""
    out = []
    for p in sorted(pipelines_dir().glob("*.yaml")):
        raw = read_pipeline(str(p)) or {}
        out.append({"pipeline": raw.get("pipeline", p.stem), "description": raw.get("description", ""),
                    "command": f"gwaslab run {p.stem}"})
    return out


def themes_dir() -> Path:
    """Directory of the plot themes, ``gwaslab/viz/themes`` (no ``gwaslab`` import)."""
    return manifest_path().parent.parent / "viz" / "themes"


def list_styles() -> list[dict[str, Any]]:
    """Plot themes for ``style=`` (ARCHITECTURE.md §3 L3 viz rule 5); ``academic`` first.

    Same content as ``gwaslab.viz.themes.list_themes()``, read without importing gwaslab.
    """
    import yaml

    out = []
    for p in sorted(themes_dir().glob("*.yaml")):
        if p.stem == "style_schema":
            continue
        raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
        meta = raw.get("theme") or {}
        out.append({"style": p.stem, "description": str(meta.get("description", "")),
                    "base": "" if p.stem == "academic" else "academic"})
    out.sort(key=lambda t: (t["style"] != "academic", t["style"]))
    return out
