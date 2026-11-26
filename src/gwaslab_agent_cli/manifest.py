"""Locate and read the ops manifest without importing ``gwaslab`` (ARCHITECTURE.md §3 L5)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from _gwaslab_agent_catalog import (
    list_pipelines as list_pipelines,
    manifest_path as manifest_path,
    pipelines_dir as pipelines_dir,
    read_manifest as read_manifest,
    read_pipeline as read_pipeline,
    read_topics as read_topics,
)


def topic_ids() -> set[str]:
    """Ids an op may name in ``topic`` / ``see_also``: the leaves of ``op_topics.yaml``."""
    ids: set[str] = set()
    for t in read_topics():
        ids.update(c["id"] for c in t.get("children", [])) if t.get("children") else ids.add(t["id"])
    return ids


def command_index(ops: list[dict[str, Any]]) -> dict[tuple[str, str], dict[str, Any]]:
    """Index task commands and the existing spellings accepted by the dispatcher."""
    commands = {}
    for op in ops:
        for command in (op["command"], *op["cli"]["aliases"]):
            _, group, name = command.split()
            path = (group, name)
            if path in commands and commands[path]["id"] != op["id"]:
                raise ValueError(f"command {command!r} is ambiguous")
            commands[path] = op
    return commands


def themes_dir() -> Path:
    """Directory of the plot themes, ``gwaslab_agent/viz/themes`` (no ``gwaslab`` import)."""
    return manifest_path().parent.parent / "viz" / "themes"


def list_styles() -> list[dict[str, Any]]:
    """Plot themes for ``style=`` (ARCHITECTURE.md §3 L3 viz rule 5); ``gwaslab`` first.

    Same content as ``gwaslab_agent.viz.themes.list_themes()``, read without importing gwaslab.
    """
    import yaml

    out = []
    for p in sorted(themes_dir().glob("*.yaml")):
        if p.stem == "style_schema":
            continue
        raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
        meta = raw.get("theme") or {}
        out.append({"style": p.stem, "description": str(meta.get("description", "")),
                    "base": "" if p.stem == "gwaslab" else "gwaslab"})
    out.sort(key=lambda t: (t["style"] != "gwaslab", t["style"]))
    return out
