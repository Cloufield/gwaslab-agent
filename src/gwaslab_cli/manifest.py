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
