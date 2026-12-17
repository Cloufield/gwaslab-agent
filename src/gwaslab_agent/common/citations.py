"""Citations of the published methods, tools and resources behind GWASLab ops.

The registry is ``gwaslab_agent/data/citations.yaml``. Ops name its keys in ``@op(cite=...)``;
:func:`citation_entries` resolves them for the op manifest, and :func:`log_citations` writes
them at the end of the op's log section.
"""

from __future__ import annotations

import functools
from typing import Any, Sequence

from gwaslab_agent.common.package_data import DATA_DIR

CITATIONS_PATH = DATA_DIR / "citations.yaml"


@functools.lru_cache(maxsize=1)
def load_citations() -> dict[str, dict[str, str]]:
    """Return the citation registry, keyed by citation key."""
    import yaml

    raw = yaml.safe_load(CITATIONS_PATH.read_text(encoding="utf-8")) or {}
    return {str(key): {"text": str(entry["text"]), "doi": str(entry["doi"])} for key, entry in raw.items()}


def citation_entries(keys: Sequence[str]) -> list[dict[str, str]]:
    """Resolve citation keys to ``{"key", "text", "doi", "url"}`` records, in the given order.

    Raises
    ------
    KeyError
        If a key is not in the registry.
    """
    registry = load_citations()
    unknown = [key for key in keys if key not in registry]
    if unknown:
        raise KeyError(f"unknown citation key(s) {unknown}; add them to {CITATIONS_PATH.name}")
    return [{"key": key, **registry[key], "url": f"https://doi.org/{registry[key]['doi']}"} for key in keys]


def format_citation(entry: dict[str, Any]) -> str:
    """One-line reference with its DOI link."""
    return f"{entry['text']} {entry['url']}"


def log_citations(log: Any, keys: Sequence[str], *, verbose: bool = True) -> None:
    """Write a "Please cite" block for ``keys`` to ``log``."""
    if not keys:
        return
    log.write(" -Please cite the methods and tools used by this step:", verbose=verbose)
    for entry in citation_entries(keys):
        log.write(f"  -{format_citation(entry)}", verbose=verbose)
