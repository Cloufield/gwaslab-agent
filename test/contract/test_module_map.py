"""Every module has a test file and every test file has a module (ARCHITECTURE.md §5.7 "Layout").

``test/`` mirrors ``src/``: ``test/<dir>/test_<stem>.py`` covers ``src/gwaslab/<dir>/<module>.py``
when ``stem`` is the module's path below ``<dir>`` with ``/`` written as ``_`` (``viz/prepare/
region.py`` → ``test/viz/test_prepare_region.py``), alone or followed by ``_<topic>``
(``test/qc/test_fill_eaf.py``). A subpackage counts as a target for test files too
(``schema/status/`` ← ``test/schema/test_status_golden.py``), so such a file is not an
orphan; its modules still need their own test files to leave the untested list.
Vendored ``extension/`` packages are targets but not modules (interface only). ``test/cli/`` mirrors ``src/gwaslab_cli/``.

Modules without a test file and test files without a module are listed in
``module_map_baseline.json``; the lists only shrink. A new module without a test, or a new test
file without a module, fails; so does a baseline entry that is no longer true (remove it).

    python test/contract/test_module_map.py --write    # rewrite the baseline (review the diff)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TEST = ROOT / "test"
BASELINE = Path(__file__).with_name("module_map_baseline.json")

SOURCES = {"": ROOT / "src" / "gwaslab", "cli": ROOT / "src" / "gwaslab_cli"}
# Cross-layer tests: they test rules or budgets, not a module.
CROSS_LAYER = {"contract", "compat", "perf"}
# Vendored code: only the interface is tested (§5.7 "Out of scope by design").
VENDORED = ("extension/gwas_sumstats_tools/", "extension/ldsc/", "extension/mrmega/",
            "extension/multisusie/", "extension/prscs/")


def modules() -> list[str]:
    out = []
    for prefix, base in SOURCES.items():
        for p in sorted(base.rglob("*.py")):
            rel = p.relative_to(base).as_posix()
            if "__pycache__" in rel or p.name in ("__init__.py", "__main__.py") or p.name.startswith("_"):
                continue
            if rel.startswith(VENDORED):
                continue
            out.append(f"{prefix}/{rel}" if prefix else rel)
    return out


def packages() -> list[str]:
    """Subpackages as test targets (``schema/status/`` ← ``test/schema/test_status.py``)."""
    out = []
    for prefix, base in SOURCES.items():
        for p in sorted(base.rglob("__init__.py")):
            rel = p.parent.relative_to(base).as_posix()
            if rel == "." or "__pycache__" in rel or ((rel + "/").startswith(VENDORED) and rel + "/" not in VENDORED):
                continue
            out.append(f"{prefix}/{rel}/" if prefix else f"{rel}/")
    return out


def test_files() -> list[str]:
    out = []
    for p in sorted(TEST.rglob("test_*.py")):
        rel = p.relative_to(TEST).as_posix()
        if "__pycache__" in rel or rel.split("/")[0] in CROSS_LAYER:
            continue
        out.append(rel)
    return out


def covers(test: str, module: str) -> bool:
    test_dir, name = test.rsplit("/", 1) if "/" in test else ("", test)
    stem = name.removeprefix("test_").removesuffix(".py")
    if test_dir and not module.startswith(test_dir + "/"):
        return False
    key = module[len(test_dir) + 1 if test_dir else 0:].removesuffix(".py").rstrip("/").replace("/", "_")
    return bool(test_dir) and (stem == key or stem.startswith(key + "_"))


def current() -> dict[str, list[str]]:
    mods, tests = modules(), test_files()
    covered = {m for m in mods if any(covers(t, m) for t in tests)}
    return {
        "untested_modules": sorted(set(mods) - covered),
        "orphan_tests": sorted(t for t in tests if not any(covers(t, m) for m in mods + packages())),
    }


def _exists(entry: str, key: str) -> bool:
    if key == "orphan_tests":
        return (TEST / entry).exists()
    prefix, _, rest = entry.partition("/")
    return (SOURCES["cli"] / rest).exists() if prefix == "cli" else (SOURCES[""] / entry).exists()


def test_covers_rule():
    assert covers("viz/test_prepare_region.py", "viz/prepare/region.py")
    assert covers("qc/test_fill_eaf.py", "qc/fill.py")
    assert covers("algorithm/core/test_power.py", "algorithm/core/power.py")
    assert covers("cli/test_v5.py", "cli/v5.py")
    assert covers("schema/test_status_golden.py", "schema/status/")
    assert covers("extension/test_ldsc_regressions.py", "extension/ldsc/")
    assert not covers("qc/test_filler.py", "qc/fill.py")
    assert not covers("ops/test_fill.py", "qc/fill.py")
    assert not covers("test_fill.py", "qc/fill.py")  # top-level test files map to nothing


def test_module_map_only_shrinks():
    base = json.loads(BASELINE.read_text())
    now = current()
    problems = []
    for key, what in (("untested_modules", "module without a test file"),
                      ("orphan_tests", "test file without a module")):
        new = sorted(set(now[key]) - set(base[key]))
        # an entry whose file is gone is left for the next --write (a clean checkout lacks
        # other work in progress); an entry whose file exists and is now mapped must go
        stale = sorted(x for x in set(base[key]) - set(now[key]) if _exists(x, key))
        problems += [f"new {what}: {x}" for x in new]
        problems += [f"fixed, remove from {BASELINE.name} ({key}): {x}" for x in stale]
    assert not problems, "\n".join(problems)


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        BASELINE.write_text(json.dumps(current(), indent=1) + "\n")
        print(f"wrote {BASELINE.relative_to(ROOT)}")
    else:
        print(json.dumps({k: len(v) for k, v in current().items()}))
