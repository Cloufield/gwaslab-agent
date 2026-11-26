"""Structure rules of ARCHITECTURE.md §3 Ownership, checked against a shrinking baseline.

``gwaslab-agent dev structure --check`` fails on a new violation, on a baseline entry that grew, and on
a baseline entry that no longer applies (so the baseline is rewritten as debt is paid);
``--write-baseline`` rewrites ``test/structure_baseline.json`` and refuses while a violation is
new or grew (the baseline only shrinks). The rules cover ``gwaslab`` and
``gwaslab_agent_cli`` and exclude vendored ``gwaslab/extension``.
"""
from __future__ import annotations

import ast
import json
from pathlib import Path
from typing import Any

MAX_FUNCTION_LINES = 120
MAX_MODULE_LINES = 1000
BASELINE = Path("test/structure_baseline.json")
SKIP = ("gwaslab_agent.extension",)
# Loaded by name through a registry, not by import (§3 L3 viz layers).
REGISTERED = ("gwaslab_agent.viz.layers.",)
ALLOWED_NAMES = {"main"}  # entry-point convention
ENTRY = {"gwaslab_agent", "gwaslab_agent.__main__", "gwaslab_agent_cli", "gwaslab_agent_cli.main"}


def _skipped(module: str) -> bool:
    return module.partition(".")[0] not in {"gwaslab_agent", "gwaslab_agent_cli"} or any(
        module == s or module.startswith(s + ".") for s in SKIP
    )


def _body(node: ast.AST) -> str:
    """Definition without its name, docstring and positions, to spot copies under one name."""
    body = list(node.body)
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant):
        body = body[1:]
    return ast.dump(ast.Module(body=body, type_ignores=[]))


def _functions(tree: ast.AST, prefix: str = "") -> list[tuple[str, ast.AST]]:
    """(qualified name, node) of every function and method, nested ones included."""
    found = []
    for node in ast.iter_child_nodes(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            name = f"{prefix}{node.name}"
            found.append((name, node))
            found += _functions(node, name + ".")
        elif isinstance(node, ast.ClassDef):
            found += _functions(node, f"{prefix}{node.name}.")
    return found


def measure(src: Path, repo: Path) -> dict[str, Any]:
    """Current violations: duplicates, dead modules, long functions, long modules."""
    from gwaslab_agent_cli.architecture import architecture_data
    from gwaslab_agent_cli.module_tree import source_modules

    data = architecture_data(src, repo, {})
    files = source_modules(src)
    imported = {b for _, b in data["module_imports"]}
    with_ops = {m["name"] for m in data["modules"] if m["ops"]}

    defs: dict[str, list[tuple[str, str]]] = {}
    long_functions: dict[str, int] = {}
    long_modules: dict[str, int] = {}
    dead: list[str] = []
    for module, path in sorted(files.items()):
        if _skipped(module):
            continue
        text = path.read_text(encoding="utf-8")
        tree = ast.parse(text)
        lines = text.count("\n")
        if lines > MAX_MODULE_LINES:
            long_modules[module] = lines
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                defs.setdefault(node.name, []).append((module, _body(node)))
        for qual, node in _functions(tree):
            n = node.end_lineno - node.lineno + 1
            if n > MAX_FUNCTION_LINES:
                long_functions[f"{module}:{qual}"] = n
        is_package = path.name == "__init__.py"
        if (not is_package and module not in imported and module not in with_ops and module not in ENTRY
                and not module.startswith(REGISTERED)):
            dead.append(module)

    duplicates = {}
    for name, where in defs.items():
        if len(where) < 2 or name in ALLOWED_NAMES:
            continue
        # the api/ facade wrapping its implementation is the one allowed pair (rule 1)
        if len(where) == 2 and sum(m.startswith("gwaslab_agent.api.") for m, _ in where) == 1:
            continue
        # a private helper is module-local: two of them clash only when they are copies
        if name.startswith("_") and len({b for _, b in where}) == len(where):
            continue
        duplicates[name] = sorted(m for m, _ in where)
    return {"duplicates": dict(sorted(duplicates.items())), "dead": dead,
            "long_functions": dict(sorted(long_functions.items())),
            "long_modules": dict(sorted(long_modules.items()))}


def compare(current: dict[str, Any], baseline: dict[str, Any]) -> list[str]:
    """Problems of ``current`` against ``baseline``: new or grown violations, and stale entries."""
    problems = []
    cur, base = current["duplicates"], baseline.get("duplicates", {})
    for name, mods in cur.items():
        if name not in base:
            problems.append(f"new duplicate: {name} in {', '.join(mods)} (§3 Ownership rule 1)")
        elif set(mods) - set(base[name]):
            problems.append(f"duplicate grew: {name} now also in {', '.join(sorted(set(mods) - set(base[name])))}")
    problems += [f"baseline stale: duplicate {name} is fixed or shrank; rewrite the baseline"
                 for name in base if name not in cur or set(cur[name]) < set(base[name])]

    problems += [f"new dead module: {m} (imported by nothing, no ops; §3 Ownership rule 6)"
                 for m in current["dead"] if m not in baseline.get("dead", [])]
    problems += [f"baseline stale: {m} is no longer dead or gone; rewrite the baseline"
                 for m in baseline.get("dead", []) if m not in current["dead"]]

    for key, limit in (("long_functions", MAX_FUNCTION_LINES), ("long_modules", MAX_MODULE_LINES)):
        cur, base = current[key], baseline.get(key, {})
        kind = key.split("_")[1][:-1]
        for name, n in cur.items():
            if name not in base:
                problems.append(f"new long {kind}: {name} has {n} lines (limit {limit}; §3 Ownership rule 7)")
            elif n > base[name]:
                problems.append(f"long {kind} grew: {name} {base[name]} → {n} lines")
        problems += [f"baseline stale: {name} is at most {limit} lines or gone; rewrite the baseline"
                     for name in base if name not in cur]
    return problems


def _summary(current: dict[str, Any]) -> dict[str, int]:
    return {k: len(v) for k, v in current.items()}


def _source_dir(root: Path) -> Path:
    """``src`` of the checkout at ``root``; the imported packages' parent when ``root`` has none."""
    local = root / "src"
    return local if (local / "gwaslab_agent").is_dir() else Path(__file__).resolve().parents[1]


def cmd_structure(check: bool, write: bool, root: Path) -> dict[str, Any]:
    """``gwaslab-agent dev structure [--check | --write-baseline]`` on the checkout at ``root``."""
    from gwaslab_agent_cli.build_parser import CliUsageError

    src = _source_dir(root)
    current = measure(src, src.parent)
    path = root / BASELINE
    baseline = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    problems = compare(current, baseline)
    blocking = [p for p in problems if not p.startswith("baseline stale")]
    if write:
        if blocking and path.exists():
            raise CliUsageError("the structure baseline only shrinks; fix these first:\n  " + "\n  ".join(blocking))
        path.write_text(json.dumps(current, indent=1) + "\n", encoding="utf-8")
        return {"op": "dev.structure", "status": "ok", "outputs": {"out": str(path)},
                "value": _summary(current), "warnings": []}
    if check and problems:
        raise CliUsageError("structure rules broken:\n  " + "\n  ".join(problems),
                            hint_command=None if blocking else "gwaslab-agent dev structure --write-baseline")
    return {"op": "dev.structure", "status": "ok", "outputs": {}, "value": _summary(current), "warnings": problems}
