"""Build the documentation's test index without importing or running test files."""

from __future__ import annotations

import ast
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
import re
from typing import Any

CROSS_LAYER = {"contract", "compat", "perf"}
CROSS_LAYER_FILES = {
    "api/test_end_to_end_example.py",
    "api/test_end_to_end_sources.py",
    "api/test_non_human_workflow.py",
    "api/test_tutorial_v5.py",
}
COVERAGE_TARGETS = {
    "api/test_catalog.py": {"catalog.py", "cli/catalog_build.py"},
    "harmonize/test_dirty_harmonize_catalog.py": {"harmonize/", "harmonize/harmonize.py"},
    "harmonize/test_harmonization_workflow_decisions.py": {"harmonize/", "harmonize/harmonize.py"},
    "harmonize/test_liftover.py": {"algorithm/core/liftover.py"},
    "harmonize/test_lookup_progress.py": {"harmonize/lookup_table.py"},
    "io/test_genotype_calls.py": {"io/bgen.py"},
    "ops/test_signals_annotation.py": {"algorithm/core/gene_intervals.py"},
    "phenotype/test_median_center.py": {"ops/phenotype.py"},
    "phenotype/test_study.py": {"ops/visits.py"},
    "qc/test_dirty_qc_catalog.py": {"qc/", "qc/pipeline.py"},
    "qc/test_qc_invariants.py": {"qc/", "qc/pipeline.py"},
    "qc/test_qc_workflow_decisions.py": {"qc/"},
}
VENDORED = ("extension/gwas_sumstats_tools/", "extension/ldsc/", "extension/mrmega/")
DEPENDENCIES = {"tool", "extra", "reference"}
TAGS = {"network", "slow", "perf", "snapshot", "manual_io"}
WORKFLOWS = {
    "QCDecisionTree": ("QC", "qc-"),
    "HarmonizationDecisionTree": ("Harmonization", "harm-"),
}


class _BranchLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids: Counter[str] = Counter()
        self.links: list[dict[str, str | None]] = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if anchor := attrs.get("id"):
            self.ids[anchor] += 1
        if "data-test-branch" in attrs:
            if tag != "a":
                raise ValueError(f"line {self.getpos()[0]}: a workflow test branch must be a link")
            self.links.append(attrs)


def _workflow_branches(root: Path) -> dict[str, dict[str, str]]:
    branches = {}
    for page, (workflow, prefix) in WORKFLOWS.items():
        path = root / "docs" / f"{page}.md"
        if not path.exists():
            continue
        parser = _BranchLinks()
        try:
            parser.feed(path.read_text(encoding="utf-8"))
        except ValueError as exc:
            raise ValueError(f"docs/{page}.md: {exc}") from None
        for link in parser.links:
            branch = link.get("id") or ""
            label = link.get("data-test-branch")
            if (not re.fullmatch(prefix + r"[a-z0-9]+(?:-[a-z0-9]+)*", branch) or not label
                    or link.get("href") != f"tests/index.md?branch={branch}"):
                raise ValueError(f"{path.name}: invalid workflow test link {branch!r}")
            if parser.ids[branch] != 1 or branch in branches:
                raise ValueError(f"{path.name}: duplicate workflow test branch {branch!r}")
            branches[branch] = {"workflow": workflow, "label": label, "page": page}
    return branches


def source_roots(root: Path) -> dict[str, Path]:
    return {"": root / "src/gwaslab_agent", "cli": root / "src/gwaslab_agent_cli"}


def source_targets(root: Path) -> tuple[list[str], list[str]]:
    """Return the module and package targets used by the module-map contract."""
    modules, packages = [], []
    for prefix, base in source_roots(root).items():
        scope = f"{prefix}/" if prefix else ""
        for path in sorted(base.rglob("*.py")):
            rel = path.relative_to(base).as_posix()
            if "__pycache__" in path.parts:
                continue
            if path.name == "__init__.py" and path.parent != base:
                package = path.parent.relative_to(base).as_posix() + "/"
                if package in VENDORED or not package.startswith(VENDORED):
                    packages.append(scope + package)
            elif not path.name.startswith("_") and not rel.startswith(VENDORED):
                modules.append(scope + rel)
    return modules, packages


def test_paths(root: Path) -> list[Path]:
    return sorted(path for path in (root / "test").rglob("*.py")
                  if "__pycache__" not in path.parts
                  and (path.name.startswith("test_") or path.name.endswith("_test.py")))


def covers(test: str, module: str) -> bool:
    if module in COVERAGE_TARGETS.get(test, ()):
        return True
    test_dir, name = test.rsplit("/", 1) if "/" in test else ("", test)
    stem = name.removeprefix("test_").removesuffix(".py")
    if test_dir and not module.startswith(test_dir + "/"):
        return False
    key = module[len(test_dir) + 1 if test_dir else 0:].removesuffix(".py").rstrip("/").replace("/", "_")
    return bool(test_dir) and (stem == key or stem.startswith(key + "_"))


def _marks(nodes: list[ast.expr]) -> list[tuple[str, list[str]]]:
    marks = []
    for node in nodes:
        target = node.func if isinstance(node, ast.Call) else node
        if not (isinstance(target, ast.Attribute) and isinstance(target.value, ast.Attribute)
                and target.value.attr == "mark"):
            continue
        if target.attr == "docs_case" and (
            not isinstance(node, ast.Call) or node.keywords
            or any(not isinstance(arg, ast.Constant) or not isinstance(arg.value, str) for arg in node.args)
        ):
            raise ValueError(f"{node.lineno}: docs_case requires a literal module name and optional literal branch IDs")
        args = [arg.value for arg in node.args if isinstance(arg, ast.Constant) and isinstance(arg.value, str)] \
            if isinstance(node, ast.Call) else []
        marks.append((target.attr, args))
    return marks


def _file_marks(tree: ast.Module) -> list[tuple[str, list[str]]]:
    marks = []
    for node in tree.body:
        targets = node.targets if isinstance(node, ast.Assign) else [node.target] if isinstance(node, ast.AnnAssign) else []
        if any(isinstance(target, ast.Name) and target.id == "pytestmark" for target in targets) and node.value:
            marks.extend(_marks(node.value.elts if isinstance(node.value, (ast.List, ast.Tuple)) else [node.value]))
    return marks


def _definitions(body: list[ast.stmt], inherited: list, prefix: str = ""):
    for node in body:
        if isinstance(node, ast.ClassDef) and (
            node.name.startswith("Test") or any(
                (isinstance(base, ast.Name) and base.id == "TestCase")
                or (isinstance(base, ast.Attribute) and base.attr == "TestCase") for base in node.bases
            )
        ):
            yield from _definitions(node.body, inherited + _marks(node.decorator_list), f"{prefix}{node.name}::")
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name.startswith("test_"):
            yield prefix + node.name, node, inherited + _marks(node.decorator_list)


def _read_tests(path: Path, root: Path, known: dict[str, str]):
    source = path.read_text(encoding="utf-8")
    if "docs_case" not in source:
        return
    rel = path.relative_to(root).as_posix()
    parsed = ast.parse(source, filename=rel)
    try:
        definitions = list(_definitions(parsed.body, _file_marks(parsed)))
    except ValueError as exc:  # a malformed docs_case mark: "<lineno>: <problem>"
        raise ValueError(f"{rel}:{exc}") from None
    for name, node, marks in definitions:
        curated = [args for mark, args in marks if mark == "docs_case"]
        if not curated:
            continue
        tags = sorted({mark for mark, _ in marks if mark in TAGS})
        dependencies = sorted({f"{mark}: {arg}" for mark, args in marks if mark in DEPENDENCIES for arg in args})
        if {"network", "perf", "snapshot", "manual_io"} & set(tags):
            raise ValueError(f"{rel}:{node.lineno}: docs_case must run offline in the automatic suite")
        if len(curated) != 1 or not curated[0] or curated[0][0] not in known:
            raise ValueError(f"{rel}:{node.lineno}: docs_case must name one existing module")
        module, *branches = curated[0]
        if len(branches) != len(set(branches)):
            raise ValueError(f"{rel}:{node.lineno}: duplicate branch on docs_case")
        doc = ast.get_docstring(node) or ""
        yield {
            "id": f"{rel}::{name}", "file": rel, "name": name, "line": node.lineno,
            "module": module, "summary": doc.splitlines()[0] if doc else "", "branches": branches,
            "tags": tags, "dependencies": dependencies,
            "parametrized": any(mark == "parametrize" for mark, _ in marks),
        }


def test_catalog_data(root: Path, architecture: dict[str, Any]) -> dict[str, Any]:
    named = {item["name"]: item["package"] for item in architecture["modules"]}
    tests = [case for path in test_paths(root) for case in _read_tests(path, root, named)]
    branches = _workflow_branches(root)
    covered = set()
    for case in tests:
        for branch in case["branches"]:
            if branch not in branches:
                raise ValueError(f"{case['file']}:{case['line']}: {case['name']}: "
                                 f"unknown workflow test branch {branch!r}")
            covered.add(branch)
    if missing := sorted(branches.keys() - covered):
        raise ValueError(f"Workflow branches without a docs_case: {', '.join(missing)}")
    published = sorted({case["module"] for case in tests})
    return {"schema": 1, "modules": {name: named[name] for name in published},
            "branches": branches, "tests": tests}
