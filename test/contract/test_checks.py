"""Blocking static checks (ARCHITECTURE.md §6, step 12): layer contracts, ruff rule set, op manifest.

Quick tier: each check is one subprocess of a few seconds.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
BIN = Path(sys.executable).parent
ENV = {**os.environ, "PYTHONPATH": str(REPO / "src")}
RUFF_RULES = "B006,B008,E722,BLE001,T201,TID251,TID252,F403,F821,F401"


def _tool(name: str) -> str:
    path = BIN / name
    if path.exists():
        return str(path)
    found = shutil.which(name)
    if found is None:
        pytest.skip(f"{name} not installed")
    return found


def _run(cmd: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, check=False, capture_output=True, text=True, env=ENV, cwd=REPO, timeout=300)


def test_import_contracts_kept():
    proc = _run([_tool("lint-imports"), "--no-cache"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]


def test_ruff_rule_set_clean():
    proc = _run([_tool("ruff"), "check", "src/gwaslab", "src/gwaslab_cli", "--select", RUFF_RULES,
                 "--output-format", "concise"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]


@pytest.mark.parametrize("target", ["manifest", "docs", "skill-ref"])
def test_generated_files_in_sync(target):
    """``ops_manifest.json``, ``docs/reference/*.md`` and the skill references match the source.

    ``docs`` also checks the task guides against the template (``gwaslab_cli.guides``).
    """
    proc = _run([sys.executable, "-m", "gwaslab_cli.main", "dev", target, "--check"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]
    lines = proc.stdout.strip().splitlines()
    assert len(lines) == 1, proc.stdout[-4000:] + proc.stderr[-2000:]
    result = json.loads(lines[0])
    assert result["status"] == "ok", result
    if target == "manifest":  # rule violations (§4.1/§5.8, op topics) are blocking too
        assert result["value"]["issues"] == 0, result["warnings"]


def test_structure_rules_kept():
    """ARCHITECTURE.md §3 Ownership: no new duplicate, dead module or over-long code; the baseline only shrinks."""
    proc = _run([sys.executable, "-m", "gwaslab_cli.main", "dev", "structure", "--check"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]


def test_structure_compare():
    from gwaslab_cli.structure import compare

    base = {"duplicates": {"f": ["a", "b"]}, "dead": ["m"], "long_functions": {"x:g": 200}, "long_modules": {}}
    same = {"duplicates": {"f": ["a", "b"]}, "dead": ["m"], "long_functions": {"x:g": 150}, "long_modules": {}}
    assert compare(same, base) == []  # shrinking but still over the limit is fine
    worse = {"duplicates": {"f": ["a", "b", "c"], "h": ["a", "b"]}, "dead": ["m", "n"],
             "long_functions": {"x:g": 201, "y:k": 130}, "long_modules": {"z": 900}}
    found = " | ".join(compare(worse, base))
    for text in ("duplicate grew: f", "new duplicate: h", "new dead module: n", "long function grew: x:g",
                 "new long function: y:k", "new long module: z"):
        assert text in found
    fixed = {"duplicates": {}, "dead": [], "long_functions": {}, "long_modules": {}}
    assert len(compare(fixed, base)) == 3 and all(p.startswith("baseline stale") for p in compare(fixed, base))


def test_logging_rules_kept():
    """§5.4: the log reaches its sink through ``Log``; nobody redirects stdout to move it."""
    offenders = [str(p.relative_to(REPO)) for top in ("src/gwaslab", "src/gwaslab_cli")
                 for p in (REPO / top).rglob("*.py") if "redirect_stdout" in p.read_text(encoding="utf-8")]
    assert offenders == []



def test_contract_checks_only_in_op():
    """§5.4: columns and arguments are checked once, by ``@op``; no in-function skip helpers remain."""
    gone = re.compile(r"\b(_has_columns|check_col|check_arg|start_cols|must_kwargs)\b")
    offenders = [str(p.relative_to(REPO)) for top in ("src/gwaslab", "src/gwaslab_cli")
                 for p in (REPO / top).rglob("*.py") if gone.search(p.read_text(encoding="utf-8"))]
    assert offenders == []

#: The only callers of the STATUS invariant: the load/IO boundaries, the Sumstats setters,
#: casting (its merge builds a new table), and the multi-study GSF loader.
_INVARIANT_CALLERS = {"gwaslab/schema/status/boundary.py", "gwaslab/io/sumstats/load.py", "gwaslab/sumstats/sumstats.py",
                      "gwaslab/sumstats/pickle.py", "gwaslab/harmonize/casting.py",
                      "gwaslab/sumstats/multi.py"}


def test_schema_invariants_only_at_boundaries():
    """§5.4: ``ensure_status_int`` runs at load/IO and on ``Sumstats.data`` assignment, not inside steps."""
    offenders = [str(p.relative_to(REPO / "src")) for p in (REPO / "src/gwaslab").rglob("*.py")
                 if "ensure_status_int(" in p.read_text(encoding="utf-8")
                 and str(p.relative_to(REPO / "src")) not in _INVARIANT_CALLERS]
    assert offenders == []



#: Below L4, only these may take ``verbose``: the Log itself, the op wrapper, the vendored
#: MultiSuSiE port (its own console output), and the pipeline runner (a top-level entry).
_VERBOSE_ALLOWED = ("gwaslab/common/log.py", "gwaslab/common/registry.py", "gwaslab/extension/multisusie/",
                    "gwaslab/pipeline/")


def test_no_verbose_below_l4():
    """§5.3/§5.4: verbosity is a property of the ``Log``; functions below L4 take no ``verbose``."""
    import ast

    offenders = []
    for p in (REPO / "src/gwaslab").rglob("*.py"):
        rel = str(p.relative_to(REPO / "src"))
        if rel.split("/")[1] in ("sumstats", "api") or rel.startswith(_VERBOSE_ALLOWED):
            continue
        for fn in ast.walk(ast.parse(p.read_text(encoding="utf-8"))):
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)) and \
                    "verbose" in [a.arg for a in fn.args.posonlyargs + fn.args.args + fn.args.kwonlyargs]:
                offenders.append(f"{rel}:{fn.lineno} {fn.name}")
    assert offenders == []

_LOG_RULES = [
    # (what, pattern, files allowed to match)
    ("start/finish lines are written only by Log.section",
     re.compile(r"[\"'](Start to |Finished )"), {"gwaslab/common/log.py"}),
    ("step records are written only by registry.record_step",
     re.compile(r"\[[\"']steps[\"']\]\s*(=|\.append|\.extend|\.insert)|setdefault\([\"']steps"),
     {"gwaslab/common/registry.py"}),
    ("log_text is read only by renderers (nothing parses the log)",
     re.compile(r"\blog_text\b"),
     {"gwaslab/common/log.py", "gwaslab/sumstats/report.py", "gwaslab/viz/report/report.py"}),
]


@pytest.mark.parametrize("what,pattern,allowed", _LOG_RULES, ids=[r[0] for r in _LOG_RULES])
def test_log_writers_kept(what, pattern, allowed):
    """§5.4: one writer each for start/finish lines and step records; the rendered log is not parsed."""
    offenders = []
    for top in ("src/gwaslab", "src/gwaslab_cli"):
        for p in (REPO / top).rglob("*.py"):
            rel = str(p.relative_to(REPO / "src"))
            if rel not in allowed and pattern.search(p.read_text(encoding="utf-8")):
                offenders.append(rel)
    assert offenders == [], what
