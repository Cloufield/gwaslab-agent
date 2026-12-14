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
    proc = _run([_tool("ruff"), "check", "src/gwaslab_agent", "src/gwaslab_agent_cli", "--select", RUFF_RULES,
                 "--output-format", "concise"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]


@pytest.mark.parametrize("target", ["manifest", "docs", "skill-ref"])
def test_generated_files_in_sync(target):
    """``ops_manifest.json``, ``docs/reference/*.md`` and the skill references match the source.

    ``docs`` also checks the task guides against the template (``gwaslab_agent_cli.guides``).
    """
    proc = _run([sys.executable, "-m", "gwaslab_agent_cli.main", "dev", target, "--check"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]
    lines = proc.stdout.strip().splitlines()
    assert len(lines) == 1, proc.stdout[-4000:] + proc.stderr[-2000:]
    result = json.loads(lines[0])
    assert result["status"] == "ok", result
    if target == "manifest":  # rule violations (§4.1/§5.8, op topics) are blocking too
        assert result["value"]["issues"] == 0, result["warnings"]


def test_structure_rules_kept():
    """ARCHITECTURE.md §3 Ownership: no new duplicate, dead module or over-long code; the baseline only shrinks."""
    proc = _run([sys.executable, "-m", "gwaslab_agent_cli.main", "dev", "structure", "--check"])
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-2000:]


def test_structure_compare():
    from gwaslab_agent_cli.structure import compare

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
    offenders = [str(p.relative_to(REPO)) for top in ("src/gwaslab_agent", "src/gwaslab_agent_cli")
                 for p in (REPO / top).rglob("*.py") if "redirect_stdout" in p.read_text(encoding="utf-8")]
    assert offenders == []



def test_contract_checks_only_in_op():
    """§5.4: columns and arguments are checked once, by ``@op``; no in-function skip helpers remain."""
    gone = re.compile(r"\b(_has_columns|check_col|check_arg|start_cols|must_kwargs)\b")
    offenders = [str(p.relative_to(REPO)) for top in ("src/gwaslab_agent", "src/gwaslab_agent_cli")
                 for p in (REPO / top).rglob("*.py") if gone.search(p.read_text(encoding="utf-8"))]
    assert offenders == []

#: The only callers of the STATUS invariant: the load/IO boundaries, the Sumstats setters,
#: casting (its merge builds a new table), and the multi-study GSF loader.
_INVARIANT_CALLERS = {"gwaslab_agent/schema/status/boundary.py", "gwaslab_agent/io/sumstats/load.py", "gwaslab_agent/sumstats/sumstats.py",
                      "gwaslab_agent/sumstats/pickle.py", "gwaslab_agent/harmonize/casting.py",
                      "gwaslab_agent/sumstats/multi.py"}


def test_schema_invariants_only_at_boundaries():
    """§5.4: ``ensure_status_int`` runs at load/IO and on ``Sumstats.data`` assignment, not inside steps."""
    offenders = [str(p.relative_to(REPO / "src")) for p in (REPO / "src/gwaslab_agent").rglob("*.py")
                 if "ensure_status_int(" in p.read_text(encoding="utf-8")
                 and str(p.relative_to(REPO / "src")) not in _INVARIANT_CALLERS]
    assert offenders == []



#: Below L4, only these may take ``verbose``: the Log itself, the op wrapper, the vendored
#: MultiSuSiE port (its own console output), and the pipeline runner (a top-level entry).
_VERBOSE_ALLOWED = ("gwaslab_agent/common/log.py", "gwaslab_agent/common/registry.py", "gwaslab_agent/extension/multisusie/",
                    "gwaslab_agent/pipeline/")


def test_no_verbose_below_l4():
    """§5.3/§5.4: verbosity is a property of the ``Log``; functions below L4 take no ``verbose``."""
    import ast

    offenders = []
    for p in (REPO / "src/gwaslab_agent").rglob("*.py"):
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
     re.compile(r"[\"'](Start to |Finished )"), {"gwaslab_agent/common/log.py"}),
    ("step records are written only by registry.record_step",
     re.compile(r"\[[\"']steps[\"']\]\s*(=|\.append|\.extend|\.insert)|setdefault\([\"']steps"),
     {"gwaslab_agent/common/registry.py"}),
    ("log_text is read only by renderers (nothing parses the log)",
     re.compile(r"\blog_text\b"),
     {"gwaslab_agent/common/log.py", "gwaslab_agent/sumstats/report.py", "gwaslab_agent/viz/report/report.py"}),
]


@pytest.mark.parametrize("what,pattern,allowed", _LOG_RULES, ids=[r[0] for r in _LOG_RULES])
def test_log_writers_kept(what, pattern, allowed):
    """§5.4: one writer each for start/finish lines and step records; the rendered log is not parsed."""
    offenders = []
    for top in ("src/gwaslab_agent", "src/gwaslab_agent_cli"):
        for p in (REPO / top).rglob("*.py"):
            rel = str(p.relative_to(REPO / "src"))
            if rel not in allowed and pattern.search(p.read_text(encoding="utf-8")):
                offenders.append(rel)
    assert offenders == [], what


# --------------------------------------------------------------------------- `gwaslab-agent dev` on a copy

_COPIED = {".md", ".py", ".json", ".yaml", ".yml", ".toml", ".txt", ".css", ".js", ".html"}


def _copy_checkout(dest: Path, *dirs: str) -> Path:
    """Text files of the working tree under ``dirs`` (tracked or new, not ignored) copied to ``dest``."""
    listed = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", *dirs],
                            cwd=REPO, capture_output=True, text=True, check=True).stdout.split("\0")
    for rel in filter(None, listed):
        source = REPO / rel
        if source.suffix in _COPIED and source.is_file():
            (dest / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, dest / rel)
    return dest


def _dev(*args: str) -> tuple[int, str]:
    proc = _run([sys.executable, "-m", "gwaslab_agent_cli.main", "dev", *args])
    lines = proc.stdout.strip().splitlines()
    return proc.returncode, json.loads(lines[-1])["error"]["message"] if proc.returncode else ""


@pytest.mark.parametrize(("target", "rel"), [
    ("manifest", "src/gwaslab_agent/data/ops_manifest.json"),
    ("docs", "docs/reference/qc.md"),
    ("skill-ref", "plugins/gwaslab-agent/skills/gwaslab/references/ops.md"),
])
def test_generator_check_reads_root_and_exits_2_on_drift(tmp_path, target, rel):
    """``--check --root DIR`` compares the files under DIR; a hand edit there is drift (exit 2)."""
    root = _copy_checkout(tmp_path, "src", "docs", "docs_build", "plugins", "test", "examples")
    (root / rel).write_text((root / rel).read_text(encoding="utf-8") + "drift\n", encoding="utf-8")
    code, message = _dev(target, "--check", "--root", str(root))
    assert code == 2 and Path(rel).name in message and "out of date" in message, message
    assert "drift" not in (REPO / rel).read_text(encoding="utf-8")[-10:]


def test_structure_baseline_only_shrinks(tmp_path):
    """``--root`` measures DIR/src; ``--write-baseline`` refuses a new violation and keeps the baseline."""
    root = _copy_checkout(tmp_path, "src/gwaslab_agent_cli", "src/gwaslab_agent/__init__.py", "test/structure_baseline.json")
    (root / "docs").mkdir()
    (root / "src/gwaslab_agent/data").mkdir(parents=True)
    baseline = (root / "test/structure_baseline.json").read_text(encoding="utf-8")
    body = "".join(f"    x{i} = {i}\n" for i in range(130))
    (root / "src/gwaslab_agent_cli/main.py").write_text(
        (root / "src/gwaslab_agent_cli/main.py").read_text(encoding="utf-8") + f"\n\ndef grown():\n{body}    return x0\n",
        encoding="utf-8")
    code, message = _dev("structure", "--write-baseline", "--root", str(root))
    assert code == 2 and "only shrinks" in message and "new long function: gwaslab_agent_cli.main:grown" in message
    assert (root / "test/structure_baseline.json").read_text(encoding="utf-8") == baseline


def test_manifest_rule_violations_fail_the_check(monkeypatch):
    """A §4.1/§5.8 violation fails ``dev manifest --check`` (and so ``dev check``), not only warns."""
    from gwaslab_agent.common import registry
    from gwaslab_agent_cli import dev
    from gwaslab_agent_cli.build_parser import CliUsageError

    monkeypatch.setattr(registry, "check_manifest", lambda manifest, **kw: ["qc.x: parameter p is undocumented"])
    with pytest.raises(CliUsageError, match=r"1 op rule violation\(s\):\n  qc.x: parameter p is undocumented"):
        dev.cmd_manifest(True, REPO)


def test_dev_check_reports_test_catalog_errors_at_docs(monkeypatch):
    from gwaslab_agent_cli import dev
    from gwaslab_agent_cli.build_parser import CliUsageError

    def bad_catalog(root):
        raise ValueError("test/cli/test_x.py:7: docs_case must name one existing module")

    monkeypatch.setattr(dev, "cmd_manifest", lambda check, root: {"warnings": []})
    monkeypatch.setattr(dev, "render_docs", bad_catalog)
    with pytest.raises(CliUsageError, match=r"stopped at docs: invalid test catalog: test/cli/test_x.py:7: docs_case"):
        dev.cmd_check(REPO)


def test_every_signature_parameter_is_an_op_parameter():
    """Only the object and its parts (self, log, the table, a meta mapping) stay out of the manifest."""
    import inspect

    from gwaslab_agent.common.registry import IMPLEMENTATION_ONLY, OP_ATTR, implementation_only, iter_ops
    from gwaslab_agent_cli.dev import _owners

    manifest = json.loads((REPO / "src/gwaslab_agent/data/ops_manifest.json").read_text(encoding="utf-8"))
    params = {o["qualname"]: {p["name"] for p in o["params"]} for o in manifest["ops"]}
    left_out = set()
    for qualname, fn in iter_ops(_owners()):
        for target in (fn, getattr(fn, OP_ATTR).params_from):
            for name, p in inspect.signature(inspect.unwrap(target)).parameters.items() if target else ():
                if p.kind in (p.VAR_KEYWORD, p.VAR_POSITIONAL) or name in params[qualname]:
                    continue
                assert implementation_only(name, p) and name in IMPLEMENTATION_ONLY, f"{qualname}: {name}"
                left_out.add(name)
    assert left_out <= {"self", "log"} | (IMPLEMENTATION_ONLY - {"meta"})
    forest = {p["name"]: p for o in manifest["ops"] if o["id"] == "viz.plot_forest" for p in o["params"]}
    assert (forest["meta"]["flag"], forest["meta"]["type"], forest["meta"]["default"]) == ("--meta", "bool", True)


def test_needs_hint_uses_the_task_command():
    import pandas as pd

    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.registry import check_needs

    class Table:
        data = pd.DataFrame({"CHR": [1]})

    with pytest.raises(InputError) as e:
        check_needs(Table(), ["N_EFF"], op_name="x.y")
    assert (e.value.hint_op, e.value.hint_command) == ("ops.get_ess", "gwaslab-agent stats get-ess --in IN.gsf --out IN.gsf")


def test_needs_alternatives_and_per_study_columns():
    import pandas as pd

    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.registry import check_needs, needs_columns, op

    class Table:
        data = pd.DataFrame({"CHR": [1], "P": [0.1]})

    check_needs(Table(), ["CHR", "MLOG10P|P"], op_name="x.y")  # one alternative is enough
    with pytest.raises(InputError, match="needs column\\(s\\) MLOG10P or Z"):
        check_needs(Table(), ["MLOG10P|Z"], op_name="x.y")

    class Multi:  # two studies; study 2 has no N
        data = pd.DataFrame({"CHR": [1], "BETA_1": [0.1], "BETA_2": [0.2], "N_1": [10]})
        n, suffixes = 2, ["_1", "_2"]

    check_needs(Multi(), ["CHR", "BETA_*"], op_name="x.y")
    with pytest.raises(InputError, match=r"x.y needs column\(s\) N_2$"):
        check_needs(Multi(), ["BETA_*", "N_*"], op_name="x.y")
    assert needs_columns(["CHR", "MLOG10P|P", "BETA_*"]) == ["CHR", "MLOG10P", "P", "BETA"]
    with pytest.raises(ValueError, match="only valid with input='multi'"):
        op(group="ops", input="sumstats", output="table", needs=["BETA_*"])


def test_conditional_network_use_is_declared():
    manifest = json.loads((REPO / "src/gwaslab_agent/data/ops_manifest.json").read_text(encoding="utf-8"))
    declared = {o["id"] for o in manifest["ops"] if "network:optional" in o["requires"]}
    # Gene labels (anno=True / anno="GENENAME") download the Ensembl or RefSeq GTF on first use.
    gene_labels = {"ops.annotate_genes", "ops.get_lead", "ops.get_lead_multi", "ops.get_top",
                   "viz.plot_compare_effect", "viz.plot_manhattan", "viz.plot_miami", "viz.plot_mqq",
                   "viz.plot_phenogram", "viz.plot_stacked", "viz.plot_trumpet"}
    assert declared == {"analysis.get_novel", "harmonize.liftover", "viz.plot_region"} | gene_labels
    pipelines = (REPO / "plugins/gwaslab-agent/skills/gwaslab/references/pipelines.md").read_text(encoding="utf-8")
    assert "`analysis.get_novel`: network access for some options" in pipelines


def test_skill_check_subcommands_and_task_links(tmp_path):
    from gwaslab_agent_cli import guides

    manifest = json.loads((REPO / "src/gwaslab_agent/data/ops_manifest.json").read_text(encoding="utf-8"))
    skill = tmp_path / guides.SKILLS / "x" / "SKILL.md"
    (skill.parent / "references" / "tasks").mkdir(parents=True)
    for name in ("a.md", "b.md"):
        (skill.parent / "references" / "tasks" / name).write_text("# T\n", encoding="utf-8")
    skill.write_text("Run `gwaslab-agent list topix`, `gwaslab-agent list topics` and `gwaslab-agent dev skill-reff`.\n\n"
                     "[A](references/tasks/a.md)\n", encoding="utf-8")
    problems = guides.check_skills(tmp_path, manifest)
    assert sorted(p.split(": ", 1)[1].split(" (")[0] for p in problems) == [
        "`gwaslab-agent dev skill-reff`: unknown subcommand skill-reff",
        "`gwaslab-agent list topix`: unknown subcommand topix",
        "task guide references/tasks/b.md is not linked from SKILL.md",
    ]


def test_needs_hint_fills_required_cols_and_drops_other_required():
    import pandas as pd

    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.registry import check_needs

    class Table:
        data = pd.DataFrame({"CHR": [1]})

    with pytest.raises(InputError) as e:
        check_needs(Table(), ["MLOG10P|P"], op_name="ops.get_lead")
    assert (e.value.hint_op, e.value.hint_command) == (
        "qc.fill_data", "gwaslab-agent qc fill-data --in IN.gsf --cols MLOG10P --out IN.gsf")
