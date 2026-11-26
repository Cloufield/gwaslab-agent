"""Task guides (docs/guides/): template checks, skill export, and their example scripts."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from gwaslab_agent_cli import guides

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads((ROOT / "src/gwaslab_agent/data/ops_manifest.json").read_text(encoding="utf-8"))
OPS = guides.ops_by_id(MANIFEST)


def test_guides_follow_the_template():
    assert guides.check_guides(ROOT / "docs", MANIFEST) == []


def test_template_layout_is_what_the_check_enforces(tmp_path):
    """A copy of docs_build/templates/guide.md passes once its placeholders name a real op."""
    text = (ROOT / "docs_build/templates/guide.md").read_text(encoding="utf-8")
    text = (text.replace("group.op_name", "ops.get_lead").replace("param_a param_b", "sig_level window_kb")
            .replace("gwaslab-agent group op-name --in s.gsf --out result.tsv", "gwaslab-agent ops get-lead --in s.gsf --out x.tsv"))
    page = tmp_path / "guides" / "plot" / "x.md"
    page.parent.mkdir(parents=True)
    page.write_text(text, encoding="utf-8")
    assert guides.check_guides(tmp_path, MANIFEST) == []


def test_check_reports_broken_guides(tmp_path):
    page = tmp_path / "guides" / "qc" / "bad.md"
    page.parent.mkdir(parents=True)
    page.write_text("---\ntitle: X\nsummary: Y\nops: [qc.nope]\nstage: plot\nskill: true\n---\n\n"
                    "# X\n\n## Quick start\n\n## When to use\n\n<!-- gl:options ops.get_lead nope -->\n\n"
                    "```bash\ngwaslab-agent ops get-lead --in s.gsf --windowsizekb 5\n```\n", encoding="utf-8")
    found = " | ".join(guides.check_guides(tmp_path, MANIFEST))
    for text in ("stage 'plot' but folder 'qc'", "unknown op qc.nope", "sections must be",
                 "has no parameter nope", "--windowsizekb"):
        assert text in found, found


def test_every_op_has_one_page():
    assert guides.check_owners(ROOT / "docs", MANIFEST) == []


def test_owner_check_reports_missing_double_and_unknown(tmp_path):
    page = tmp_path / "docs" / "guides" / "loci" / "x.md"
    page.parent.mkdir(parents=True)
    page.write_text("---\nops: [ops.get_lead]\n---\n", encoding="utf-8")
    (tmp_path / "docs_build").mkdir()
    (tmp_path / "docs_build" / "op_owners.yaml").write_text(
        "planned:\n  guides/loci/y.md: [ops.get_lead, ops.nope]\nreference_only:\n  qc.fix_id:\n",
        encoding="utf-8")
    found = " | ".join(guides.check_owners(tmp_path / "docs", MANIFEST))
    for text in ("ops.get_lead has 2 pages: guides/loci/x.md, guides/loci/y.md",
                 "ops.nope (guides/loci/y.md) is not an op", "qc.fix_id gives no reason",
                 "qc.basic_check has no page"):
        assert text in found, found


def test_audit_table_is_current():
    from gwaslab_agent_cli import audit

    text = (ROOT / audit.AUDIT).read_text(encoding="utf-8")
    owners = guides.op_owners(ROOT / "docs")[0]
    assert audit.render_audit(text, MANIFEST, owners) == text
    assert audit.check_cells(text) == []


def test_audit_table_keeps_cells_and_follows_the_manifest():
    from gwaslab_agent_cli import audit

    ops = [o for o in MANIFEST["ops"] if o["id"] in ("ops.get_lead", "qc.fix_id")]
    owners = {"ops.get_lead": ["guides/loci/lead-variants.md"], "qc.fix_id": ["guides/qc/fix-columns.md"]}
    first = audit.render_audit("", {"ops": ops}, owners)
    assert first.startswith(audit.DEFAULT_INTRO) and "## guides/qc/fix-columns.md" in first
    edited = first.replace("# Op audit", "# Op audit (edited)").replace(
        "| `ops.get_lead` | A | ⬜ |", "| `ops.get_lead` | A | ✅ |")
    edited = edited.replace("| `ops.get_lead` | A | ✅ | ⬜ | ⬜ | ⬜ | ⬜ | ⬜ |  |",
                            "| `ops.get_lead` | A | ✅ | ⬜ | ⬜ | ⬜ | ⬜ | ⬜ | N2 |")
    again = audit.render_audit(edited, {"ops": ops[:1]}, owners)  # qc.fix_id removed
    assert "(edited)" in again and "| `ops.get_lead` | A | ✅ | ⬜ | ⬜ | ⬜ | ⬜ | ⬜ | N2 |" in again
    assert "qc.fix_id" not in again and "## guides/qc/fix-columns.md" not in again
    assert audit.check_cells(again.replace("| A | ✅", "| D | done")) == [
        "docs_build/AUDIT.md: ops.get_lead tier 'D' not in A/B/C",
        "docs_build/AUDIT.md: ops.get_lead Contract 'done' not in ⬜ / ✅ / n.a."]


def test_step_log_check():
    anchors = [("-Found", False), ("-Skipped", True), ("-Identified", False)]
    assert guides.check_step_log(anchors, " -Found 3\n -Identified 1") == []
    assert guides.check_step_log(anchors, " -Identified 1\n -Found 3") == [
        "step `log: -Identified` not found before the expected place of the log"]
    assert guides.check_step_log(anchors, " -Found 3") == [
        "step `log: -Identified` not found in the expected place of the log"]


def _guides_with_steps():
    for guide in guides.load_guides(ROOT / "docs"):
        if guides.step_anchors(guide.body):
            marks = pytest.mark.extra("pgenlib") if guide.slug == "cojo" else ()
            yield pytest.param(guide, marks=marks, id=guide.slug)


@pytest.mark.parametrize("guide", list(_guides_with_steps()))
def test_how_it_works_matches_the_log(guide, tmp_path):
    """Every step of a guide's How it works prints its log line, in the documented order."""
    import importlib.util

    script = ROOT / "examples/guides" / f"{guide.slug.replace('-', '_')}.py"
    spec = importlib.util.spec_from_file_location(f"guide_{guide.slug}", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert hasattr(module, "steps_log"), f"{script.name} needs steps_log() for How it works"
    assert guides.check_step_log(guides.step_anchors(guide.body), module.steps_log(tmp_path)) == []


def test_new_directive_does_not_swallow_the_next_block():
    """A directive added by hand has no end marker yet; filling it must stop before the next one."""
    body = ("## How it works\n\n<!-- gl:flow ops.get_lead -->\n\n1. **Step.** Text. `log: -Found`\n\n"
            "## Key options\n\n<!-- gl:options ops.get_lead sig_level -->\nSTALE\n<!-- /gl -->\n")
    out = guides.render_directives(body, {"ops": ["ops.get_lead"]}, OPS, mode="site")
    assert "1. **Step.** Text." in out and "## Key options" in out and "STALE" not in out
    assert '<strong class="gl-diagram-title">Step</strong>' in out


def test_long_commands_are_wrapped_and_still_parse():
    cmd = "gwaslab-agent ops get-lead --in t2d.gsf --sig-level 1e-5 --window-kb 250 --anno --out leads.tsv.gz"
    wrapped = guides.wrap_command(cmd)
    assert wrapped.count("\\\n") == 1 and all(len(x) <= guides.CODE_WIDTH for x in wrapped.splitlines())
    body = "```bash\n" + wrapped + "\n```\n"
    assert guides._bash_commands(body) == [cmd]
    assert guides.check_command(cmd, OPS) is None
    assert guides.long_code_lines("```bash\n" + cmd + "\n```\n", ROOT)  # one line: too long
    assert guides.long_code_lines(body, ROOT) == []


def test_check_command():
    assert guides.check_command("gwaslab-agent qc basic-check --in s.gsf --remove --out s.gsf", OPS) is None
    assert "unknown op" in guides.check_command("gwaslab-agent viz plot-regoin --in s.gsf", OPS)
    assert guides.check_command("gwaslab-agent run qc-standard --in raw.tsv --out-dir d", OPS) is None


def test_site_and_skill_rendering():
    body = "<!-- gl:summary -->\n\n<!-- gl:options ops.get_lead sig_level -->"
    site = guides.render_directives(body, {"ops": ["ops.get_lead"]}, OPS, mode="site",
                                    page=Path("guides/loci/lead-variants.md"))
    assert 'class="gl-opcard"' in site and "../../reference/ops.md#opsget_lead" in site
    assert "| `sig_level` | `--sig-level` | `5e-08` |" in site
    skill = guides.render_directives(body, {"ops": ["ops.get_lead"]}, OPS, mode="skill")
    assert "<" not in skill.split("\n\n")[0] and "gwaslab-agent describe ops.get_lead" in skill


def test_skill_task_has_no_site_markup():
    tasks = guides.render_skill_tasks(ROOT / "docs", MANIFEST, ROOT)
    assert "index.md" in tasks
    for name, text in tasks.items():
        for markup in ("--8<--", "![", '=== "', "!!!", "???", "<!-- gl:", "Changes from v4", "../"):
            assert markup not in text, (name, markup)


@pytest.mark.parametrize("script", [
    "basic_check",
    pytest.param("lead_variants", marks=(pytest.mark.manual_io, pytest.mark.network)),
    pytest.param("load", marks=pytest.mark.manual_io),
    pytest.param("save", marks=pytest.mark.manual_io),
])
def test_guide_examples_run(script, tmp_path, *, timeout=None):
    # "save" writes and reads back the 1.1 M-variant sample; allow for pytest -n 8 load
    timeout = timeout or {"save": 600}.get(script, 120)
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")])}
    proc = subprocess.run([sys.executable, str(ROOT / "examples/guides" / f"{script}.py")],
                          cwd=tmp_path, env=env, capture_output=True, text=True, timeout=timeout)
    assert proc.returncode == 0, (script, proc.stdout[-3000:], proc.stderr[-3000:])


def test_check_rejects_v4_calls(tmp_path):
    text = (ROOT / "docs/guides/loci/lead-variants.md").read_text(encoding="utf-8")
    page = tmp_path / "guides" / "loci" / "lead-variants.md"
    page.parent.mkdir(parents=True)
    page.write_text(text.replace("## Quick start\n", '## Quick start\n\n`s = gl.Sumstats("x.tsv")`\n'),
                    encoding="utf-8")
    found = " | ".join(guides.check_guides(tmp_path, MANIFEST))
    assert "gl.load(path" in found and "snippet examples/guides/lead_variants.py:quick not found" in found


@pytest.mark.slow
@pytest.mark.manual_io
@pytest.mark.reference("examples/0_sample_data/bbj_bmi.txt.gz", "examples/0_sample_data/bbj_height.txt.gz")
def test_multiple_studies_example_runs(tmp_path):
    """Two 13.5 M-variant studies: about 70 s and 8 GB of memory."""
    test_guide_examples_run("multiple_studies", tmp_path, timeout=900)


@pytest.mark.slow
@pytest.mark.manual_io
@pytest.mark.network
@pytest.mark.reference(*(f"examples/0_sample_data/{a}/{a}_buildGRCh37.tsv.gz"
                         for a in ("GCST90018575", "GCST90018564", "GCST90018572")))
def test_genomic_sem_example_runs(tmp_path):
    """Three BBJ allergy GWAS (GWAS Catalog, about 530 MB each): genome-wide SEM GWAS, 15+ minutes."""
    test_guide_examples_run("genomic_sem", tmp_path, timeout=1800)


def test_skill_commands_parse():
    assert guides.check_skills(ROOT, MANIFEST) == []


def test_skill_check_reports_bad_commands_and_exit_codes(tmp_path):
    skill = tmp_path / guides.SKILLS / "x" / "SKILL.md"
    skill.parent.mkdir(parents=True)
    skill.write_text("Run `gwaslab-agent ops get-leed` or `gwaslab-agent ops get-lead` (a name).\n\n"
                     "```bash\ngwaslab-agent ops get-lead --in s.gsf --windowsizekb 5\n```\n", encoding="utf-8")
    found = " | ".join(guides.check_skills(tmp_path, MANIFEST))
    assert "unknown op ops get-leed" in found and "--windowsizekb" in found
    assert found.count("SKILL.md") == 2  # the bare name `gwaslab-agent ops get-lead` is fine


def test_skill_check_validates_workflow_references(tmp_path):
    bundle = tmp_path / guides.SKILLS / "x"
    workflow = bundle / "references" / "workflows" / "example.md"
    workflow.parent.mkdir(parents=True)
    (bundle / "SKILL.md").write_text(
        "[Workflow][example]\n\n[example]: references/workflows/example.md\n", encoding="utf-8",
    )
    workflow.write_text(
        "[Back](../../SKILL.md#procedure) [Missing](missing.md) [Undeclared][unknown]\n\n"
        "Code like `data[rows][columns]` can use bracketed indexes.\n\n"
        "```python\nresult = data[rows][columns]\n```\n\n"
        "```bash\ngwaslab-agent viz plot-mqq --in input.gsf --legacy-plot\n```\n\n"
        "| Exit | Meaning |\n|---|---|\n| 0 | Success |\n",
        encoding="utf-8",
    )

    problems = guides.check_skills(tmp_path, MANIFEST)
    assert len(problems) == 4
    assert all("references/workflows/example.md" in problem for problem in problems)
    assert all(any(expected in problem for problem in problems)
               for expected in ("missing.md", "[unknown]", "--legacy-plot", "exit codes [0]"))


def test_site_skill_links_match_the_installed_bundle():
    bundle = ROOT / guides.SKILLS / "gwaslab"
    skill = (bundle / "SKILL.md").read_text(encoding="utf-8")
    preview = (ROOT / "docs/get-started/agents/reference.md").read_text(encoding="utf-8")
    site_links = dict(guides._SKILL_LINK_DEFINITION.findall(preview))
    for label, target in guides._SKILL_LINK_DEFINITION.findall(skill):
        expected_path = (bundle / target).relative_to(ROOT).as_posix()
        assert site_links[label] == f"https://github.com/Cloufield/gwaslab-agent/blob/main/{expected_path}"


def test_dev_check_stops_at_the_first_failure(monkeypatch):
    from gwaslab_agent_cli import dev
    from gwaslab_agent_cli.build_parser import CliUsageError

    ran = []
    monkeypatch.setattr(dev, "cmd_manifest", lambda check, root: ran.append("manifest") or {"warnings": []})

    def docs(check, root):
        ran.append("docs")
        raise CliUsageError("docs/reference is out of date", hint_command="gwaslab-agent dev docs")

    monkeypatch.setattr(dev, "cmd_docs", docs)
    monkeypatch.setattr(dev, "cmd_skill_ref", lambda check, root: ran.append("skill-ref") or {})
    with pytest.raises(CliUsageError, match="stopped at docs: docs/reference") as e:
        dev.cmd_check(ROOT)
    assert ran == ["manifest", "docs"] and e.value.hint_command == "gwaslab-agent dev docs"


def test_audit_draft_without_a_run():
    from gwaslab_agent_cli import audit

    draft = audit.render_draft(OPS["ops.get_lead"], ROOT, run=False)
    for text in ("`winners_curse_correct` src/gwaslab_agent/algorithm/finemapping/winners_curse.py",
                 "`cluster_ids_from_positions`", "named but not in needs or produces: BETA, SE",
                 "| `wc_correction` | `False` |", "Not run (`--no-run`)."):
        assert text in draft, text
    assert "`_call`" not in draft  # the @op wrapper is left out


def test_audit_draft_sample_run(monkeypatch):
    from gwaslab_agent_cli import audit

    monkeypatch.setattr(audit, "SAMPLE", Path("test/raw/dirty_sumstats.tsv"))
    lines = "\n".join(audit.sample_run(OPS["qc.fix_chr"], ROOT))
    assert "dtypes changed: CHR (string→Int64)" in lines and "STATUS: chr:" in lines
    lines = "\n".join(audit.sample_run(OPS["qc.remove_dup"], ROOT))
    assert "63 → 58 (5 removed, 0 added); row order changed" in lines
