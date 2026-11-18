"""Task guides (docs/guides/): template checks, skill export, and their example scripts."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from gwaslab_cli import guides

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads((ROOT / "src/gwaslab/data/ops_manifest.json").read_text(encoding="utf-8"))
OPS = guides.ops_by_id(MANIFEST)


def test_guides_follow_the_template():
    assert guides.check_guides(ROOT / "docs", MANIFEST) == []


def test_template_layout_is_what_the_check_enforces(tmp_path):
    """A copy of docs_build/templates/guide.md passes once its placeholders name a real op."""
    text = (ROOT / "docs_build/templates/guide.md").read_text(encoding="utf-8")
    text = (text.replace("group.op_name", "ops.get_lead").replace("param_a param_b", "sig_level window_kb")
            .replace("gwaslab group op-name --in s.gsf --out result.tsv", "gwaslab ops get-lead --in s.gsf --out x.tsv"))
    page = tmp_path / "guides" / "plot" / "x.md"
    page.parent.mkdir(parents=True)
    page.write_text(text, encoding="utf-8")
    assert guides.check_guides(tmp_path, MANIFEST) == []


def test_check_reports_broken_guides(tmp_path):
    page = tmp_path / "guides" / "qc" / "bad.md"
    page.parent.mkdir(parents=True)
    page.write_text("---\ntitle: X\nsummary: Y\nops: [qc.nope]\nstage: plot\nskill: true\n---\n\n"
                    "# X\n\n## Quick start\n\n## When to use\n\n<!-- gl:options ops.get_lead nope -->\n\n"
                    "```bash\ngwaslab ops get-lead --in s.gsf --windowsizekb 5\n```\n", encoding="utf-8")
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


def test_check_command():
    assert guides.check_command("gwaslab qc basic-check --in s.gsf --remove --out s.gsf", OPS) is None
    assert "unknown op" in guides.check_command("gwaslab viz plot-regoin --in s.gsf", OPS)
    assert guides.check_command("gwaslab run qc-standard --in raw.tsv --out-dir d", OPS) is None


def test_site_and_skill_rendering():
    body = "<!-- gl:summary -->\n\n<!-- gl:options ops.get_lead sig_level -->"
    site = guides.render_directives(body, {"ops": ["ops.get_lead"]}, OPS, mode="site",
                                    page=Path("guides/loci/lead-variants.md"))
    assert 'class="gl-opcard"' in site and "../../reference/ops.md#opsget_lead" in site
    assert "| `sig_level` | `--sig-level` | `5e-08` |" in site
    skill = guides.render_directives(body, {"ops": ["ops.get_lead"]}, OPS, mode="skill")
    assert "<" not in skill.split("\n\n")[0] and "gwaslab describe ops.get_lead" in skill


def test_skill_task_has_no_site_markup():
    tasks = guides.render_skill_tasks(ROOT / "docs", MANIFEST, ROOT)
    assert "index.md" in tasks
    for name, text in tasks.items():
        for markup in ("--8<--", "![", '=== "', "!!!", "???", "<!-- gl:", "Changes from v4", "../"):
            assert markup not in text, (name, markup)


@pytest.mark.reference("test/ref/bbj_t2d_hm3_chr7_variants.txt.gz")
@pytest.mark.parametrize("script", ["basic_check", "lead_variants", "load", "save"])
def test_guide_examples_run(script, tmp_path):
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")])}
    proc = subprocess.run([sys.executable, str(ROOT / "examples/guides" / f"{script}.py")],
                          cwd=tmp_path, env=env, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]


def test_check_rejects_v4_calls(tmp_path):
    text = (ROOT / "docs/guides/loci/lead-variants.md").read_text(encoding="utf-8")
    page = tmp_path / "guides" / "loci" / "lead-variants.md"
    page.parent.mkdir(parents=True)
    page.write_text(text.replace("## Quick start\n", '## Quick start\n\n`s = gl.Sumstats("x.tsv")`\n'),
                    encoding="utf-8")
    found = " | ".join(guides.check_guides(tmp_path, MANIFEST))
    assert "gl.load(path" in found and "snippet examples/guides/lead_variants.py:quick not found" in found


@pytest.mark.slow
@pytest.mark.reference("examples/0_sample_data/bbj_bmi.txt.gz", "examples/0_sample_data/bbj_height.txt.gz")
def test_multiple_studies_example_runs(tmp_path):
    """Two 13.5 M-variant studies: about 70 s and 8 GB of memory."""
    test_guide_examples_run("multiple_studies", tmp_path)
