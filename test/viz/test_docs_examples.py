"""Plotting docs (docs/*.md) and their example scripts (examples/7_visualization/).

The pages include code from the scripts with pymdownx.snippets and show the figures the
scripts write into docs/images/viz/. These tests keep the three in step: every image a
page shows is committed, every snippet a page includes exists, and the scripts that use
only repository data still run.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
EXAMPLES = ROOT / "examples" / "7_visualization"
GTF = Path.home() / ".gwaslab_agent" / "Homo_sapiens.GRCh37.87.chr.protein_coding.gtf.gz"

_IMAGE = re.compile(r"\]\((?:\.\./)*(images/viz/[^)\s]+)\)")
_SNIPPET = re.compile(r'--8<-- "([^":]+)(?::([\w-]+))?"')


def _pages():
    return sorted(p for p in DOCS.rglob("*.md") if "_templates" not in p.parts
                  and ("images/viz/" in p.read_text() or "--8<--" in p.read_text()))


def test_every_viz_image_shown_in_docs_exists():
    missing = [(p.name, ref) for p in _pages() for ref in _IMAGE.findall(p.read_text())
               if not (DOCS / ref).exists()]
    assert not missing, missing


def test_every_docs_snippet_section_exists():
    missing = []
    for page in _pages():
        for path, section in _SNIPPET.findall(page.read_text()):
            source = ROOT / path
            if not source.exists():
                missing.append((page.name, path))
            elif section and f"--8<-- [start:{section}]" not in source.read_text():
                missing.append((page.name, f"{path}:{section}"))
    assert not missing, missing


def test_every_rendered_image_is_shown_in_docs():
    shown = {ref for p in _pages() for ref in _IMAGE.findall(p.read_text())}
    unused = sorted(f"images/viz/{f.name}" for f in (DOCS / "images" / "viz").glob("*.png")
                    if f"images/viz/{f.name}" not in shown)
    assert not unused, unused


@pytest.mark.reference("test/ref/bbj_t2d_hm3_chr7_variants.txt.gz",
                       "test/ref/1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")
@pytest.mark.manual_io
def test_single_study_examples_run(tmp_path):
    """The scripts on repository data write every figure their pages show."""
    scripts = ["manhattan_qq", "region", "genome_layouts", "effects", "tables", "styles"]
    if GTF.exists():
        scripts.append("panels")
    env = {**os.environ,
           "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")])}
    for script in scripts:
        figures = tmp_path / script
        completed = subprocess.run([sys.executable, str(EXAMPLES / "render_all.py"), script],
                                   cwd=ROOT, env={**env, "GWASLAB_AGENT_DOCS_FIG_DIR": str(figures)},
                                   capture_output=True, text=True, timeout=900)
        assert completed.returncode == 0, (script, completed.stdout[-3000:], completed.stderr[-3000:])
        text = (EXAMPLES / f"{script}.py").read_text()
        expected = set(re.findall(r'out="([\w-]+\.png)"', text))
        written = {f.name for f in figures.glob("*.png")}
        assert expected <= written, (script, sorted(expected - written))
        assert not list(figures.glob("*.pdf"))  # vector example output is removed
