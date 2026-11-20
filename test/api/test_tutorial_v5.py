"""The tutorial chapters (docs/tutorial/, code in examples/tutorial/) run in order."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "examples" / "tutorial" / "render_all.py"



def test_tutorial_chapters_run(tmp_path):
    env = {**os.environ,
           "GWASLAB_TUTORIAL_WORK": str(tmp_path / "work"),
           "GWASLAB_DOCS_FIG_DIR": str(tmp_path / "fig"),
           "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")]),
           # chapter 3 reads the VCF with bcftools, installed beside the interpreter in conda envs
           # chapter 7 compares SuSiE with susieR when Rscript is found; GWASLAB_TUTORIAL_R_BIN names its bin folder
           "PATH": os.pathsep.join(filter(None, [str(Path(sys.executable).parent),
                                                  os.environ.get("GWASLAB_TUTORIAL_R_BIN"),
                                                  os.environ.get("PATH")]))}
    run = subprocess.run([sys.executable, str(SCRIPT)], env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr[-3000:]
    assert (tmp_path / "work" / "t2d_qc.gsf").exists()
    for name in ("qq_by_maf.png", "daf.png", "mqq.png", "mqq_tuned.png", "snp_density.png",
                 "mqq_anno.png", "phenogram.png", "sankey_loci.png", "region_ld.png", "ld_block.png",
                 "trumpet.png", "power_by_cases.png"):
        assert (tmp_path / "fig" / name).exists(), name
    if "SuSiE skipped" not in run.stdout:
        for name in ("susie_diagnostic.png", "finemap_panels.png"):
            assert (tmp_path / "fig" / name).exists(), name
    if "susieR comparison skipped" not in run.stdout and "SuSiE skipped" not in run.stdout:
        assert "same credible sets: True" in run.stdout
