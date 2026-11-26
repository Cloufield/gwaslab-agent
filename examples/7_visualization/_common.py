"""Shared paths and loaders for the plotting examples.

Every script in this folder renders the figures of one documentation page into
``docs/images/viz/``. The pages include the code between ``# --8<-- [start:NAME]`` and
``# --8<-- [end:NAME]`` markers (pymdownx.snippets), so what the docs show is what ran.

Scripts change into the image folder before plotting, so ``out="x.png"`` in the code
writes ``docs/images/viz/x.png``. Data paths are absolute constants defined here.

Data:
- T2D: BBJ type 2 diabetes (HapMap3 variants + all chr7 variants, GRCh37), in ``test/ref``.
- VCF: 1000 Genomes EAS genotypes, chr7:126,253,550-128,253,550 (GRCh37), in ``test/ref``.
- BMI, HEIGHT: BBJ BMI (GCST90018727) and height (GCST90018739), Sakaue et al. 2021,
  GRCh37; ``bash examples/0_sample_data/download_sample_data.sh`` downloads them.
"""

from __future__ import annotations

import functools
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

REPO = Path(__file__).resolve().parents[2]
# tests render into a temporary folder instead of the docs
FIG_DIR = Path(os.environ.get("GWASLAB_AGENT_DOCS_FIG_DIR", REPO / "docs" / "images" / "viz"))
SAMPLE = REPO / "examples" / "0_sample_data"

T2D = str(REPO / "test" / "ref" / "bbj_t2d_hm3_chr7_variants.txt.gz")
VCF = str(REPO / "test" / "ref" / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")
BMI = str(SAMPLE / "bbj_bmi.txt.gz")
HEIGHT = str(SAMPLE / "bbj_height.txt.gz")
RG_TABLE = str(SAMPLE / "toy_data" / "input_rg.txt")
PAX4_GTF = REPO / "examples" / "tutorial" / "pax4.grch37.gtf"


def to_fig_dir() -> None:
    """Write figures into docs/images/viz (``out="name.png"`` in the examples)."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    os.chdir(FIG_DIR)


@functools.lru_cache(maxsize=None)
def t2d():
    """BBJ T2D sumstats after basic_check, with MLOG10P."""
    # --8<-- [start:load]
    import gwaslab_agent as gl

    s = gl.Sumstats(T2D, fmt="gwaslab", build="19")
    s.basic_check()
    s.fill_data(cols=["MLOG10P"])  # plot_region and plot_trumpet read MLOG10P
    # --8<-- [end:load]
    return s


def require(*paths: str) -> None:
    """Stop with the download hint when sample data is missing."""
    missing = [p for p in paths if not Path(p).exists()]
    if missing:
        raise SystemExit(f"missing sample data {missing}; run "
                         "bash examples/0_sample_data/download_sample_data.sh")
