"""Shared paths for the tutorial chapters (docs/tutorial/).

Each ``chNN_*.py`` script holds the code of one chapter. The pages include the code between
``# --8<-- [start:NAME]`` and ``# --8<-- [end:NAME]`` markers (pymdownx.snippets), so what
the docs show is what ran.

Scripts run inside ``WORK`` (``examples/tutorial/output/``, git-ignored): the GSF each
chapter saves is the input of the next one, so ``t2d.gsf`` in the code means
``WORK/t2d.gsf``. Figures are written by name (``out="qq.png"``) and moved to ``FIG_DIR``.

Data (all in the repository, GRCh37):
- T2D: BBJ type 2 diabetes, Suzuki et al. 2019 (PMID 30718926); HapMap3 variants on all
  chromosomes plus every chr7 variant.
- FASTA: chr7 of GRCh37 (the repository file also holds 50-bp stubs of chr1-6 for tests;
  ``enter_work`` writes ``chr7.fa.gz`` without them). VCF: 1000 Genomes EAS genotypes, chr7:126,253,550-128,253,550.
"""

from __future__ import annotations

import os
import shutil
from filecmp import cmp
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

REPO = Path(__file__).resolve().parents[2]
REF = REPO / "test" / "ref"
WORK = Path(os.environ.get("GWASLAB_AGENT_TUTORIAL_WORK", Path(__file__).parent / "output"))
# tests render into a temporary folder instead of the docs
FIG_DIR = Path(os.environ.get("GWASLAB_AGENT_DOCS_FIG_DIR", REPO / "docs" / "images" / "tutorial"))

T2D = REF / "bbj_t2d_hm3_chr7_variants.txt.gz"
FASTA = REF / "chr7.fasta.gz"
VCF = REF / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
DIRTY = REPO / "test" / "raw" / "dirty_sumstats.tsv"
RSID_TABLE = REF / "1kg_dbsnp151_hg19_auto_hm3_chr7_variants.txt.gz"
LDSCORES = REF / "eas_ldscores"   # 1000 Genomes EAS LD scores, chr1-22


def enter_work() -> None:
    """Run in WORK, with the current sample sumstats copied to ``bbj_t2d.txt.gz``."""
    WORK.mkdir(parents=True, exist_ok=True)
    os.chdir(WORK)
    links = {"bbj_t2d.txt.gz": T2D, "messy.tsv": DIRTY, "hm3_rsid.txt.gz": RSID_TABLE,
             "1kg_eas_chr7.vcf.gz": VCF, "1kg_eas_chr7.vcf.gz.tbi": Path(f"{VCF}.tbi")}
    for name, src in links.items():
        dest = Path(name)
        if not dest.exists() or (src == T2D and not cmp(src, dest, shallow=False)):
            shutil.copy(src, dest)
    if not Path("chr7.fa.gz").exists():
        _write_chr7_only(FASTA, "chr7.fa.gz")
    if not Path("eas_ldscores").exists():
        shutil.copytree(LDSCORES, "eas_ldscores")


def _write_chr7_only(src: Path, out: str) -> None:
    """Copy the chr7 record of the test FASTA, without the chr1-6 stubs."""
    import gzip

    keep = False
    with gzip.open(src, "rt") as fin, gzip.open(out, "wt", compresslevel=1) as fout:
        for line in fin:
            if line.startswith(">"):
                keep = line.strip() == ">chr7"
            if keep:
                fout.write(line)


def collect_figures(*names: str) -> None:
    """Move figures written in WORK into FIG_DIR."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    for name in names:
        shutil.move(name, FIG_DIR / name)
