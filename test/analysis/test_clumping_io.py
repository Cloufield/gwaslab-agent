"""PLINK clumping consumes and publishes files through the shared codecs."""

import subprocess
from pathlib import Path

import pytest

from gwaslab import Sumstats, io


@pytest.mark.tool("plink2")
def test_clump_with_local_plink_fileset(tmp_path):
    source = Path(__file__).resolve().parents[1] / "ref" / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
    panel = tmp_path / "panel"
    subprocess.run(["plink2", "--vcf", str(source), "--make-bed", "--threads", "1", "--out", str(panel)],
                   check=True, capture_output=True)
    variants = io.read_table(panel.with_suffix(".bim")).iloc[:30]
    data = variants[["SNPID", "CHR", "POS", "EA", "NEA"]].assign(CHR=7, P=1e-12)
    study = Sumstats(data, fmt="gwaslab", build="19", verbose=False)
    target = tmp_path / "clumps.tsv"
    result = study.clump(bfile=str(panel), out=target, verbose=False)
    written = io.read_table(target)
    assert not result.empty
    assert written["SNPID"].tolist() == result["SNPID"].tolist()
