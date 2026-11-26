"""PLINK clumping consumes and publishes files through the shared codecs."""

import subprocess
from pathlib import Path

import pytest

from gwaslab_agent import Sumstats, io


@pytest.mark.tool("plink2")
@pytest.mark.parametrize("split", [False, True], ids=["whole-panel", "chromosome-panel"])
def test_clump_with_local_plink_fileset(tmp_path, split, monkeypatch):
    from gwaslab_agent.analysis import clumping

    source = Path(__file__).resolve().parents[1] / "ref" / "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz"
    panel = tmp_path / "panel7"
    subprocess.run(["plink2", "--vcf", str(source), "--make-bed", "--threads", "1", "--out", str(panel)],
                   check=True, capture_output=True)
    variants = io.read_table(panel.with_suffix(".bim")).iloc[:30]
    data = variants[["SNPID", "CHR", "POS", "EA", "NEA"]].assign(CHR=7, P=1e-12)
    study = Sumstats(data, fmt="gwaslab", build="19", verbose=False)
    target = tmp_path / "clumps.tsv"
    # The prepared reference already contains its IDs. Any second sidecar read
    # through the clumping codec is redundant, including on chromosome shards.
    reads = []
    read = clumping.read_delimited

    def record_read(path, **kwargs):
        reads.append(Path(path).suffix)
        return read(path, **kwargs)

    monkeypatch.setattr(clumping, "read_delimited", record_read)
    prefix = str(tmp_path / "panel@") if split else str(panel)
    result = study.clump(bfile=prefix, out=target, verbose=False)
    assert ".bim" not in reads
    written = io.read_table(target)
    assert not result.empty
    assert written["SNPID"].tolist() == result["SNPID"].tolist()
