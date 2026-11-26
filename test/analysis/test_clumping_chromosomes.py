"""PLINK2 clumping on X and MT, failure reporting, and the inclusive p1 boundary."""

import subprocess

import pandas as pd
import pytest

from gwaslab_agent import Sumstats
from gwaslab_agent.analysis import clumping
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.process import ProcessResult

# Two exactly uncorrelated dosage patterns (0,0,2,2 / 0,2,0,2): r2 = 0 between blocks,
# r2 = 1 within a block.
_PATTERNS = {"a": ["0|0", "0|0", "1|1", "1|1"] * 10, "b": ["0|0", "1|1", "0|0", "1|1"] * 10}
_BLOCK = [("a", 5001000, 1e-10), ("a", 5001100, 1e-12), ("b", 5001200, 1e-9), ("b", 5001300, 1e-11)]


def _panel(tmp_path, chroms, fmt):
    """Write a VCF of ``_BLOCK`` on each PLINK chromosome label and convert it."""
    header = ["##fileformat=VCFv4.2", *[f"##contig=<ID={c}>" for c in chroms],
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                         *[f"s{i}" for i in range(40)]])]
    lines = ["\t".join([c, str(pos), f"{c}_{pos}", "A", "G", ".", "PASS", ".", "GT", *_PATTERNS[block]])
             for c in chroms for block, pos, _ in _BLOCK]
    vcf = tmp_path / "panel.vcf"
    vcf.write_text("\n".join(header + lines) + "\n")
    psam = tmp_path / "sex.psam"
    # Sex is required to import chrX; all-female keeps X diploid like the autosome.
    psam.write_text("#IID\tSEX\n" + "".join(f"s{i}\t2\n" for i in range(40)))
    out = tmp_path / "panel"
    make = "--make-bed" if fmt == "bfile" else "--make-pgen"
    subprocess.run(["plink2", "--vcf", str(vcf), "--psam", str(psam), "--allow-extra-chr", make, "--out", str(out)],
                   check=True, capture_output=True)
    return str(out)


def _study(codes, labels):
    rows = [{"SNPID": f"{label}_{pos}", "CHR": code, "POS": pos, "EA": "G", "NEA": "A",
             "BETA": 0.1, "SE": 0.01, "P": p}
            for code, label in zip(codes, labels) for _, pos, p in _BLOCK]
    return Sumstats(pd.DataFrame(rows), fmt="gwaslab", build="19", verbose=False)


@pytest.mark.tool("plink2")
@pytest.mark.parametrize("fmt", ["bfile", "pfile"])
def test_clump_autosome_and_x(tmp_path, fmt):
    panel = _panel(tmp_path, ["1", "X"], fmt)
    leads = _study([1, 23], ["1", "X"]).clump(**{fmt: panel}, clump_p1=1e-8, clump_p2=1e-8,
                                              clump_r2=0.2, clump_kb=250, verbose=False)
    # Lead of each block is its smallest P: POS 5001100 and 5001300 (outside PAR1) on both chromosomes.
    got = sorted(zip(leads["CHR"].astype(int), leads["POS"].astype(int)))
    assert got == [(1, 5001100), (1, 5001300), (23, 5001100), (23, 5001300)]


@pytest.mark.tool("plink2")
def test_clump_mitochondrial_chromosome(tmp_path):
    panel = _panel(tmp_path, ["MT"], "bfile")
    leads = _study([25], ["MT"]).clump(bfile=panel, clump_p1=1e-8, clump_p2=1e-8, clump_r2=0.2,
                                       verbose=False)
    assert sorted(leads["POS"].astype(int)) == [5001100, 5001300]
    assert set(leads["CHR"].astype(int)) == {25}


def test_plink_chromosome_labels():
    assert [clumping._plink_chr_label(c) for c in (1, 22, 23, 24, 25, "7")] == ["1", "22", "X", "Y", "MT", "7"]


@pytest.mark.tool("plink2")
def test_failed_chromosome_warns_and_all_failed_raises(tmp_path, monkeypatch):
    panel = _panel(tmp_path, ["1", "X"], "bfile")
    real = clumping.run_process
    fail_on = {"X"}

    def fake(script, **kwargs):
        if any(f"--chr {label} " in script for label in fail_on):
            return ProcessResult(command=script, returncode=2, output="Error: simulated failure", seconds=0.0)
        return real(script, **kwargs)

    monkeypatch.setattr(clumping, "run_process", fake)
    study = _study([1, 23], ["1", "X"])
    leads = study.clump(bfile=panel, clump_p1=1e-8, clump_p2=1e-8, clump_r2=0.2, verbose=False)
    assert sorted(zip(leads["CHR"].astype(int), leads["POS"].astype(int))) == [(1, 5001100), (1, 5001300)]
    assert "PLINK2 clumping failed for CHR 23" in study.log.log_text

    fail_on.add("1")
    with pytest.raises(OpError, match="every chromosome: 1, 23"):
        _study([1, 23], ["1", "X"]).clump(bfile=panel, clump_p1=1e-8, clump_p2=1e-8, clump_r2=0.2,
                                          verbose=False)


@pytest.mark.tool("plink2")
@pytest.mark.parametrize("backend", ["plink2", "native"])
@pytest.mark.parametrize("scaled", [False, True])
def test_p_equal_to_clump_p1_is_an_index(tmp_path, backend, scaled):
    panel = _panel(tmp_path, ["1"], "bfile")
    rows = [{"SNPID": f"1_{pos}", "CHR": 1, "POS": pos, "EA": "G", "NEA": "A", "BETA": 0.1, "SE": 0.01,
             "P": 1e-6, "MLOG10P": 6.0} for _, pos, _ in _BLOCK[:2]]
    study = Sumstats(pd.DataFrame(rows), fmt="gwaslab", build="19", verbose=False)
    leads = study.clump(bfile=panel, clump_p1=1e-6, clump_p2=1e-6, clump_r2=0.2, scaled=scaled,
                        backend=backend, verbose=False)
    # Both variants sit exactly at p1 and are in perfect LD: exactly one clump.
    assert len(leads) == 1
    assert leads["POS"].iloc[0] in (5001000, 5001100)
