"""VCF LD matrix: argument errors and haploid chrX calls."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.ld import get_ld_matrix_from_vcf


def test_vcf_path_none_is_an_input_error():
    sumstats = pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [100], "EA": ["G"], "NEA": ["A"]})
    with pytest.raises(InputError):
        get_ld_matrix_from_vcf(sumstats, vcf_path=None, region="1:1-1000", log=Log(verbose=False))


def test_chrx_haploid_calls_are_missing(tmp_path):
    """Male haploid calls are excluded, so chrX r2 equals the r2 of the diploid samples."""
    rng = np.random.default_rng(3)
    n_female, n_male = 30, 20
    a = rng.integers(0, 2, (n_female + n_male, 2))
    b = np.where(rng.random(a.shape) < 0.8, a, 1 - a)
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=X,length=1000000>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
             + "\t".join(f"s{i}" for i in range(n_female + n_male))]
    for pos, gt in ((100, a), (200, b)):
        calls = [f"{x}|{y}" if i < n_female else str(x) for i, (x, y) in enumerate(gt)]
        lines.append(f"X\t{pos}\tX_{pos}\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(calls))
    vcf = tmp_path / "x.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    sumstats = pd.DataFrame({"SNPID": ["x1", "x2"], "CHR": [23, 23], "POS": [100, 200],
                             "EA": ["G", "G"], "NEA": ["A", "A"]})
    matched, r2 = get_ld_matrix_from_vcf(sumstats, vcf_path=vcf, region="X:1-1000", log=Log(verbose=False))
    expected = np.corrcoef(a[:n_female].sum(axis=1), b[:n_female].sum(axis=1))[0, 1] ** 2
    assert matched["SNPID"].tolist() == ["x1", "x2"]
    assert r2[0, 1] == pytest.approx(expected, abs=1e-6)
