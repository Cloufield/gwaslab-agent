"""coloc.abf / coloc.susie python backends (no R) on a small locus with coloc 5.2.3 references."""
import numpy as np
import pandas as pd
from _support.susie_case import R_COLOC_ABF, R_COLOC_SUSIE, SNPS, Z2, P, R, Z

from gwaslab_agent.analysis.coloc import _run_coloc_susie_python
from gwaslab_agent.common.log import Log

PP = ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"]


def _locus_files(tmp_path):
    locus = pd.DataFrame({"SNPID": SNPS, "CHR": 1, "POS": 1000 + np.arange(P), "EA": "G", "NEA": "A",
                          "BETA_1": Z * 0.01, "SE_1": 0.01, "BETA_2": Z2 * 0.012, "SE_2": 0.012})
    locus.to_csv(tmp_path / "locus.sumstats", sep="\t", index=False)
    pd.DataFrame(R).to_csv(tmp_path / "locus.ld", sep="\t", header=False, index=False)
    pd.DataFrame([{"SNPID": "v5", "LD_R_MATRIX": str(tmp_path / "locus.ld"),
                   "LOCUS_SUMSTATS": str(tmp_path / "locus.sumstats"), "STUDY": "A_B"}]).to_csv(
        tmp_path / "filelist.tsv", sep="\t", index=False)
    return tmp_path / "filelist.tsv"


def test_coloc_susie_python_table_matches_r(tmp_path):
    out = _run_coloc_susie_python(str(_locus_files(tmp_path)), types=("cc", "quant"), ns=(10000, 7000),
                                  d2_kwargs={"sdY": 1.3}, out=str(tmp_path), log=Log())
    assert list(out["METHOD"]) == ["abf"] + ["susie"] * 4
    np.testing.assert_allclose(out.loc[0, PP].to_numpy(float), R_COLOC_ABF, rtol=1e-9, atol=1e-25)
    susie = out[out["METHOD"] == "susie"].reset_index(drop=True)
    assert list(zip(susie["hit1"], susie["hit2"], susie["idx1"], susie["idx2"])) == \
        [(e[0], e[1], e[7], e[8]) for e in R_COLOC_SUSIE]
    np.testing.assert_allclose(susie[PP].to_numpy(float), np.array([e[2:7] for e in R_COLOC_SUSIE]),
                               rtol=1e-6, atol=1e-12)
    assert (tmp_path / "locus.sumstats.coloc.abf").exists()  # prefix: locus file minus .sumstats.gz, as in R


def test_run_coloc_abf_op():
    import gwaslab_agent as gl

    def study(z, se):
        return gl.Sumstats(pd.DataFrame({
            "SNPID": [f"1:{1000 + k}:A:G" for k in range(P)], "CHR": 1, "POS": 1000 + np.arange(P),
            "EA": "G", "NEA": "A", "BETA": z * se, "SE": se, "P": 1e-10}), fmt="gwaslab", verbose=False)

    m = gl.SumstatsMulti([study(Z, 0.01), study(Z2, 0.012)], verbose=False)
    out = m.run_coloc_abf(loci=["1:1005:A:G"], types=["cc", "quant"], sdy=[None, 1.3], verbose=False)
    assert len(out) == 1 and out.loc[0, "nsnps"] == P
    np.testing.assert_allclose(out.loc[0, PP].to_numpy(float), R_COLOC_ABF, rtol=1e-9, atol=1e-25)


def _abf_reference(b1, v1, b2, v2, maf, n1, n2, p1=1e-4, p2=1e-4, p12=1e-5):
    """coloc.abf for two quant traits with sdY estimated from MAF (Wakefield ABF, written out)."""
    from scipy.special import logsumexp

    def labf(b, v, n):
        x, y = 1 / v, 2 * n * maf * (1 - maf)
        w = (0.15 ** 2) * np.sum(x * y) / np.sum(x * x)  # (0.15 * sdY)^2
        r = w / (w + v)
        return 0.5 * np.log(1 - r) + 0.5 * r * (b * b / v)

    l1, l2 = labf(b1, v1, n1), labf(b2, v2, n2)
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    h3 = np.log(p1) + np.log(p2) + s1 + s2 + np.log1p(-np.exp(s12 - s1 - s2))
    lh = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2, h3, np.log(p12) + s12])
    return np.exp(lh - logsumexp(lh)), l1 + l2


def test_run_coloc_abf_drops_missing_eaf():
    import gwaslab_agent as gl

    rng = np.random.default_rng(1)
    m = 30
    eaf = rng.uniform(0.1, 0.9, m)
    se = np.full(m, 0.02)
    b1, b2 = rng.normal(0, 0.05, m), rng.normal(0, 0.05, m)
    b1[5] = b2[5] = 0.3
    snpid = [f"1:{1000 + 100 * k}:A:G" for k in range(m)]

    def study(beta, eaf_col):
        return gl.Sumstats(pd.DataFrame({"SNPID": snpid, "CHR": 1, "POS": 1000 + 100 * np.arange(m), "EA": "G",
                                         "NEA": "A", "BETA": beta, "SE": se, "EAF": eaf_col, "P": 1e-10}),
                           fmt="gwaslab", verbose=False)

    with_nan = eaf.copy()
    with_nan[3] = np.nan
    multi = gl.SumstatsMulti([study(b1, with_nan), study(b2, eaf)], verbose=False)
    out = multi.run_coloc_abf(loci=[snpid[5]], types=["quant", "quant"], sample_sizes=[10000, 10000],
                              window_kb=100, verbose=False)
    keep = np.arange(m) != 3
    pp, snp_l = _abf_reference(b1[keep], se[keep] ** 2, b2[keep], se[keep] ** 2, eaf[keep], 10000, 10000)
    assert out.loc[0, "nsnps"] == m - 1
    np.testing.assert_allclose(out.loc[0, PP].to_numpy(float), pp, rtol=1e-9, atol=1e-25)
    assert out.loc[0, "SNP_PP_H4"] == np.array(snpid)[keep][np.argmax(snp_l)]


def test_coloc_abf_without_any_eaf_raises():
    import pytest

    from gwaslab_agent.analysis.coloc import _run_coloc_abf_python
    from gwaslab_agent.common.errors import InputError

    table = pd.DataFrame({"SNPID": ["a", "b"], "CHR": 1, "POS": [1000, 1100], "BETA_1": 0.1, "SE_1": 0.02,
                          "BETA_2": 0.1, "SE_2": 0.02, "EAF_1": np.nan})
    with pytest.raises(InputError, match="finite EAF_1"):
        _run_coloc_abf_python(table, loci=table.iloc[[0]], window_kb=100, suffixes=("_1", "_2"),
                              types=("quant", "quant"), ns=(1000, 1000), log=Log(verbose=False))
