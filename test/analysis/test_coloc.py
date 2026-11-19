"""coloc.abf / coloc.susie python backends (no R) on a small locus with coloc 5.2.3 references."""
import numpy as np
import pandas as pd
from _support.susie_case import R_COLOC_ABF, R_COLOC_SUSIE, SNPS, Z2, P, R, Z

from gwaslab.analysis.coloc import _run_coloc_susie_python
from gwaslab.common.log import Log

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
    import gwaslab as gl

    def study(z, se):
        return gl.Sumstats(pd.DataFrame({
            "SNPID": [f"1:{1000 + k}:A:G" for k in range(P)], "CHR": 1, "POS": 1000 + np.arange(P),
            "EA": "G", "NEA": "A", "BETA": z * se, "SE": se, "P": 1e-10}), fmt="gwaslab", verbose=False)

    m = gl.SumstatsMulti([study(Z, 0.01), study(Z2, 0.012)], verbose=False)
    out = m.run_coloc_abf(loci=["1:1005:A:G"], types=["cc", "quant"], sdy=[None, 1.3], verbose=False)
    assert len(out) == 1 and out.loc[0, "nsnps"] == P
    np.testing.assert_allclose(out.loc[0, PP].to_numpy(float), R_COLOC_ABF, rtol=1e-9, atol=1e-25)
