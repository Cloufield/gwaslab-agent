"""run_susie_rss with the built-in python backend (no R)."""
import numpy as np
import pandas as pd
import pytest
from _support.susie_case import R_PIP, P, R, Z
from _support.susie_case import expected as _expected

_I = np.arange(P)


def test_run_susie_rss_python_backend(tmp_path):
    import gwaslab as gl
    from gwaslab.common.errors import InputError

    snpid = [f"1:{1000 + j}:A:G" for j in range(P)]
    se = np.full(P, 0.01)
    locus = pd.DataFrame({"SNPID": snpid, "CHR": 1, "POS": 1000 + _I, "EA": "G", "NEA": "A",
                          "BETA": Z * se, "SE": se, "Z": Z, "P": 0.5, "N": 10000})
    locus.to_csv(tmp_path / "locus.sumstats", sep="\t", index=False)
    pd.DataFrame(R).to_csv(tmp_path / "locus.ld", sep="\t", header=False, index=False)
    pd.DataFrame([{"SNPID": snpid[5], "LD_R_MATRIX": str(tmp_path / "locus.ld"),
                   "LOCUS_SUMSTATS": str(tmp_path / "locus.sumstats"), "STUDY": "S"}]).to_csv(
        tmp_path / "filelist.tsv", sep="\t", index=False)
    s = gl.Sumstats(locus, fmt="gwaslab", verbose=False)
    out = s.run_susie_rss(filelist=tmp_path / "filelist.tsv", out_dir=tmp_path, verbose=False)
    assert list(out.columns) == ["N_SNP", "PIP", "CREDIBLE_SET_INDEX", "SNPID", "LOCUS", "STUDY", "CHR", "POS"]
    assert len(out) == P
    assert len(list(tmp_path.glob("locus_susie*.pipcs"))) == 1
    assert len(list(tmp_path.glob("locus_susie*.png"))) == 1  # kriging diagnostic, as the R backend
    by_snp = out.set_index("SNPID")
    assert by_snp.loc[snpid[5], "CREDIBLE_SET_INDEX"] == 1
    assert by_snp.loc[snpid[27], "CREDIBLE_SET_INDEX"] == 2
    np.testing.assert_allclose(by_snp.loc[snpid, "PIP"].to_numpy(), _expected(R_PIP), atol=1e-7)
    leads = s.get_cs_lead()
    assert set(leads["SNPID"]) == {snpid[5], snpid[27]}
    with pytest.raises(InputError, match="susie_kwargs"):
        s.run_susie_rss(filelist=tmp_path / "filelist.tsv", susie_args=", coverage=0.9", verbose=False)
