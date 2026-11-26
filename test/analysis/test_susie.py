"""run_susie_rss with the built-in python backend (no R)."""
import numpy as np
import pandas as pd
import pytest
from _support.susie_case import R_PIP, P, R, Z
from _support.susie_case import expected as _expected

_I = np.arange(P)


def test_run_susie_rss_python_backend(tmp_path):
    import gwaslab_agent as gl
    from gwaslab_agent.common.errors import InputError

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


def _susie_inputs(tmp_path, locus):
    snpid = locus["SNPID"].tolist()
    locus.to_csv(tmp_path / "locus.sumstats", sep="\t", index=False)
    pd.DataFrame(R).to_csv(tmp_path / "locus.ld", sep="\t", header=False, index=False)
    pd.DataFrame([{"SNPID": snpid[5], "LD_R_MATRIX": str(tmp_path / "locus.ld"),
                   "LOCUS_SUMSTATS": str(tmp_path / "locus.sumstats"), "STUDY": "S"}]).to_csv(
        tmp_path / "filelist.tsv", sep="\t", index=False)
    return tmp_path / "filelist.tsv"


def _susie_locus(**columns):
    se = np.full(P, 0.01)
    return pd.DataFrame({"SNPID": [f"1:{1000 + j}:A:G" for j in range(P)], "CHR": 1, "POS": 1000 + _I,
                         "EA": "G", "NEA": "A", "BETA": Z * se, "SE": se, "P": 0.5, **columns})


@pytest.mark.parametrize("columns", [{}, {"N": np.nan}], ids=["no-N", "all-NaN-N"])
def test_run_susie_rss_without_sample_size(tmp_path, columns):
    import gwaslab_agent as gl
    from gwaslab_agent.common.errors import InputError

    locus = _susie_locus(**columns)
    s = gl.Sumstats(locus, fmt="gwaslab", verbose=False)
    with pytest.raises(InputError, match="no N"):
        s.run_susie_rss(filelist=_susie_inputs(tmp_path, locus), out_dir=tmp_path, verbose=False)


def test_run_susie_rss_mean_of_non_missing_n(tmp_path):
    import gwaslab_agent as gl

    # Mean of the non-missing N is 10000, as in the reference case.
    locus = _susie_locus(N=np.where(_I % 2 == 0, 9000.0, 11000.0))
    locus.loc[[0, 1], "N"] = np.nan
    s = gl.Sumstats(locus, fmt="gwaslab", verbose=False)
    out = s.run_susie_rss(filelist=_susie_inputs(tmp_path, locus), out_dir=tmp_path, delete=True, verbose=False)
    np.testing.assert_allclose(out.set_index("SNPID").loc[locus["SNPID"], "PIP"].to_numpy(), _expected(R_PIP),
                               atol=1e-7)


def test_run_susie_rss_rejects_non_finite_beta(tmp_path):
    import gwaslab_agent as gl
    from gwaslab_agent.common.errors import InputError

    locus = _susie_locus(N=10000)
    locus.loc[3, "BETA"] = np.nan
    s = gl.Sumstats(locus, fmt="gwaslab", verbose=False)
    with pytest.raises(InputError, match="non-finite BETA/SE"):
        s.run_susie_rss(filelist=_susie_inputs(tmp_path, locus), out_dir=tmp_path, verbose=False)


def test_get_cs_lead_tie_keeps_table_order(tmp_path):
    import gwaslab_agent as gl

    # Enough rows for pandas' default quicksort to reorder ties; the stable sort keeps
    # the first row of each tie.
    n = 40
    pipcs = pd.DataFrame({"SNPID": [f"v{i}" for i in range(n)], "STUDY": "S", "LOCUS": "L",
                          "CREDIBLE_SET_INDEX": [1] * 20 + [2] * 20,
                          "PIP": [0.3] * 20 + [0.1] * 20, "CHR": 1, "POS": np.arange(n) + 1})
    pipcs.loc[[7, 12], "PIP"] = 0.4  # tie inside set 1
    pipcs.loc[[33, 21], "PIP"] = 0.2  # tie inside set 2: row 21 comes first
    path = tmp_path / "pipcs.tsv"
    pipcs.to_csv(path, sep="\t", index=False)
    s = gl.Sumstats(pipcs[["SNPID", "CHR", "POS"]].assign(EA="G", NEA="A", P=0.5), fmt="gwaslab", verbose=False)
    leads = s.get_cs_lead(pipcs=path).sort_values("CREDIBLE_SET_INDEX")
    assert leads["SNPID"].tolist() == ["v7", "v21"]
