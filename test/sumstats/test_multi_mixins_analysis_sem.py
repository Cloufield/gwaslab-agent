"""SumstatsMulti.estimate_gcov_by_ldsc and fit_sem against GenomicSEM ldsc() and usermodel()."""
import numpy as np
import pytest
from _support import genomicsem_case as case


def _studies(c):
    import pandas as pd

    import gwaslab_agent as gl

    out = []
    for t in range(case.K):
        keep = np.isfinite(c["z"][:, t])
        df = pd.DataFrame({"SNPID": [f"{a}:{b}:A:G" for a, b in zip(c["chr"][keep], c["bp"][keep])],
                           "rsID": c["snp"][keep], "CHR": c["chr"][keep], "POS": c["bp"][keep],
                           "EA": "G", "NEA": "A", "Z": c["z"][keep, t], "N": c["n"][keep, t]})
        out.append(gl.Sumstats(df, fmt="gwaslab", verbose=False))
    return out


def test_estimate_gcov_by_ldsc_matches_genomicsem(tmp_path):
    import gwaslab_agent as gl

    raw = case.simulate()
    case.write_genomicsem_inputs(tmp_path, raw)
    multi = gl.SumstatsMulti(_studies(case.rounded(raw)), names=case.TRAITS, verbose=False)
    nan = float("nan")
    table = multi.estimate_gcov_by_ldsc(ref_ld_chr=str(tmp_path / "ld") + "/", get_hm3=False,
                                        sample_prevalences=[nan, 0.5, nan, nan],
                                        population_prevalences=[nan, 0.1, nan, nan],
                                        save_gcov=tmp_path / "gcov.json", verbose=False)
    g = multi.gcov
    np.testing.assert_allclose(g.S, case.R_LDSC_S, rtol=1e-10, atol=1e-14)
    np.testing.assert_allclose(g.V, case.R_LDSC_V, rtol=1e-9, atol=1e-16)
    np.testing.assert_allclose(g.I, case.R_LDSC_I, rtol=1e-9, atol=1e-13)
    assert len(table) == 10
    h2 = table[table["TRAIT_1"] == table["TRAIT_2"]].set_index("TRAIT_1")
    np.testing.assert_allclose(h2.loc[case.TRAITS, "GCOV"], np.diag(case.R_LDSC_S), rtol=1e-10)
    rg = table.set_index(["TRAIT_1", "TRAIT_2"]).loc[("T1", "T2"), "RG"]
    assert abs(rg - case.R_LDSC_S_STAND[1, 0]) < 1e-12

    # sumstats -> S, V -> one common factor, as GenomicSEM commonfactor()/usermodel()
    sem = multi.fit_sem(verbose=False)
    ref = np.array([r[3:5] for r in case.R_SEM["one"]["rows"][:8]], dtype=float)
    np.testing.assert_allclose(sem[["EST", "SE"]].to_numpy()[:8], ref, rtol=2e-6, atol=1e-7)
    assert list(sem.columns) == ["LHS", "OP", "RHS", "EST", "SE", "STD_GENOTYPE", "STD_GENOTYPE_SE", "STD_ALL", "P"]
    assert multi.sem_fit["df"] == 2 and abs(multi.sem_fit["chisq"] - case.R_SEM["one"]["fit"][0]) < 1e-5

    # the saved covariance structure gives the same fit
    again = multi.fit_sem(case.R_SEM_MODELS["ghost"], gcov=tmp_path / "gcov.json", verbose=False)
    ghost = again.set_index("LHS").loc[["ind", "tot"], ["EST", "SE"]].to_numpy()
    np.testing.assert_allclose(ghost, [r[3:5] for r in case.R_SEM["ghost"]["rows"][9:11]], rtol=2e-6)


def test_fit_sem_needs_a_covariance_matrix():
    import pandas as pd

    import gwaslab_agent as gl
    from gwaslab_agent.common.errors import InputError

    df = pd.DataFrame({"SNPID": ["1:1:A:G"], "CHR": [1], "POS": [1], "EA": ["G"], "NEA": ["A"], "Z": [1.0]})
    multi = gl.SumstatsMulti([gl.Sumstats(df, fmt="gwaslab", verbose=False) for _ in range(2)],
                             names=["A", "B"], verbose=False)
    with pytest.raises(InputError, match="estimate_gcov_by_ldsc"):
        multi.fit_sem(verbose=False)


def _gwas_studies(g):
    import pandas as pd

    import gwaslab_agent as gl

    out = []
    for t in range(case.K):
        keep = np.isfinite(g["beta"][:, t])
        df = pd.DataFrame({"SNPID": [f"{c}:{p}:{a}:{b}" for c, p, a, b in zip(g["chr"], g["bp"], g["a2"], g["a1"])],
                           "rsID": g["snp"], "CHR": g["chr"], "POS": g["bp"], "EA": g["a1"], "NEA": g["a2"],
                           "EAF": g["maf"], "BETA": g["beta"][:, t], "SE": g["se"][:, t], "P": g["p"][:, t],
                           "N": g["n"][:, t]})[keep]
        out.append(gl.Sumstats(df, fmt="gwaslab", verbose=False))
    return out


def test_run_sem_gwas_matches_genomicsem(tmp_path):
    from types import SimpleNamespace

    import gwaslab_agent as gl
    from gwaslab_agent.analysis.genomicsem import write_gcov

    g = case.simulate_gwas()
    write_gcov(SimpleNamespace(S=case.R_LDSC_S, V=case.R_LDSC_V, I=case.R_LDSC_I, N=case.R_LDSC_N, m=case.R_LDSC_M,
                               S_std=None, V_std=None), case.TRAITS, tmp_path / "gcov.json")
    multi = gl.SumstatsMulti(_gwas_studies(g), names=case.TRAITS, verbose=False)
    kinds = case.GWAS_TYPES
    cf = multi.run_sem_gwas(gcov=tmp_path / "gcov.json", trait_types=kinds, verbose=False).data
    cf = cf.set_index("rsID").loc[list(case.R_GWAS_SNPS)]
    np.testing.assert_allclose(cf["BETA"], case.R_CF_GWAS[:, 0], rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(cf["SE"], case.R_CF_GWAS[:, 1], rtol=1e-6)
    np.testing.assert_allclose(cf["Q_SNP"], case.R_CF_GWAS[:, 2], rtol=1e-5)
    assert (cf["Q_SNP_DF"] == 3).all() and cf["CONVERGED"].all() and cf["NEGATIVE_VARIANCE"].dtype == bool

    model = "F1 =~ NA*T1 + T2 + T3 + T4\nF1 ~~ 1*F1\nF1 ~ SNP"
    u = multi.run_sem_gwas(model, gcov=tmp_path / "gcov.json", trait_types=kinds, verbose=False).data
    u = u.set_index("rsID").loc[list(case.R_GWAS_SNPS)]
    np.testing.assert_allclose(u[["BETA", "SE", "Q_SNP", "CHISQ_MODEL"]].to_numpy(), case.R_USER_GWAS,
                               rtol=1e-5, atol=1e-7)
    assert (u["DF_MODEL"] == 9).all()

    closed = multi.run_sem_gwas(analytic=True, gcov=tmp_path / "gcov.json", trait_types=kinds,
                                batch_size=23, verbose=False).data
    closed = closed.set_index("rsID").loc[["rsg1", "rsg11", "rsg21"]]
    # GenomicSEM::userGWAS(analytic=TRUE) with marker loading 1 and the same converted effects.
    ref = [[-0.0257965813331383, 0.00418858070729937, 3.24601541676830],
           [0.0196084282838698, 0.00508586444731637, 3.33521508914803],
           [-0.00371434895657707, 0.00417803690196192, 1.94645837637717]]
    np.testing.assert_allclose(closed[["BETA", "SE", "Q_SNP"]].to_numpy(), ref, rtol=1e-7)
    assert (closed["Q_SNP_DF"] == 3).all() and closed["CONVERGED"].all()


def _gcov_multi(tmp_path, s, v, names):
    from types import SimpleNamespace

    import pandas as pd

    import gwaslab_agent as gl
    from gwaslab_agent.analysis.genomicsem import write_gcov

    k = len(names)
    write_gcov(SimpleNamespace(S=s, V=v, I=np.eye(k), N=np.ones(k * (k + 1) // 2), m=1e6, S_std=None, V_std=None),
               names, tmp_path / "gcov.json")
    df = pd.DataFrame({"SNPID": ["1:1:A:G"], "CHR": [1], "POS": [1], "EA": ["G"], "NEA": ["A"], "Z": [1.0]})
    return gl.SumstatsMulti([gl.Sumstats(df, fmt="gwaslab", verbose=False) for _ in range(2)],
                            names=["S1", "S2"], verbose=False)


def test_estimate_qtrait_matches_genomicsem(tmp_path):
    from gwaslab_agent.common.errors import InputError

    s, v = case.qtrait_case()
    multi = _gcov_multi(tmp_path, s, v, case.QTRAIT_NAMES)
    table = multi.estimate_qtrait(indicators=list("ABCDE"), gcov=tmp_path / "gcov.json", out=tmp_path / "q.tsv",
                                  verbose=False, **case.R_QTRAIT_KW)
    assert table["TRAIT"].tolist() == ["X", "Y", "Z"]  # every study that is not an indicator
    assert table["UNCONSTRAINED_PATHS"].tolist() == [case.R_QTRAIT[t][3] for t in "XYZ"]
    np.testing.assert_allclose(table["RG_CPM"], [case.R_QTRAIT[t][0][0] for t in "XYZ"], rtol=1e-5)
    assert (tmp_path / "q.tsv").exists()
    with pytest.raises(InputError, match="at least three"):
        multi.estimate_qtrait(indicators=["A", "B"], gcov=tmp_path / "gcov.json", verbose=False)
    with pytest.raises(InputError, match="not studies"):
        multi.estimate_qtrait(indicators=list("ABC"), traits=["W"], gcov=tmp_path / "gcov.json", verbose=False)
    with pytest.raises(InputError, match="not indicators"):
        multi.estimate_qtrait(indicators=list("ABC"), traits=["A"], gcov=tmp_path / "gcov.json", verbose=False)


def test_fit_sem_reports_q_factor(tmp_path):
    s, v = case.qfactor_case()
    multi = _gcov_multi(tmp_path, s, v, case.QFACTOR_NAMES)
    multi.fit_sem(case.R_QFACTOR_MODELS[0], gcov=tmp_path / "gcov.json", verbose=False)
    q = multi.sem_fit["Q_Factor"]
    assert list(q.columns) == ["FACTOR_1", "FACTOR_2", "Q", "Q_DF", "P"]
    np.testing.assert_allclose(q["Q"], [r[2] for r in case.R_QFACTOR[0]], rtol=1e-5)
