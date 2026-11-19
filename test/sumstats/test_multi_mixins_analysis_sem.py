"""SumstatsMulti.estimate_gcov_by_ldsc and fit_sem against GenomicSEM ldsc() and usermodel()."""
import numpy as np
import pytest
from _support import genomicsem_case as case


def _studies(c):
    import pandas as pd

    import gwaslab as gl

    out = []
    for t in range(case.K):
        keep = np.isfinite(c["z"][:, t])
        df = pd.DataFrame({"SNPID": [f"{a}:{b}:A:G" for a, b in zip(c["chr"][keep], c["bp"][keep])],
                           "rsID": c["snp"][keep], "CHR": c["chr"][keep], "POS": c["bp"][keep],
                           "EA": "G", "NEA": "A", "Z": c["z"][keep, t], "N": c["n"][keep, t]})
        out.append(gl.Sumstats(df, fmt="gwaslab", verbose=False))
    return out


def test_estimate_gcov_by_ldsc_matches_genomicsem(tmp_path):
    import gwaslab as gl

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

    import gwaslab as gl
    from gwaslab.common.errors import InputError

    df = pd.DataFrame({"SNPID": ["1:1:A:G"], "CHR": [1], "POS": [1], "EA": ["G"], "NEA": ["A"], "Z": [1.0]})
    multi = gl.SumstatsMulti([gl.Sumstats(df, fmt="gwaslab", verbose=False) for _ in range(2)],
                             names=["A", "B"], verbose=False)
    with pytest.raises(InputError, match="estimate_gcov_by_ldsc"):
        multi.fit_sem(verbose=False)
