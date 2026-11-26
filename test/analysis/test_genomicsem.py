"""analysis.genomicsem: LD-score reading and the wide-table run (GenomicSEM ldsc() reference)."""
import numpy as np
import pandas as pd
import pytest
from _support import genomicsem_case as case


def test_read_ld_scores_sorted_with_m(tmp_path):
    from gwaslab_agent.analysis.genomicsem import read_ld_scores
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.log import Log

    raw = case.simulate()
    case.write_genomicsem_inputs(tmp_path, raw)
    ld, m = read_ld_scores(str(tmp_path / "ld") + "/@", log=Log(verbose=False))
    assert m == case.R_LDSC_M and len(ld) == case.N_SNP
    assert list(ld.columns) == ["CHR", "SNP", "BP", "L2"]
    assert (np.diff(ld["CHR"] * 10**9 + ld["BP"]) > 0).all()
    with pytest.raises(InputError, match="no LD score files"):
        read_ld_scores(str(tmp_path / "missing") + "/", log=Log(verbose=False))


def test_estimate_gcov_on_wide_table(tmp_path):
    from gwaslab_agent.analysis.genomicsem import _estimate_gcov_by_ldsc
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.log import Log

    raw = case.simulate()
    case.write_genomicsem_inputs(tmp_path, raw)
    c = case.rounded(raw)
    # rows shuffled: the run must restore genome order from the LD scores
    order = np.random.default_rng(1).permutation(case.N_SNP)
    wide = pd.DataFrame({"rsID": c["snp"][order]})
    for t in range(case.K):
        wide[f"Z_{t + 1}"] = c["z"][order, t]
        wide[f"N_{t + 1}"] = c["n"][order, t]
    res, table = _estimate_gcov_by_ldsc(wide, names=case.TRAITS, ref_ld_chr=str(tmp_path / "ld") + "/",
                                        sample_prev=case.SAMPLE_PREV, population_prev=case.POP_PREV,
                                        log=Log(verbose=False))
    np.testing.assert_allclose(res.V, case.R_LDSC_V, rtol=1e-9, atol=1e-16)
    assert list(table.columns) == ["TRAIT_1", "TRAIT_2", "GCOV", "SE", "RG", "RG_SE", "INTERCEPT",
                                   "INTERCEPT_SE", "N_SNP", "N"]
    with pytest.raises(InputError, match="rsID"):
        _estimate_gcov_by_ldsc(wide.drop(columns="rsID"), names=case.TRAITS, ref_ld_chr="x", log=Log(verbose=False))


def test_gcov_round_trip_and_model_errors(tmp_path):
    from types import SimpleNamespace

    import pytest
    from _support import genomicsem_case as case

    from gwaslab_agent.analysis.genomicsem import _fit_sem, read_gcov, write_gcov
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.log import Log

    res = SimpleNamespace(S=case.R_LDSC_S, V=case.R_LDSC_V, I=case.R_LDSC_I, N=case.R_LDSC_N, m=case.R_LDSC_M,
                          S_std=case.R_LDSC_S_STAND, V_std=None)
    write_gcov(res, case.TRAITS, tmp_path / "g.json")
    s, v, _, names = read_gcov(tmp_path / "g.json")
    assert names == case.TRAITS and np.array_equal(s, case.R_LDSC_S) and np.array_equal(v, case.R_LDSC_V)
    (tmp_path / "x.json").write_text("{}")
    with pytest.raises(InputError, match="not a gwaslab covariance"):
        read_gcov(tmp_path / "x.json")
    log = Log(verbose=False)
    with pytest.raises(InputError, match="model:"):
        _fit_sem(s, v, names, "F1 =~ T1 + T9", log=log)
    with pytest.raises(InputError, match="cannot be model variables"):
        _fit_sem(s, v, ["T 1", "T2", "T3", "T4"], None, log=log)
    table, fit = _fit_sem(s, v, names, None, log=log)
    assert table["OP"].tolist()[:4] == ["=~"] * 4 and fit["df"] == 2


def test_sem_gwas_input_errors():
    import pandas as pd
    import pytest
    from _support import genomicsem_case as case

    from gwaslab_agent.analysis.genomicsem import _run_sem_gwas
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.log import Log

    t = pd.DataFrame({"SNPID": ["a", "b"], "CHR": [1, 1], "POS": [1, 2], "EA": ["A", "A"], "NEA": ["G", "G"]})
    for i in range(1, 5):
        t[f"BETA_{i}"], t[f"SE_{i}"], t[f"P_{i}"], t[f"N_{i}"] = [0.01, -0.02], [0.01, 0.01], [0.3, 0.05], [1e4, 1e4]
    kw = {"s": case.R_LDSC_S, "v": case.R_LDSC_V, "i": case.R_LDSC_I, "names": case.TRAITS,
          "kinds": ["continuous"] * 4, "log": Log(verbose=False)}
    with pytest.raises(InputError, match="allele frequencies"):
        _run_sem_gwas(t, **kw)
    t["EAF_1"] = [0.3, 0.4]
    out = _run_sem_gwas(t, **kw)
    assert list(out["SNPID"]) == ["a", "b"] and out["CONVERGED"].all() and (out["Q_SNP_DF"] == 3).all()
    with pytest.raises(InputError, match="does not use SNP"):
        _run_sem_gwas(t, model="F1 =~ T1 + T2 + T3 + T4", **kw)
    with pytest.raises(InputError, match="not a parameter"):
        _run_sem_gwas(t, model="F1 =~ T1 + T2 + T3 + T4\nF1 ~ SNP", parameter="F2~SNP", **kw)
