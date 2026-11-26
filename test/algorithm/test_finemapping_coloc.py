"""coloc.abf / coloc.susie numpy ports against coloc 5.2.3 reference values."""
import numpy as np
import pytest
from _support.susie_case import R_COLOC_ABF, R_COLOC_SUSIE, SNPS, Z2, R, Z

from gwaslab_agent.algorithm.finemapping.coloc import (
    coloc_abf,
    coloc_bf_bf,
    coloc_susie,
    combine_abf,
    logbf_to_pp,
    runsusie,
    sdy_est,
)

PP = ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"]


def test_coloc_abf_matches_r():
    res = coloc_abf(Z * 0.01, np.full(40, 0.01 ** 2), Z2 * 0.012, np.full(40, 0.012 ** 2),
                    type1="cc", type2="quant", sdY2=1.3)
    np.testing.assert_allclose(res.pp, R_COLOC_ABF, rtol=1e-9, atol=1e-25)
    assert res.nsnps == 40
    assert res.snp_pp_h4.sum() == pytest.approx(1.0)


def test_coloc_susie_matches_r():
    f1 = runsusie(Z, R, 10000)
    f2 = runsusie(Z2, R, 7000)
    rows = coloc_susie(f1, f2, SNPS, SNPS)
    assert [(r["hit1"], r["hit2"], r["idx1"], r["idx2"]) for r in rows] == \
        [(e[0], e[1], e[7], e[8]) for e in R_COLOC_SUSIE]
    got = np.array([[r[k] for k in PP] for r in rows])
    np.testing.assert_allclose(got, np.array([e[2:7] for e in R_COLOC_SUSIE]), rtol=1e-6, atol=1e-12)


def test_coloc_susie_without_credible_set_is_empty():
    f1 = runsusie(Z, R, 10000)
    f0 = runsusie(np.zeros(40), R, 10000)
    assert coloc_susie(f1, f0, SNPS, SNPS) == []


def test_combine_abf_sums_to_one_and_prefers_h4_for_shared_signal():
    l = np.array([0.0, 10.0, 0.0])
    pp = combine_abf(l, l, 1e-4, 1e-4, 1e-5)
    assert pp.sum() == pytest.approx(1.0)
    assert np.argmax(pp) == 4


def test_bf_bf_no_shared_snps_and_trimming():
    bf = np.array([[0.0, 5.0, 0.0]])
    assert coloc_bf_bf(bf, bf, ["a", "b", "c"], ["x", "y", "z"]) == []
    # trait 2 lacks SNP b. coloc 5.2.3 treats the last column as null, so a weak signal on b
    # is kept (null mass counts as overlap) and a strong one is trimmed to H0 only.
    weak = coloc_bf_bf(np.array([[0.0, 9.0, 0.0, 0.0]]), np.array([[0.0, 0.0, 9.0]]), list("abcd"), list("acd"))
    assert (weak[0]["hit1"], weak[0]["hit2"]) == ("a", "d")
    np.testing.assert_allclose([weak[0][k] for k in PP], [0.540103811409248, 0.000162031143422775,
                               0.437758672107531, 8.75517344215063e-05, 0.0218879336053765], rtol=1e-12)
    strong = coloc_bf_bf(np.array([[0.0, 20.0, 0.0, 0.0]]), np.array([[0.0, 0.0, 9.0]]), list("abcd"), list("acd"))
    assert strong[0]["hit1"] == "b" and np.isnan(strong[0]["PP.H4.abf"])
    assert strong[0]["PP.H0.abf"] == pytest.approx(0.0, abs=1e-15)


def test_logbf_to_pp_rows_sum_to_one():
    pp = logbf_to_pp(np.array([[1.0, 2.0, 0.0], [0.0, 0.0, 0.0]]), 1e-4, last_is_null=False)
    np.testing.assert_allclose(pp.sum(axis=1), 1.0)


def test_sdy_est_recovers_sd():
    maf = np.linspace(0.05, 0.5, 50)
    n = 5000
    varbeta = 1.7 ** 2 / (2 * n * maf * (1 - maf))
    assert sdy_est(varbeta, maf, n) == pytest.approx(1.7)


def test_quant_without_sdy_needs_maf():
    with pytest.raises(ValueError, match="sdY"):
        coloc_abf(Z, np.ones(40), Z2, np.ones(40), type1="quant")
