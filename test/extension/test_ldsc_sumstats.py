"""Vendored LDSC ldsc_sumstats: argument checks, duplicate SNP IDs, failed rg rows."""
from __future__ import annotations

import pandas as pd
import pytest

from gwaslab_agent.analysis.ldsc import ARGS
from gwaslab_agent.common.log import Log
from scipy import stats
from gwaslab_agent.extension.ldsc.ldsc_sumstats import _get_rg_table, estimate_rg


def test_rg_argument_lengths_are_checked():
    # upstream wrapped the check in a lazy map() that never ran under Python 3
    args = ARGS(kwargs={"rg": "a,b,c", "intercept_h2": "1,1", "ref_ld_chr": "x/", "w_ld_chr": "x/"})
    with pytest.raises(ValueError, match="--intercept-h2 must have the same number"):
        estimate_rg(pd.DataFrame(), [], args, Log(verbose=False))


class _Hsq:
    tot, tot_se, intercept, intercept_se = 0.2, 0.02, 1.01, 0.01


class _RG:
    rg_ratio, rg_se, z, p = 0.5, 0.1, 5.0, 1e-6
    hsq2 = _Hsq()
    gencov = _Hsq()


def test_failed_phenotype_gets_na_on_the_liability_scale():
    args = ARGS(kwargs={"samp_prev": [0.5, 0.4, 0.3], "pop_prev": [0.1, 0.05, 0.02]})
    table = _get_rg_table(["a", "b", "c"], [_RG(), None], args)[1]
    P, K = 0.4, 0.05  # liability conversion (Lee et al. 2011): K²(1-K)² / (P(1-P) φ(Φ⁻¹(1-K))²)
    c = K**2 * (1 - K)**2 / (P * (1 - P) * stats.norm.pdf(stats.norm.isf(K))**2)
    assert table.loc[0, "h2_liab"] == pytest.approx(0.2 * c, rel=1e-12)
    assert table.loc[0, "h2_liab_se"] == pytest.approx(0.02 * c, rel=1e-12)
    assert table.loc[1, ["rg", "se", "h2_liab", "h2_liab_se", "gcov_int"]].tolist() == ["NA"] * 5
