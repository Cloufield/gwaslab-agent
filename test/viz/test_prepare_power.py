"""prepare.power: power curves against closed forms (scipy) and the documented example."""

import numpy as np
import pytest
from scipy import optimize, stats

from gwaslab_agent.viz.prepare.power import power_curves, power_x_curves


def test_power_x_quantitative_matches_ncx2():
    # quantitative, phenotype variance 1: ncp = 2 N p (1 - p) beta^2, power = ncx2.sf(chi2.isf(alpha))
    sig = 5e-8
    x = power_x_curves(binary=False, x="n", values={"beta": [0.05], "maf": [0.3], "sig_level": [sig]},
                       x_range=(1000, 50000), n_points=5)
    expected = stats.ncx2.sf(stats.chi2.isf(sig, 1), 1, 2 * x["X"] * 0.3 * 0.7 * 0.05 ** 2)
    np.testing.assert_allclose(x["X"], np.linspace(1000, 50000, 5))
    np.testing.assert_allclose(x["POWER"], expected, rtol=1e-8)


def test_power_x_binary_docs_example():
    # docs_build/calculations/statistical-power.md: OR 1.5, EAF 0.1, 1000 cases, 2000 controls,
    # prevalence 0.3, alpha 5e-8 -> 15.20%
    xb = power_x_curves(binary=True, x="n_case",
                        values={"beta": [np.log(1.5)], "maf": [0.1], "sig_level": [5e-8],
                                "n_control": [2000], "prevalence": [0.3]},
                        x_range=(1000, 3000), n_points=3)
    assert xb["POWER"].iloc[0] == pytest.approx(0.1520, abs=5e-5)


def test_trumpet_contour_matches_closed_form():
    # beta at power 0.8: ncp solves ncx2.sf(c, 1, ncp) = 0.8; beta = sqrt(ncp / (2 N p (1 - p)))
    n, sig = 10000, 5e-8
    c = stats.chi2.isf(sig, 1)
    ncp = optimize.brentq(lambda lam: stats.ncx2.sf(c, 1, lam) - 0.8, 1e-6, 500, xtol=1e-12)
    res = power_curves(binary=False, values={"power": [0.8], "sig_level": [sig], "n": [n]}).dropna()
    assert len(res) > 100
    expected = np.sqrt(ncp / (2 * n * res["MAF"] * (1 - res["MAF"])))
    np.testing.assert_allclose(res["BETA"], expected, rtol=1e-3)
