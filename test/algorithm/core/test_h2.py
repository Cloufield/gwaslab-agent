"""Heritability scale conversion, h2 P values, per-SNP R² and case-control allele frequencies.

Expected values are worked by hand or written with SciPy's normal distribution.
"""

import numpy as np
import pytest
from scipy.stats import norm

from gwaslab_agent.algorithm.core.h2 import (
    h2_obs_to_liab,
    h2_se_to_p,
    per_snp_r2_from_se,
    per_snp_r2_quantitative,
    population_allele_frequency,
)


@pytest.mark.parametrize("log_or", [0, 2.2e-16, 1e-13, -1e-13])
def test_population_frequency_near_unit_odds_ratio(log_or):
    for af in (0.0001, 0.1):
        assert population_allele_frequency(af, 0.95, np.exp(log_or), 0.1) == pytest.approx(af, rel=1e-12, abs=0)


@pytest.mark.parametrize("case_af,control_af", [(2e-10, 5e-11), (0.1, 0.72), (0.4, 0.2)])
def test_population_frequency_reconstructs_known_case_control_table(case_af, control_af):
    case_fraction, prevalence = 0.95, 0.1
    pooled = case_fraction * case_af + (1 - case_fraction) * control_af
    odds_ratio = (case_af * (1 - control_af)) / (control_af * (1 - case_af))
    expected = prevalence * case_af + (1 - prevalence) * control_af
    assert population_allele_frequency(pooled, case_fraction, odds_ratio, prevalence) == pytest.approx(
        expected, rel=1e-12, abs=0)


# Liability-scale conversion and the h2 P value (docs_build/calculations/heritability-scale.md).


def test_h2_liability_page_example():
    # K = P = 0.5: threshold 0, phi(0)^2 = 1/(2 pi), multiplier 0.0625 / (0.25 / (2 pi)) = pi / 2.
    h2, se = h2_obs_to_liab(0.2, 0.5, 0.5, se_obs=0.05)
    assert h2 == pytest.approx(0.2 * np.pi / 2, rel=1e-12)
    assert se == pytest.approx(0.05 * np.pi / 2, rel=1e-12)
    assert (round(h2, 6), round(se, 6)) == (0.314159, 0.07854)


def test_h2_liability_general_prevalences():
    k, p = 0.1, 0.3
    t = norm.ppf(1 - k)
    multiplier = k ** 2 * (1 - k) ** 2 / (p * (1 - p) * norm.pdf(t) ** 2)
    assert h2_obs_to_liab(0.12, p, k) == pytest.approx(0.12 * multiplier, rel=1e-12)


def test_h2_liability_missing_and_invalid_prevalences():
    assert h2_obs_to_liab(0.2, np.nan, np.nan, se_obs=0.05) == 0.2
    for p_sample, k_pop in [(np.nan, 0.1), (0.3, np.nan)]:
        with pytest.raises(ValueError, match="both"):
            h2_obs_to_liab(0.2, p_sample, k_pop)
    for k_pop in (0.0, 1.0, -0.1):
        with pytest.raises(ValueError, match="k_pop"):
            h2_obs_to_liab(0.2, 0.3, k_pop)
    for p_sample in (0.0, 1.0, 1.5):
        with pytest.raises(ValueError, match="p_sample"):
            h2_obs_to_liab(0.2, p_sample, 0.1)


def test_h2_se_to_p_is_one_sided_for_positive_h2():
    # maintainer decision 2026-11-26: H1 is h2 > 0, P = 1 - Phi(h2 / se)
    import math
    upper = 0.5 * math.erfc(4 / math.sqrt(2))  # 1 - Phi(4) = 3.16712e-5
    assert h2_se_to_p(0.2, 0.05) == pytest.approx(upper, rel=1e-12)
    assert h2_se_to_p(0.2, 0.05) == pytest.approx(3.16712e-5, rel=1e-5)
    assert h2_se_to_p(-0.2, 0.05) == pytest.approx(1 - upper, rel=1e-12)  # 0.9999683
    assert h2_se_to_p(0.0, 0.05) == pytest.approx(0.5, rel=1e-12)


@pytest.mark.parametrize("se", [0.0, -0.05, np.nan, np.inf])
def test_h2_se_to_p_invalid_se_is_nan(se):
    assert np.isnan(h2_se_to_p(0.2, se))


def test_per_snp_r2_core_page_examples():
    # 2 * 0.2^2 * 0.25 * 0.75 = 0.015; from SE: 0.04 / (0.04 + 100 * 0.05^2) = 0.04 / 0.29.
    np.testing.assert_allclose(per_snp_r2_quantitative([0.2, -0.2], [0.25, 0.25], 1.0), [0.015, 0.015], rtol=1e-12)
    np.testing.assert_allclose(per_snp_r2_quantitative([0.2], [0.25], 0.5), [0.03], rtol=1e-12)
    np.testing.assert_allclose(per_snp_r2_from_se([0.2], [0.05], [100], [0.25]), [0.04 / 0.29], rtol=1e-12)
    # The genotype variance cancels from the SE-based estimate at any polymorphic frequency.
    np.testing.assert_allclose(per_snp_r2_from_se([0.2], [0.05], [100], [0.01]), [0.04 / 0.29], rtol=1e-12)


def test_per_snp_r2_monomorphic():
    with np.errstate(invalid="ignore"):
        out = per_snp_r2_from_se([0.2, 0.2], [0.05, 0.05], [100, 100], [0.0, 1.0])
    assert np.isnan(out).all()
    assert per_snp_r2_quantitative([0.2], [0.0], 1.0).tolist() == [0.0]
