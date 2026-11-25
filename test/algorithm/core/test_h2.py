"""Known case-control allele-frequency examples for the liability calculation."""

import numpy as np
import pytest

from gwaslab.algorithm.core.h2 import population_allele_frequency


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
