"""Regression reference values from test/_support/prs_reference.R (R 4.3.3)."""

import numpy as np
import pytest

from gwaslab_agent.algorithm.core.prs import fit_prs_model, prs_liability_r2, prs_model_r2, prs_roc

pytestmark = pytest.mark.extra("statsmodels")


def test_models_match_r_lm_and_glm():
    i = np.arange(1, 61)
    x, age = i * 17 % 61, i * 13 % 31
    base = np.column_stack([np.ones(len(i)), age])
    full = np.column_stack([base, x])
    height = 80 + 2*x + age + (i*7 % 19)
    case = (i*11 % 29 + x/7 > 18).astype(float)
    q0, q = [fit_prs_model(height, design, binary=False) for design in (base, full)]
    assert q.params[-1] == pytest.approx(2.0066395899948377)
    assert q.conf_int()[-1] == pytest.approx([1.9239948739127444, 2.0892843060769311])
    assert q.rsquared - q0.rsquared == pytest.approx(0.9054805742907557)
    b0, b = [fit_prs_model(case, design, binary=True) for design in (base, full)]
    assert np.exp(b.params[-1]) == pytest.approx(1.02616564703299962)
    assert np.exp(b.conf_int()[-1]) == pytest.approx([0.9951372051079852, 1.058161557768699])
    delta = prs_model_r2(b, binary=True) - prs_model_r2(b0, binary=True)
    assert delta == pytest.approx(0.06108632355772608)
    assert prs_roc(case, b0.predict())[2] == pytest.approx(0.55388888888888921)
    assert prs_roc(case, b.predict())[2] == pytest.approx(0.64111111111111085)
    # P=K=0.5 removes the ascertainment correction.
    y = np.array([1., 0., 1., 0.])
    design = np.column_stack([np.ones(4), np.arange(4.)])
    assert prs_liability_r2(y, design, .5) == pytest.approx(.2 * np.pi / 2)
    assert prs_liability_r2(y, design, .1) == pytest.approx(.22926197289744443)


def test_tied_predictions():
    fpr, tpr, auc = prs_roc([0, 1, 0, 1], [1, 1, 1, 1])
    assert list(fpr) == list(tpr) == [0, 1]
    assert auc == .5
