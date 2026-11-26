"""Regression and discrimination statistics for individual-level polygenic scores."""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np

from gwaslab_agent.algorithm.core.h2 import _liability_terms


def fit_prs_model(outcome: np.ndarray, design: np.ndarray, *, binary: bool) -> Any:
    r"""Fit an unpenalized model with an intercept supplied in the design matrix.

    Parameters
    ----------
    outcome : array_like
        Observed quantitative values or binary 0/1 outcomes.
    design : array_like
        Full-rank predictor matrix including the intercept.
    binary : bool
        Fit logistic regression for a binary trait and OLS otherwise.

    Returns
    -------
    RegressionResultsWrapper
        Fitted model providing predictions, coefficients and their uncertainty.

    Notes
    -----
    $$
    \eta_{B,i}=\alpha+C_i^\top\gamma,\qquad
    \eta_{F,i}=\alpha'+C_i^\top\gamma'+\beta x_i.
    $$

    Both models include an intercept. The full model refits all coefficients
    and adds one score. With no covariates, the baseline is intercept-only.
    For quantitative traits, the fitted conditional mean is $\eta_i$ and OLS estimates the change in
    phenotype per unit of $x$. For binary traits, the fitted case probability is $1/(1+e^{-\eta_i})$
    and the adjusted odds ratio per unit is $e^{\hat\beta}$.

    The 95% coefficient interval is $\hat\beta\pm c\,\mathrm{SE}(\hat\beta)$.
    OLS uses the 0.975 Student quantile with residual degrees of freedom.
    Logistic regression uses the 0.975 standard normal quantile. Binary
    results exponentiate both endpoints for the OR interval. `BETA` and
    `SE` stay on the coefficient scale. `P` tests a zero coefficient
    using the corresponding two-sided test.

    References
    ----------
    [statsmodels, coefficient confidence intervals](https://www.statsmodels.org/v0.14.4/generated/statsmodels.discrete.discrete_model.LogitResults.conf_int.html).
    """
    import statsmodels.api as sm
    from statsmodels.tools.sm_exceptions import (
        ConvergenceWarning,
        PerfectSeparationWarning,
    )

    y = np.asarray(outcome, dtype=float)
    x = np.asarray(design, dtype=float)
    if not len(y) or not np.isfinite(y).all() or not np.isfinite(x).all():
        raise ValueError("Model requires finite outcomes and predictors")
    if len(np.unique(y)) < 2:
        raise ValueError("Outcome has only one observed value in the analysis sample")
    if len(y) <= x.shape[1] or np.linalg.matrix_rank(x) < x.shape[1]:
        raise ValueError("Design matrix is rank deficient or has no residual degrees of freedom")
    if not binary:
        return sm.OLS(y, x).fit()
    if not np.isin(y, [0, 1]).all():
        raise ValueError("Binary outcomes must be encoded as zero or one")
    with warnings.catch_warnings():
        warnings.simplefilter("error", (ConvergenceWarning, PerfectSeparationWarning, RuntimeWarning))
        try:
            fit = sm.Logit(y, x).fit(disp=False, maxiter=100)
        except (Warning, np.linalg.LinAlgError) as exc:
            raise ValueError("Logistic fit failed; check separation and collinear predictors") from exc
    linear = x @ fit.params
    if linear[y == 1].min() > linear[y == 0].max():
        raise ValueError("Complete separation in logistic model")
    if not np.isfinite(fit.bse).all():
        raise ValueError("Logistic fit has undefined standard errors; check separation")
    return fit


def prs_roc(outcome: np.ndarray, predictions: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    r"""Return empirical FPR, TPR and trapezoidal AUC, grouping equal predictions.

    Parameters
    ----------
    outcome : array_like
        Observed class labels, with one denoting a case.
    predictions : array_like
        Fitted probabilities in the same sample order.

    Returns
    -------
    tuple
        False positive rates, true positive rates and area under the curve.

    Notes
    -----
    $$
    \mathrm{AUC}=\sum_{k=1}^{m}(\mathrm{FPR}_k-\mathrm{FPR}_{k-1})
        \frac{\mathrm{TPR}_k+\mathrm{TPR}_{k-1}}{2}.
    $$

    In each fitted logistic model, lower the threshold on predicted case
    probability from above the largest value and include tied predictions
    together. TPR is the fraction of cases above or at the threshold and FPR
    is the fraction of controls above or at it. The ROC starts at $(0,0)$ and
    ends at $(1,1)$. A tied case–control pair contributes half credit to AUC.
    `DELTA_AUC` is full minus baseline AUC on the fitting sample. The plot reads the coordinates in the ROC table.
    Their area gives the AUC reported in the metrics table.

    References
    ----------
    [Robin et al. (2011), empirical ROC curves and trapezoidal AUC](https://doi.org/10.1186/1471-2105-12-77).
    """
    y = np.asarray(outcome, dtype=float)
    probabilities = np.asarray(predictions, dtype=float)
    if (y.ndim != 1 or probabilities.shape != y.shape or not np.isfinite(probabilities).all()
            or not np.array_equal(np.unique(y), [0, 1])):
        raise ValueError("ROC requires aligned finite predictions and both binary classes")
    order = np.argsort(-probabilities, kind="stable")
    last = np.r_[np.diff(probabilities[order]) != 0, True]
    positives = np.cumsum(y[order])[last]
    negatives = np.cumsum(1 - y[order])[last]
    tpr = np.r_[0., positives / positives[-1]]
    fpr = np.r_[0., negatives / negatives[-1]]
    auc = np.sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2)
    return fpr, tpr, float(auc)


def prs_model_r2(fit: Any, *, binary: bool) -> float:
    r"""Return ordinary or Nagelkerke R-squared relative to an intercept-only fit.

    Parameters
    ----------
    fit : RegressionResultsWrapper
        Fitted OLS or logistic model.
    binary : bool
        Use Nagelkerke pseudo-R² for logistic regression.

    Returns
    -------
    float
        Coefficient of determination on the chosen scale.

    Notes
    -----
    $$
    R^2_{\rm OLS}=1-\frac{\sum_i(y_i-\hat y_i)^2}{\sum_i(y_i-\bar y)^2},
    \qquad
    R^2_{\rm Nag}=\frac{1-\exp[2(\ell_I-\ell_M)/n]}{1-\exp(2\ell_I/n)}.
    $$

    For binary traits, $\ell_I$ is the intercept-only log likelihood and
    $\ell_M$ is the fitted model's log likelihood. Use the same $\ell_I$ for
    the covariate baseline and the full model. **R2_NULL** denotes the
    covariate baseline. **DELTA_R2** is **R2_FULL** minus **R2_NULL** on the
    scale identified by **R2_TYPE**.

    References
    ----------
    [Nagelkerke (1991), A note on a general definition of the coefficient of determination](https://doi.org/10.1093/biomet/78.3.691).
    """
    if not binary:
        return float(fit.rsquared)
    y = fit.model.endog
    p = y.mean()
    null_ll = len(y) * (p * np.log(p) + (1 - p) * np.log1p(-p))
    return float(np.expm1(2 * (null_ll - fit.llf) / len(y)) / np.expm1(2 * null_ll / len(y)))


def prs_liability_r2(outcome: np.ndarray, design: np.ndarray, prevalence: float) -> float:
    r"""Transform observed linear-model R² to liability R² under case-control ascertainment.

    Parameters
    ----------
    outcome : array_like
        Observed binary 0/1 outcomes.
    design : array_like
        Predictor matrix including the intercept.
    prevalence : float
        Population prevalence, strictly between zero and one.

    Returns
    -------
    float
        Liability-scale R² corrected for case-control ascertainment.

    Notes
    -----
    $$
    L(r)=\frac{Cr}{1+Cr\,a(a-t)},\qquad
    C=\frac{[K(1-K)/z]^2}{P(1-P)},\qquad a=\frac{z(P-K)}{K(1-K)}.
    $$

    $K$ is the supplied population prevalence, $P$ is the analyzed sample's
    case fraction, $t=\Phi^{-1}(1-K)$ and $z=\varphi(t)$ is the standard
    normal density at the threshold. Obtain $r$ by OLS on the 0/1 outcome.
    Fit the baseline and full designs separately. **DELTA_R2_LIAB** is
    $L(r_F)-L(r_B)$. For $r=0.2$, $P=0.5$ and $K=0.1$, $L(r)=0.229262$.

    References
    ----------
    [Lee et al. (2012), A better coefficient of determination for genetic profile analysis, equation 15](https://doi.org/10.1002/gepi.21614).
    """
    if not 0 < prevalence < 1:
        raise ValueError("Population prevalence must lie strictly between zero and one")
    y = np.asarray(outcome, dtype=float)
    x = np.asarray(design, dtype=float)
    residual = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    observed = 1 - np.sum(residual**2) / np.sum((y - y.mean())**2)
    p, k = y.mean(), prevalence
    threshold, density, factor = _liability_terms(p, k)
    shift = density / k * (p - k) / (1 - k)
    scaled = observed * factor
    return float(scaled / (1 + scaled * shift * (shift - threshold)))
