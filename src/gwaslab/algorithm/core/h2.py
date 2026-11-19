"""Heritability scale conversion and per-SNP R-squared.
"""

from __future__ import annotations

from typing import Optional, Tuple, Union

import numpy as np


def h2_obs_to_liab(
    h2_obs: float,
    p_sample: float,
    k_pop: float,
    se_obs: Optional[float] = None,
) -> Union[float, Tuple[float, float]]:
    r"""Convert observed-scale heritability to liability-scale heritability.

Parameters
----------
h2_obs : float
    Heritability on the observed scale in an ascertained sample.
p_sample : float
    Phenotype prevalence in the sample, in (0, 1).
k_pop : float
    Phenotype prevalence in the population, in (0, 1).
se_obs : float, optional
    Standard error of ``h2_obs``. When provided, returns liability-scale SE.
Returns
-------
float or tuple of float
    Liability-scale heritability, or ``(h2_liab, se_liab)`` when ``se_obs`` is set.

Notes
-----
$$
h^2_{\mathrm{liab}}=A h^2_{\mathrm{obs}},
\quad A=\frac{K^2(1-K)^2}{P(1-P)\phi(t)^2},
\quad t=\Phi^{-1}(1-K).
$$

$K$ is population prevalence, $P$ is the sample case proportion, and
$\phi$ and $\Phi$ are the standard normal density and CDF. The
conversion assumes a threshold on a normally distributed liability
and accounts for case ascertainment. GWASLab also multiplies the
supplied observed-scale SE by $A$, treating $P$ and $K$ as fixed.

References
----------
[Lee et al. (2011), equation 23](https://pubmed.ncbi.nlm.nih.gov/21376301/). Estimating missing heritability for disease from genome-wide association studies. American Journal of Human Genetics, 88(3), 294–305.
"""
    from scipy.stats import norm
    if np.isnan(p_sample) and np.isnan(k_pop):
        return h2_obs
    if k_pop <= 0 or k_pop >= 1:
        raise ValueError("k_pop must be in the range (0, 1)")
    if p_sample <= 0 or p_sample >= 1:
        raise ValueError("p_sample must be in the range (0, 1)")

    t = norm.isf(k_pop)
    z = norm.pdf(t)
    conversion_factor = (k_pop ** 2 * (1 - k_pop) ** 2) / (p_sample * (1 - p_sample) * z ** 2)

    if se_obs is not None:
        return h2_obs * conversion_factor, conversion_factor * se_obs
    return h2_obs * conversion_factor


def h2_se_to_p(h2: float, se: float) -> float:
    r"""Convert heritability estimate and SE to a one-sided P-value.

Parameters
----------
h2 : float
    Heritability estimate.
se : float
    Standard error of ``h2``.
Returns
-------
float
    One-sided P-value under a standard normal null.

Notes
-----
$$
P_{\mathrm{GWASLab}}=1-\Phi\!\left(\left|\hat h^2/s\right|\right).
$$

Use a heritability estimate $\hat h^2$ and a positive SE $s$ on the same
scale. The implementation reports the upper tail of the absolute
standardized estimate. It equals a positive-direction normal test
for positive estimates and gives the same value for opposite signs.
The two-sided normal P is twice this value.

References
----------
[SciPy standard normal survival function](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.norm.html).
"""
    from scipy.stats import norm
    z = h2 / se
    return float(norm.sf(abs(z)))


def per_snp_r2_quantitative(
    beta: np.ndarray,
    eaf: np.ndarray,
    phenotypic_variance: float,
) -> np.ndarray:
    r"""Per-SNP R-squared for quantitative traits.

Parameters
----------
beta : numpy.ndarray
    Effect sizes.
eaf : numpy.ndarray
    Effect allele frequencies.
phenotypic_variance : float
    Total phenotypic variance Var(Y).
Returns
-------
numpy.ndarray
    Per-variant R-squared values.

Notes
-----
$$
R^2=\frac{2p(1-p)\hat\beta^2}{V_Y}.
$$

For effect-allele frequency $p$, additive per-allele effect $\hat\beta$, and
phenotype variance $V_Y$, the calculation assumes Hardy–Weinberg genotype
variance $V_X=2p(1-p)$. The default
`var_y=1` assumes a unit-variance phenotype, with effects in phenotype SD units.

References
----------
[Shim et al. (2015), S1 Text, equation 4](https://journals.plos.org/plosone/article/asset?id=info%3Adoi%2F10.1371%2Fjournal.pone.0120758.s001). PLOS ONE, 10(4), e0120758.
"""
    beta = np.asarray(beta, dtype=float)
    eaf = np.asarray(eaf, dtype=float)
    var_betax = 2.0 * (beta ** 2) * eaf * (1.0 - eaf)
    return var_betax / phenotypic_variance


def per_snp_r2_from_se(
    beta: np.ndarray,
    se: np.ndarray,
    n: np.ndarray,
    eaf: np.ndarray,
) -> np.ndarray:
    r"""Estimate per-SNP R-squared using SE, N, and EAF.

Parameters
----------
beta : numpy.ndarray
    Effect sizes.
se : numpy.ndarray
    Standard errors.
n : numpy.ndarray
    Sample sizes.
eaf : numpy.ndarray
    Effect allele frequencies.
Returns
-------
numpy.ndarray
    Per-variant R-squared values.

Notes
-----
$$
R^2=\frac{V_X\hat\beta^2}{V_X(\hat\beta^2+Ns^2)}.
$$

With `estimate_var_y=True`, the implementation uses the sample size $N$ and
standard error $s$ to estimate $V_Y=V_X(\hat\beta^2+Ns^2)$. Here $V_X=2p(1-p)$
is the genotype variance. The ratio reduces to
$\hat\beta^2/(\hat\beta^2+Ns^2)$ for polymorphic variants. This uses $N$ in
the variance estimate. The exact sample $R^2$ from a simple OLS regression
with an intercept uses $N-2$ with its corresponding OLS standard error.

References
----------
[Shim et al. (2015), S1 Text, equation 4](https://journals.plos.org/plosone/article/asset?id=info%3Adoi%2F10.1371%2Fjournal.pone.0120758.s001). PLOS ONE, 10(4), e0120758.
"""
    beta = np.asarray(beta, dtype=float)
    se = np.asarray(se, dtype=float)
    n = np.asarray(n, dtype=float)
    eaf = np.asarray(eaf, dtype=float)
    var_betax = 2.0 * (beta ** 2) * eaf * (1.0 - eaf)
    sigma2 = (se ** 2) * 2.0 * n * eaf * (1.0 - eaf)
    return var_betax / (sigma2 + var_betax)


def population_allele_frequency(
    af: float,
    prop: float,
    odds_ratio: float,
    prevalence: float,
) -> float:
    r"""Back-calculate population allele frequency from case-control summary data.

Parameters
----------
af : float
    Reported allele frequency in the GWAS sample.
prop : float
    Case proportion in the sample.
odds_ratio : float
    Allele odds ratio.
prevalence : float
    Population disease prevalence.
Returns
-------
float
    Estimated population allele frequency, or ``nan`` if no valid solution.

Notes
-----
$$
R^2=\frac{V_G}{V_G+V_E}, \qquad V_G=\hat\beta^2p(1-p), \qquad V_E=\pi^2/3.
$$

Let $f$ be the study allele frequency, $s=N_{\rm case}/(N_{\rm case}+N_{\rm control})$
the study case fraction, $u=\exp(\hat\beta)$ the allelic odds ratio, and $K$ the
population disease prevalence. The joint case/effect-allele fraction $a$
satisfies $u=(a(1+a-f-s))/[(f-a)(s-a)]$. The implementation solves this quadratic
and uses a root with nonnegative cells. It estimates population frequency
$p=K(a/s)+(1-K)(f-a)/(1-s)$ for $0<s<1$.

The binary R² calculation uses the TwoSampleMR logit convention. Here
$V_G$ is the explained genetic variance and $V_E$ is the residual logistic
variance. TwoSampleMR returns signed $r$ for this method. Compare its
square to `SNPR2`.

References
----------
Lee, S. H., Goddard, M. E., Wray, N. R., & Visscher, P. M. (2012). [A better coefficient of determination for genetic profile analysis](https://doi.org/10.1002/gepi.21614). Genetic Epidemiology, 36(3), 214–224.

[TwoSampleMR get_r_from_lor](https://cambridge-ceu.github.io/TwoSampleMR/reference/get_r_from_lor.html).
"""
    a_coef = odds_ratio - 1.0
    b_coef = (af + prop) * (1.0 - odds_ratio) - 1.0
    c_coef = odds_ratio * af * prop
    d = (b_coef ** 2) - (4.0 * a_coef * c_coef)
    if d < 0:
        return float("nan")
    sol1 = (-b_coef - np.sqrt(d)) / (2.0 * a_coef)
    sol2 = (-b_coef + np.sqrt(d)) / (2.0 * a_coef)

    for sol in (sol1, sol2):
        a_cell = sol
        c_cell = prop - a_cell
        b_cell = af - a_cell
        d_cell = 1.0 + a_cell - af - prop
        if min(a_cell, b_cell, c_cell, d_cell) >= 0:
            af_case = a_cell / (a_cell + c_cell) if (a_cell + c_cell) > 0 else 0.0
            af_control = b_cell / (b_cell + d_cell) if (b_cell + d_cell) > 0 else 0.0
            return af_case * prevalence + (1.0 - prevalence) * af_control
    return float("nan")
