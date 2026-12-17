"""Numerics for the summary-statistic approximation used in GCTA-COJO.

See Yang et al. (2012), doi:10.1038/ng.2213, and GCTA main/joint_meta.cpp.

Follows the joint and conditional analysis of GCTA (https://github.com/jianyangqt/gcta),
Copyright (C) Jian Yang and the GCTA contributors, licensed under the GNU General Public
License version 3, the licence of GWASLab.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import LinAlgError, cho_solve, cholesky, solve_triangular
from scipy.special import erfc

_SQRT2 = np.sqrt(2.0)


def wald_p(beta, se):
    """Return the two-sided normal P values for Wald statistics.

    Parameters
    ----------
    beta, se : float or array_like
        Effects and positive standard errors on the same scale.
    """
    return erfc(np.abs(beta / se) / _SQRT2)


def phenotype_variance(beta, se, eaf, n):
    r"""Estimate phenotypic variance using all eligible GWAS rows.

    Parameters
    ----------
    beta, se, eaf, n : array_like
        Marginal effects, positive SEs, effect-allele frequencies and study sample sizes.

    Notes
    -----
    For marginal effect $b_j$, SE $s_j$, sample size $N_j$ and effect
    allele frequency $p_j$, use $v_j=2p_j(1-p_j)$ and estimate

    $$
    V_P=\operatorname{median}_j\left[v_j N_j\left(s_j^2+\frac{b_j^2}{N_j-1}\right)\right].
    $$

    The effective sample size used in the cross-products is
    $n_j^*=(V_P-v_jb_j^2)/(v_js_j^2)+1$.

    References
    ----------
    [Yang et al. (2012), GCTA-COJO](https://doi.org/10.1038/ng.2213).
    """
    variance = 2 * eaf * (1 - eaf)
    return float(np.median(variance * n * se**2 + variance * beta**2 * n / (n - 1)))


@dataclass(frozen=True)
class CojoStatistics:
    beta: np.ndarray
    marginal_p: np.ndarray
    effective_n: np.ndarray
    study_variance: np.ndarray
    ref_variance: np.ndarray
    phenotype_variance: float

    @classmethod
    def from_effects(cls, beta, se, eaf, ref_variance, vp):
        """Construct COJO statistics from marginal effects.

        Parameters
        ----------
        beta, se, eaf, ref_variance : numpy.ndarray
            Marginal effects, SEs, study EA frequencies and reference genotype variances.
        vp : float
            Estimated phenotypic variance of the GWAS trait.
        """
        study_var = 2 * eaf * (1 - eaf)
        effective_n = (vp - study_var * beta**2) / (study_var * se**2) + 1
        return cls(beta, wald_p(beta, se), effective_n, study_var, ref_variance, vp)

    def diagonal(self, indices):
        """Return diagonal study cross-products for selected variants.

        Parameters
        ----------
        indices : numpy.ndarray
            Variant row indices.
        """
        return self.effective_n[indices] * self.study_variance[indices]

    def weighted_covariance(self, covariance, rows, cols):
        """Scale raw reference covariances to the GWAS cross-products.

        Parameters
        ----------
        covariance : numpy.ndarray
            Reference covariances for the requested row and column variants.
        rows, cols : numpy.ndarray
            Variant indices on each axis of the covariance matrix.
        """
        n = np.minimum(self.effective_n[rows, None], self.effective_n[cols])
        row_scale = np.sqrt(self.study_variance[rows] / self.ref_variance[rows])
        col_scale = np.sqrt(self.study_variance[cols] / self.ref_variance[cols])
        return covariance * n * row_scale[:, None] * col_scale


@dataclass(frozen=True)
class CojoModel:
    """Joint model of the SNPs in the current conditioning set."""

    selected: np.ndarray
    factor: np.ndarray
    beta_joint: np.ndarray
    se_joint: np.ndarray

    @property
    def p_joint(self):
        return wald_p(self.beta_joint, self.se_joint)

    def multiple_r2(self, covariance, candidate_variance):
        """Return the multiple R² of each candidate on the selected variants.

        Parameters
        ----------
        covariance : numpy.ndarray
            Reference cross-covariances between candidates and selected variants.
        candidate_variance : numpy.ndarray
            Reference genotype variances for the candidates.
        """
        solved = solve_triangular(self.factor, covariance.T, lower=True, check_finite=False)
        return np.einsum("ij,ij->j", solved, solved) / candidate_variance


def fit_cojo(stats, selected, covariance, collinear, *, check_pivots=True):
    r"""Return a joint model, or None for a singular or collinear conditioning set.

    Parameters
    ----------
    stats : CojoStatistics
        Per-variant statistics for the study and reference.
    selected : numpy.ndarray
        Indices of the conditioning variants.
    covariance : numpy.ndarray
        Signed reference covariance of the selected variants in the same order.
    collinear : float
        Maximum permitted multiple R² within the conditioning set.
    check_pivots : bool
        Check the spread of the reference Cholesky diagonal before fitting.

    Notes
    -----
    Let $A$ be the conditioning set and $d_j=n_j^*v_j$. Rescale reference
    LD $r_{ij}$ to the study cross-product matrix $B$, with entries
    $B_{ij}=\min(n_i^*,n_j^*)r_{ij}\sqrt{v_iv_j}$ and diagonal $d_j$.

    $$
    \hat b_A^{\,J}=B_{AA}^{-1}\operatorname{diag}(d_A)b_A,\qquad
    (s_j^J)^2=V_P[B_{AA}^{-1}]_{jj}.
    $$

    Signed LD uses the study effect alleles. Singular or collinear sets
    cannot supply a joint fit.

    With ``check_pivots``, the set is also rejected when the largest
    diagonal entry of the Cholesky factor $L$ of the reference genotype
    covariance (not the LD correlation) exceeds 30 times the smallest. This
    pivot rule is inherited from GCTA. Because the covariance is scaled by
    allele frequency, it can reject uncorrelated variants whose genotype
    variances differ by more than $30^2=900$-fold, for example a common
    variant and a very rare one.

    References
    ----------
    [Yang et al. (2012), GCTA-COJO](https://doi.org/10.1038/ng.2213).
    """
    try:
        factor = cholesky(covariance, lower=True, check_finite=False)
        # The squared Cholesky diagonal contains the unpivoted LDLT pivots.
        if check_pivots and factor.diagonal().max() > 30 * factor.diagonal().min():
            return None
        identity = np.eye(len(selected))
        inverse_factor = solve_triangular(factor, identity, lower=True, check_finite=False)
        precision_diag = np.einsum("ij,ij->j", inverse_factor, inverse_factor)
        if np.any(1 - 1 / (stats.ref_variance[selected] * precision_diag) > collinear):
            return None
        weighted = stats.weighted_covariance(covariance, selected, selected)
        diagonal = stats.diagonal(selected)
        np.fill_diagonal(weighted, diagonal)
        weighted_factor = cholesky(weighted, lower=True, check_finite=False)
        beta = cho_solve((weighted_factor, True), diagonal * stats.beta[selected], check_finite=False)
        inverse_weighted = solve_triangular(weighted_factor, identity, lower=True, check_finite=False)
        se = np.sqrt(stats.phenotype_variance * np.einsum("ij,ij->j", inverse_weighted, inverse_weighted))
    except LinAlgError:
        return None
    return CojoModel(selected, factor, beta, se)


def conditional_cojo(stats, model, candidates, covariance, collinear):
    r"""Calculate Wald statistics after conditioning on a fitted set.

    Parameters
    ----------
    stats : CojoStatistics
        Per-variant statistics for the study and reference.
    model : CojoModel
        Fitted model of the conditioning set.
    candidates : numpy.ndarray
        Indices of the variants to test.
    covariance : numpy.ndarray
        Reference covariance from each candidate to the conditioning variants.
    collinear : float
        Exclusive upper bound on each candidate's reference multiple R².

    Notes
    -----
    For a candidate $j$ outside the conditioning set $A$,

    $$
    \hat b_j^{\,C}=b_j-\frac{B_{jA}\hat b_A^{\,J}}{d_j},\qquad
    s_j^C=\sqrt{V_P/d_j}.
    $$

    The P value is the two-sided normal tail of $\hat b_j^{\,C}/s_j^C$.
    The candidate must have reference multiple $R^2$ strictly below
    the collinearity cutoff and a nondegenerate SE.

    References
    ----------
    [Yang et al. (2012), GCTA-COJO](https://doi.org/10.1038/ng.2213).
    """
    diagonal = stats.diagonal(candidates)
    weighted = stats.weighted_covariance(covariance, candidates, model.selected)
    beta = stats.beta[candidates] - (weighted @ model.beta_joint) / diagonal
    se = np.sqrt(stats.phenotype_variance / diagonal)
    valid = ((model.multiple_r2(covariance, stats.ref_variance[candidates]) < collinear)
             & (se**2 > 1e-10 * stats.phenotype_variance))
    return np.where(valid[:, None], np.column_stack((beta, se, wald_p(beta, se))), np.nan)
