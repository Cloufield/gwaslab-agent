"""Vectorized GWAS power for quantitative and case-control traits."""

from __future__ import annotations

from typing import Optional, Tuple

import numpy as np
from scipy import special, stats

class PowerInputError(ValueError):
    """An input is outside the domain of a statistical power calculation."""


def _finite(name, value):
    try:
        value = np.asarray(value, dtype=float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise PowerInputError(f"{name} must be numeric") from exc
    if not np.all(np.isfinite(value)):
        raise PowerInputError(f"{name} must be finite")
    return value


def _positive(name, value):
    value = _finite(name, value)
    if np.any(value <= 0):
        raise PowerInputError(f"{name} must be positive")
    return value


def _probability(name, value):
    value = _finite(name, value)
    if np.any((value <= 0) | (value >= 1)):
        raise PowerInputError(f"{name} must be strictly between 0 and 1")
    return value


def _genotype_frequencies(daf):
    return daf**2, 2 * daf * (1 - daf), (1 - daf)**2


def _risk_probabilities(rr, prevalence, frequencies):
    """Additive RR penetrances in AA, AB, BB order, with invalid cells masked."""
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        aa, ab = 2 * rr - 1, rr
        scale = prevalence / (frequencies[0] * aa + frequencies[1] * ab + frequencies[2])
        d_aa, d_ab, d_bb = aa * scale, ab * scale, scale

    valid = np.isfinite(d_aa) & np.isfinite(d_ab) & np.isfinite(d_bb)
    for probability in (d_aa, d_ab, d_bb):
        valid &= (probability >= 0) & (probability <= 1)
    return tuple(np.where(valid, probability, np.nan) for probability in (d_aa, d_ab, d_bb))


def _log_odds_probabilities(beta, prevalence, frequencies):
    """Solve for the logit intercept in all cells at once, in AA, AB, BB order."""
    # Center the intercept on the genotype that spans prevalence in the limit
    # of a very large effect. This keeps its logit resolvable even when the
    # other two are separated by several orders of magnitude.
    aa, ab, bb = frequencies
    leading = np.where(beta >= 0, aa, bb)
    trailing = np.where(beta >= 0, bb, aa)
    first = np.where(beta >= 0, 2, 0)
    pivot = np.where(prevalence <= leading, first,
                     np.where(prevalence > 1 - trailing, 2 - first, 1))
    with np.errstate(over="ignore"):
        off_aa, off_ab, off_bb = ((g - pivot) * beta for g in (2, 1, 0))

    # At ±800 the pivot penetrance has rounded to 0 or 1. The tighter
    # effect-dependent bracket keeps ordinary effects near full precision.
    center = special.logit(prevalence)
    width = 2 * np.minimum(np.abs(beta), 800)
    lo = np.maximum(center - width, -800)
    hi = np.minimum(center + width, 800)
    for _ in range(64):
        mid = (lo + hi) / 2
        marginal = (aa * special.expit(mid + off_aa)
                    + ab * special.expit(mid + off_ab)
                    + bb * special.expit(mid + off_bb))
        below = marginal < prevalence
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    mid = (lo + hi) / 2
    logits = mid + off_aa, mid + off_ab, mid + off_bb
    return tuple(special.expit(x) for x in logits), tuple(special.expit(-x) for x in logits)


def genotype_disease_probabilities(
    genotype_rr: float,
    daf: float,
    prevalence: float,
) -> Tuple[float, float, float, float, float, float]:
    """Return AA, AB, BB frequencies followed by their additive-risk penetrances.

Parameters
----------
genotype_rr : float or array-like
    Heterozygote relative risk for the additive risk model.
daf : float or array-like
    Frequency of the modeled allele.
prevalence : float or array-like
    Disease prevalence in the source population.
    """
    frequencies = _genotype_frequencies(_probability("daf", daf))
    rr = _positive("genotype_rr", genotype_rr)
    penetrances = _risk_probabilities(rr, _probability("prevalence", prevalence), frequencies)
    if not np.isfinite(penetrances[0]):
        raise PowerInputError("additive risk yields genotype disease probabilities outside [0, 1]")
    return tuple(float(x) for x in (*frequencies, *penetrances))


def or_to_rr(genotype_or: float, prevalence: float) -> float:
    r"""Approximate RR using Zhang & Yu (1998).

Parameters
----------
genotype_or : float or array-like
    Heterozygote odds ratio.
prevalence : float or array-like
    Disease prevalence in the source population.

Notes
-----
$$
\mathrm{RR}\approx\frac{\mathrm{OR}}{1-K+K\,\mathrm{OR}}.
$$

This option uses population prevalence $K$ as a proxy for the reference
genotype's baseline disease risk in the published formula.

References
----------
[Zhang & Yu (1998)](https://pubmed.ncbi.nlm.nih.gov/9832001/). What's the relative risk? JAMA, 280(19), 1690–1691.
"""
    genotype_or = _positive("genotype_or", genotype_or)
    prevalence = _probability("prevalence", prevalence)
    with np.errstate(over="ignore"):
        return float(1 / (prevalence + (1 - prevalence) / genotype_or))


def resolve_genotype_rr(
    genotype_rr: Optional[float] = None,
    genotype_or: Optional[float] = None,
    beta: Optional[float] = None,
    prevalence: float = 0.15,
    use_or_to_rr: bool = False,
) -> float:
    """Resolve an explicitly requested historical additive-risk approximation.

Parameters
----------
genotype_rr : float or array-like
    Heterozygote relative risk for the additive risk model.
genotype_or : float or array-like
    Heterozygote odds ratio.
beta : float or array-like
    Per-allele effect or log odds ratio, depending on the trait.
prevalence : float or array-like
    Disease prevalence in the source population.
use_or_to_rr : bool or None
    Apply the Zhang–Yu conversion to the odds ratio.
    """
    if genotype_rr is not None:
        return float(_positive("genotype_rr", genotype_rr))
    if genotype_or is None:
        genotype_or = np.exp(_finite("beta", beta))
    if use_or_to_rr:
        return or_to_rr(genotype_or, prevalence)
    return float(_positive("genotype_or", genotype_or))


def power_quantitative_values(beta, eaf, n, sig_level=5e-8, phenotypic_variance=1.0):
    """Compute quantitative power for broadcastable inputs.

Parameters
----------
beta : float or array-like
    Per-allele effect or log odds ratio, depending on the trait.
eaf : float or array-like
    Effect allele frequency.
n : int or array-like
    Quantitative study sample size.
sig_level : float or array-like
    Two-sided significance cutoff.
phenotypic_variance : float or array-like
    Phenotypic variance on the scale of beta.
    """
    beta = _finite("beta", beta)
    eaf = _probability("eaf", eaf)
    n = _positive("n", n)
    alpha = _probability("sig_level", sig_level)
    variance = _positive("phenotypic_variance", phenotypic_variance)
    with np.errstate(over="ignore"):
        # The product form keeps a zero effect exact even at extreme sample sizes.
        shift = np.sqrt(n) * np.sqrt(2 * eaf * (1 - eaf)) * (beta / np.sqrt(variance))
        ncp = shift**2
    null = ncp == 0
    cutoff = stats.chi2.isf(alpha, df=1)
    # A 1-df chi-square is a squared normal. Past this shift the power
    # rounds to 1, and SciPy's noncentral chi-square can lose convergence.
    saturated = np.abs(shift) >= np.sqrt(cutoff) + 9
    result = stats.ncx2.sf(cutoff, df=1, nc=np.where(saturated | null, 0, ncp))
    return np.where(null, alpha, np.where(saturated, 1.0, result))


def power_quantitative(
    beta: float,
    eaf: float,
    n: int,
    sig_level: float = 5e-8,
    phenotypic_variance: float = 1.0,
) -> float:
    r"""Compute power using a noncentral chi-square with one degree of freedom.

Parameters
----------
beta : float or array-like
    Per-allele effect or log odds ratio, depending on the trait.
eaf : float or array-like
    Effect allele frequency.
n : int or array-like
    Quantitative study sample size.
sig_level : float or array-like
    Two-sided significance cutoff.
phenotypic_variance : float or array-like
    Phenotypic variance on the scale of beta.

Notes
-----
$$
\lambda = \frac{2Np(1-p)\beta^2}{V_Y},
\qquad \mathrm{Power} = \Pr\!\left(\chi^2_1(\lambda)>c_\alpha\right).
$$

$N$ is sample size, $p$ is effect allele frequency, $\beta$ is the per-allele
effect and $V_Y$ is phenotype variance (default 1). $c_\alpha$ is the upper-tail
critical value of the central chi-square distribution with one degree of freedom.

The noncentrality is the expected Wald $\chi^2$ of an additive regression of
the phenotype on allele dosage, $\beta^2/\mathrm{SE}^2$, with
$\mathrm{SE}^2\approx V_Y/(N\,\mathrm{Var}(G))$ and
$\mathrm{Var}(G)=2p(1-p)$ under Hardy-Weinberg equilibrium. It assumes the
variant explains a small share of $V_Y$, so the residual variance is close
to $V_Y$.

References
----------
[SciPy noncentral chi-square distribution](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ncx2.html).
"""
    return float(power_quantitative_values(beta, eaf, n, sig_level, phenotypic_variance))


def power_binary_values(
    *, daf, ncase, ncontrol, prevalence, sig_level=5e-8, genotype_rr=None,
    genotype_or=None, beta=None, use_or_to_rr=None, mask_invalid_risk=False,
):
    """Compute case-control power for broadcastable inputs.

    Explicit RR uses additive risk. OR or log-OR uses additive log odds by
    default, with the historical risk approximations available via use_or_to_rr.
    """
    daf = _probability("daf", daf)
    prevalence = _probability("prevalence", prevalence)
    ncase = _positive("ncase", ncase)
    ncontrol = _positive("ncontrol", ncontrol)
    alpha = _probability("sig_level", sig_level)
    frequencies = _genotype_frequencies(daf)

    if genotype_rr is not None:
        rr = _positive("genotype_rr", genotype_rr)
        null = rr == 1
    else:
        beta = (np.log(_positive("genotype_or", genotype_or)) if genotype_or is not None
                else _finite("beta", beta))
        null = beta == 0
        if use_or_to_rr is not None:
            with np.errstate(over="ignore"):
                if use_or_to_rr:
                    rr = 1 / (prevalence + (1 - prevalence) * np.exp(-beta))
                else:
                    rr = np.exp(beta)

    if genotype_rr is None and use_or_to_rr is None:
        affected, unaffected = _log_odds_probabilities(beta, prevalence, frequencies)
    else:
        affected = _risk_probabilities(rr, prevalence, frequencies)
        if not mask_invalid_risk and not np.all(np.isfinite(affected[0])):
            raise PowerInputError("additive risk yields genotype disease probabilities outside [0, 1]")
        unaffected = tuple(1 - x for x in affected)

    aa, ab, bb = frequencies
    d_aa, d_ab, d_bb = affected
    u_aa, u_ab, u_bb = unaffected
    case = (aa * d_aa + ab * d_ab / 2) / prevalence
    control = (aa * u_aa + ab * u_ab / 2) / (1 - prevalence)
    case_ref = (bb * d_bb + ab * d_ab / 2) / prevalence
    control_ref = (bb * u_bb + ab * u_ab / 2) / (1 - prevalence)
    se = np.sqrt((case * case_ref / ncase + control * control_ref / ncontrol) / 2)
    difference = case - control
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(difference == 0, 0.0, difference / se)
    # ndtri_exp retains alpha/2 in log space even when alpha/2 underflows.
    cutoff = -special.ndtri_exp(np.log(alpha) - np.log(2))
    power = stats.norm.sf(cutoff - mean) + stats.norm.cdf(-cutoff - mean)
    return np.where(null, alpha, np.minimum(power, 1.0))


def power_binary(
    genotype_rr: Optional[float] = None,
    daf: Optional[float] = None,
    ncase: Optional[int] = None,
    ncontrol: Optional[int] = None,
    prevalence: Optional[float] = None,
    sig_level: float = 5e-8,
    *,
    genotype_or: Optional[float] = None,
    beta: Optional[float] = None,
    use_or_to_rr: Optional[bool] = None,
) -> float:
    r"""Compute case-control power from RR, OR, or log-OR.

Parameters
----------
genotype_rr : float or array-like
    Heterozygote relative risk for the additive risk model.
daf : float or array-like
    Frequency of the modeled allele.
ncase : int
    Number of cases.
ncontrol : int
    Number of controls.
prevalence : float or array-like
    Disease prevalence in the source population.
sig_level : float or array-like
    Two-sided significance cutoff.
genotype_or : float or array-like
    Heterozygote odds ratio.
beta : float or array-like
    Per-allele effect or log odds ratio, depending on the trait.
use_or_to_rr : bool or None
    Select the historical odds-to-risk approximation. None uses log odds.

Notes
-----
For effect allele frequency $p$, the Hardy–Weinberg frequencies are
$f=(p^2,2p(1-p),(1-p)^2)$ in AA, AB, BB order. With log odds ratio $\beta$
and population prevalence $K$, the default genotype penetrances are

$$
d_g=\operatorname{logistic}(a+g\beta),\qquad
\sum_g f_g d_g=K,\qquad g\in\{2,1,0\}.
$$

The intercept $a$ is found by bisection. With an explicit heterozygote
relative risk $r$, the additive risk model uses $m=(2r-1,r,1)$ and
$d_g=K m_g/\sum_g f_g m_g$. All penetrances must lie in $[0,1]$.

The case allele frequency is $p_{\mathrm{case}}=\sum_g g f_g d_g/(2K)$.
The control frequency replaces $d_g$ with $1-d_g$ and $K$ with $1-K$.
Power is the two-tailed probability for $N(u,1)$ outside
$\pm\Phi^{-1}(1-\alpha/2)$, with

$$
u=\frac{p_{\mathrm{case}}-p_{\mathrm{ctrl}}}
{\sqrt{\tfrac12[p_{\mathrm{case}}(1-p_{\mathrm{case}})/N_{\mathrm{case}}
+p_{\mathrm{ctrl}}(1-p_{\mathrm{ctrl}})/N_{\mathrm{ctrl}}]}}.
$$

References
----------
[Skol et al. (2006)](https://csg.sph.umich.edu/abecasis/publications/pdf/Nat.Genet.vol.38-pp.209.pdf). Nature Genetics, 38(2), 209–213.
"""
    return float(power_binary_values(
        genotype_rr=genotype_rr, daf=daf, ncase=ncase, ncontrol=ncontrol,
        prevalence=prevalence, sig_level=sig_level, genotype_or=genotype_or, beta=beta,
        use_or_to_rr=use_or_to_rr,
    ))


def _grid_axes(eaf_range, beta_range, n_matrix, scale):
    """Return descending EAF and ascending beta coordinates."""
    n_matrix = _finite("n_matrix", n_matrix)
    if n_matrix.ndim != 0 or n_matrix < 2 or n_matrix != int(n_matrix):
        raise PowerInputError("n_matrix must be an integer of at least 2")
    eafs = _probability("eaf_range", eaf_range)
    betas = _finite("beta_range", beta_range)
    if eafs.shape != (2,) or eafs[0] >= eafs[1]:
        raise PowerInputError("eaf_range must contain two increasing frequencies")
    if betas.shape != (2,) or betas[0] >= betas[1]:
        raise PowerInputError("beta_range must contain two increasing effects")
    if scale == "linear":
        space = np.linspace
    elif scale == "log":
        if not ((betas[0] > 0) or (betas[1] < 0)):
            raise PowerInputError("log-spaced beta_range must have two effects of the same nonzero sign")
        space = np.geomspace
    else:
        raise PowerInputError(f"scale must be 'linear' or 'log', got {scale!r}")
    return space(*eafs[::-1], int(n_matrix)), space(*betas, int(n_matrix))


def power_grid_quantitative(
    eaf_range: Tuple[float, float],
    beta_range: Tuple[float, float],
    n: int,
    sig_level: float = 5e-8,
    phenotypic_variance: float = 1.0,
    n_matrix: int = 500,
    scale: str = "linear",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the quantitative power grid, EAF row coordinates and beta columns.

Parameters
----------
eaf_range : tuple of float
    Lower and upper effect allele frequencies.
beta_range : tuple of float
    Lower and upper effects on the modeled scale.
n : int or array-like
    Quantitative study sample size.
sig_level : float or array-like
    Two-sided significance cutoff.
phenotypic_variance : float or array-like
    Phenotypic variance on the scale of beta.
n_matrix : int
    Number of grid points per axis.
scale : str
    Spacing of the effect axis, linear or log.
    """
    eafs, betas = _grid_axes(eaf_range, beta_range, n_matrix, scale)
    grid = power_quantitative_values(betas[None, :], eafs[:, None], n, sig_level, phenotypic_variance)
    return grid, eafs, betas


def power_grid_binary(
    eaf_range: Tuple[float, float],
    beta_range: Tuple[float, float],
    ncase: int,
    ncontrol: int,
    prevalence: float,
    sig_level: float = 5e-8,
    n_matrix: int = 500,
    use_or_to_rr: Optional[bool] = None,
    scale: str = "linear",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the binary power grid, EAF row coordinates and log-OR columns.

Parameters
----------
eaf_range : tuple of float
    Lower and upper effect allele frequencies.
beta_range : tuple of float
    Lower and upper effects on the modeled scale.
ncase : int
    Number of cases.
ncontrol : int
    Number of controls.
prevalence : float or array-like
    Disease prevalence in the source population.
sig_level : float or array-like
    Two-sided significance cutoff.
n_matrix : int
    Number of grid points per axis.
use_or_to_rr : bool or None
    Select the historical odds-to-risk approximation. None uses log odds.
scale : str
    Spacing of the effect axis, linear or log.
    """
    eafs, betas = _grid_axes(eaf_range, beta_range, n_matrix, scale)
    grid = power_binary_values(
        daf=eafs[:, None], beta=betas[None, :], ncase=ncase, ncontrol=ncontrol,
        prevalence=prevalence, sig_level=sig_level, use_or_to_rr=use_or_to_rr,
        mask_invalid_risk=True,
    )
    return grid, eafs, betas


def power_contour_effects(grid, beta_values, target_power, *, interpolate=False):
    """Find the smallest qualifying effect per row, using NaN for unreachable rows.

Parameters
----------
grid : numpy.ndarray
    Power values with one row per allele frequency.
beta_values : numpy.ndarray
    Effect sizes in grid column order.
target_power : float
    Minimum qualifying power.
interpolate : bool
    Interpolate between qualifying effects and their adjacent grid point.
    """
    target = _probability("target_power", target_power)
    if target.ndim != 0:
        raise PowerInputError("target_power must be scalar")

    order = np.argsort(np.abs(beta_values), kind="stable")
    eligible = np.isfinite(grid) & (grid >= target)
    matches = eligible[:, order]
    rows = np.arange(grid.shape[0])
    reached = matches.any(axis=1)
    first = matches.argmax(axis=1)
    columns = order[first]
    effects = np.where(reached, beta_values[columns], np.nan)

    if interpolate:
        # Bracket on the same effect branch and skip gaps in the grid.
        previous = columns - np.sign(beta_values[columns]).astype(int)
        adjacent = (previous >= 0) & (previous < len(beta_values))
        previous = np.clip(previous, 0, len(beta_values) - 1)
        p0, p1 = grid[rows, previous], grid[rows, columns]
        b0, b1 = beta_values[previous], beta_values[columns]
        bracket = reached & adjacent & (np.sign(b0) == np.sign(b1)) & np.isfinite(p0) & (p0 < target)
        weight = (target - p0[bracket]) / (p1[bracket] - p0[bracket])
        effects[bracket] = b1[bracket] * np.exp((1 - weight) * np.log(np.abs(b0[bracket] / b1[bracket])))
    return effects


def power_contour_at_target(grid, eaf_values, beta_values, target_power) -> list[Tuple[float, float]]:
    """Return only EAF/effect pairs that reach the target on the supplied grid.

Parameters
----------
grid : numpy.ndarray
    Power values with one row per allele frequency.
eaf_values : numpy.ndarray
    Allele frequencies in grid row order.
beta_values : numpy.ndarray
    Effect sizes in grid column order.
target_power : float
    Minimum qualifying power.
    """
    effects = power_contour_effects(grid, beta_values, target_power)
    return [(float(eaf), float(effect)) for eaf, effect in zip(eaf_values, effects) if np.isfinite(effect)]


def infer_maf_range(maf_min: float) -> Tuple[float, float]:
    """Infer a default MAF axis window for trumpet plots from observed data.

Parameters
----------
maf_min : float
    Minimum observed minor allele frequency in the plot input.

Returns
-------
tuple of float
    ``(lower, upper)`` MAF limits with upper fixed at ``0.5``.
"""
    maf_min = float(maf_min)
    maf_min_power = np.floor(-np.log10(maf_min)) + 1
    lower = min(float(10.0 ** (-maf_min_power)), 1e-4)
    return lower, 0.5


def infer_beta_range(beta_max: float) -> Tuple[float, float]:
    """Infer a default beta axis window for trumpet plots.

Parameters
----------
beta_max : float
    Maximum absolute observed effect size.

Returns
-------
tuple of float
    ``(lower, upper)`` beta limits.
"""
    beta_max = float(beta_max)
    if beta_max > 3:
        return 0.0001, beta_max
    return 0.0001, 3.0
