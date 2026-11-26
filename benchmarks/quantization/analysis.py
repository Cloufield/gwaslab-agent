"""Evaluate frozen inputs with LDSC, Wakefield ABF, and SuSiE-RSS."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from codecs_pilot import BASELINE, GROUPS, decode, encode
from inputs import valid_statistics
from scipy.optimize import linear_sum_assignment
from scipy.special import erfc

from gwaslab_agent.algorithm.finemapping.susie import susie_rss
from gwaslab_agent.extension.ldsc.ldsc_regressions import RG, Hsq
from gwaslab_agent.ops.abf_finemapping import run_abf_finemapping

METHODS = ("ABF", "SuSiE-RSS")
N_BLOCKS = 200
SUSIE_L = 5
SUSIE_MAX_ITER = 200


def vector(frame: pd.DataFrame, column: str) -> np.ndarray:
    return frame[column].to_numpy(dtype=float).reshape(-1, 1)


def zscore(frame: pd.DataFrame) -> np.ndarray:
    return vector(frame, "BETA") / vector(frame, "SE")


def regress_h2(frame: pd.DataFrame, m: np.ndarray) -> dict[str, tuple[float, float]]:
    fit = Hsq(
        zscore(frame) ** 2,
        vector(frame, "LD"),
        vector(frame, "LD_WEIGHT"),
        vector(frame, "N"),
        m,
        n_blocks=min(N_BLOCKS, len(frame)),
    )
    return {
        "h2_obs": (fit.tot, fit.tot_se),
        "intercept": (fit.intercept, fit.intercept_se),
    }


def regress_rg(
    bmi: pd.DataFrame, height: pd.DataFrame, signs: pd.Series, m: np.ndarray
):
    fit = RG(
        zscore(bmi),
        zscore(height) * signs.to_numpy().reshape(-1, 1),
        vector(bmi, "LD"),
        vector(bmi, "LD_WEIGHT"),
        vector(bmi, "N"),
        vector(height, "N"),
        m,
        n_blocks=min(N_BLOCKS, len(bmi)),
    )
    return {"rg": (fit.rg_ratio, fit.rg_se)}


def compare_ldsc(
    dataset: str, group: str, fit, reference, candidate, full_baseline
) -> list[dict]:
    """Compare to the full baseline and rerun it when candidate rows were lost."""
    masks = [valid_statistics(frame) for frame in candidate]
    same_reference = [
        frame.loc[mask] for frame, mask in zip(reference, masks, strict=True)
    ]
    selected = [frame.loc[mask] for frame, mask in zip(candidate, masks, strict=True)]
    full_count, count = len(reference[0]), len(selected[0])
    metrics = ("rg",) if len(candidate) == 2 else ("h2_obs", "intercept")
    rows = []
    # rg inputs already share a frozen intersection. Either invalid value removes the pair.
    if len(masks) == 2:
        both = masks[0] & masks[1]
        same_reference = [frame.loc[both] for frame in reference]
        selected = [frame.loc[both] for frame in candidate]
        count = int(both.sum())
    try:
        observed = full_baseline if group == BASELINE else fit(*selected)
        observed = {
            key: (float(value), float(se)) for key, (value, se) in observed.items()
        }
        if not all(np.isfinite([value, se]).all() for value, se in observed.values()):
            raise ValueError("LDSC returned a non-finite estimate or standard error")
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
        observed = {}
        failure = str(error)
    else:
        failure = ""

    references = {"full_input": reference}
    if count != full_count:
        references["common_variants"] = same_reference
    for comparison, baseline in references.items():
        try:
            expected = full_baseline if comparison == "full_input" else fit(*baseline)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
            expected = {}
            baseline_error = str(error)
        else:
            baseline_error = ""
        for metric in metrics:
            baseline_value, baseline_se = expected.get(metric, (np.nan, np.nan))
            value, se = observed.get(metric, (np.nan, np.nan))
            try:
                baseline_value, baseline_se = float(baseline_value), float(baseline_se)
            except ValueError:
                baseline_value = baseline_se = np.nan
            error = failure or baseline_error
            if not error and not np.isfinite([baseline_value, baseline_se]).all():
                error = "Baseline LDSC returned a non-finite estimate or standard error"
            delta = value - baseline_value
            rows.append(
                {
                    "dataset": dataset,
                    "group": group,
                    "comparison": comparison,
                    "metric": metric,
                    "status": "failed" if error else "ok",
                    "error": error,
                    "baseline_n": len(baseline[0]),
                    "n": count,
                    "dropped": full_count - count,
                    "baseline": baseline_value,
                    "baseline_se": baseline_se,
                    "estimate": value,
                    "se": se,
                    "delta": delta,
                    "abs_delta": abs(delta),
                    "abs_delta_in_baseline_se": abs(delta) / baseline_se
                    if baseline_se > 0
                    else np.nan,
                }
            )
    return rows


@dataclass(frozen=True)
class FineFit:
    pip: np.ndarray
    sets: tuple[frozenset[int], ...]
    status: str = "ok"
    error: str = ""
    iterations: int | None = None


def fine_fit(method: str, frame: pd.DataFrame, ld: np.ndarray, n: int, log) -> FineFit:
    valid = np.flatnonzero(valid_statistics(frame))
    subset = frame.iloc[valid]
    pip = np.full(len(frame), np.nan)
    try:
        if not len(valid):
            raise ValueError("No valid BETA/SE pairs remain")
        if method == "ABF":
            result = run_abf_finemapping(subset, coverage=0.95, w=0.2, log=log)
            pip[valid] = result["PIP"]
            sets = (frozenset(valid[result["CREDIBLE_SET"].to_numpy()]),)
            return FineFit(pip, sets)
        matrix = ld if len(valid) == len(frame) else ld[np.ix_(valid, valid)]
        fit = susie_rss(
            z=zscore(subset).ravel(),
            R=matrix,
            n=n,
            L=SUSIE_L,
            coverage=0.95,
            min_abs_corr=0.5,
            max_iter=SUSIE_MAX_ITER,
        )
        pip[valid] = fit.pip
        sets = tuple(frozenset(valid[members]) for members in fit.cs)
        if not fit.converged:
            return FineFit(
                pip,
                sets,
                "nonconverged",
                f"SuSiE reached the {SUSIE_MAX_ITER}-iteration limit",
                int(fit.niter),
            )
        return FineFit(pip, sets, iterations=int(fit.niter))
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
        return FineFit(pip, (), "failed", str(error))


def set_overlap(
    first: tuple[frozenset[int], ...], second: tuple[frozenset[int], ...]
) -> float:
    """Maximum total Jaccard overlap, counting each unmatched set as zero."""
    n = max(len(first), len(second))
    if not n:
        return 1.0
    scores = np.zeros((n, n))
    for i, left in enumerate(first):
        for j, right in enumerate(second):
            scores[i, j] = len(left & right) / len(left | right)
    rows, columns = linear_sum_assignment(scores, maximize=True)
    return float(scores[rows, columns].mean())


def fine_metrics(base: FineFit, candidate: FineFit, ids: np.ndarray) -> dict:
    common = np.isfinite(base.pip) & np.isfinite(candidate.pip)
    base_top = ids[np.nanargmax(base.pip)] if np.isfinite(base.pip).any() else None
    top = ids[np.nanargmax(candidate.pip)] if np.isfinite(candidate.pip).any() else None
    delta = np.abs(candidate.pip[common] - base.pip[common])
    return {
        "status": candidate.status,
        "error": candidate.error,
        "baseline_status": base.status,
        "baseline_iterations": base.iterations,
        "iterations": candidate.iterations,
        "baseline_error": base.error,
        "baseline_top": base_top,
        "candidate_top": top,
        "top_changed": top != base_top
        if top is not None and base_top is not None
        else None,
        "n_pip_compared": int(common.sum()),
        "pip_abs_mean": float(delta.mean()) if len(delta) else np.nan,
        "pip_abs_max": float(delta.max()) if len(delta) else np.nan,
        "n_cs_baseline": len(base.sets),
        "n_cs": len(candidate.sets),
        "exact_cs_lost": len(set(base.sets) - set(candidate.sets)),
        "exact_cs_gained": len(set(candidate.sets) - set(base.sets)),
        "cs_jaccard": set_overlap(base.sets, candidate.sets)
        if base.status != "failed" and candidate.status != "failed"
        else np.nan,
    }


def fine_on_shared(
    method: str, frame: pd.DataFrame, ld: np.ndarray, n: int, valid: np.ndarray, log
) -> FineFit:
    keep = np.flatnonzero(valid)
    result = fine_fit(method, frame.iloc[keep], ld[np.ix_(keep, keep)], n, log)
    pip = np.full(len(frame), np.nan)
    pip[keep] = result.pip
    sets = tuple(frozenset(keep[sorted(members)]) for members in result.sets)
    return FineFit(pip, sets, result.status, result.error, result.iterations)


def simulate(seed: int, replicates: int, log) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    ids = np.arange(80)
    for rho in (0.5, 0.95):
        ld = rho ** np.abs(ids[:, None] - ids[None, :])
        noise = np.linalg.cholesky(ld)
        for causal in ([20], [20, 55]):
            amplitude = np.array([6.0, 5.5])[: len(causal)]
            mean = ld[:, causal] @ amplitude
            for replicate in range(replicates):
                z = mean + noise @ rng.standard_normal(len(ids))
                se = rng.permutation(np.geomspace(0.0005, 0.02, len(ids)))
                frame = pd.DataFrame(
                    {"BETA": z * se, "SE": se, "P": erfc(np.abs(z) / np.sqrt(2))}
                )
                base = {
                    method: fine_fit(method, frame, ld, 10_000, log)
                    for method in METHODS
                }
                for group in GROUPS:
                    candidate = decode(encode(frame, group), group)
                    valid = valid_statistics(candidate)
                    for method in METHODS:
                        fit = (
                            base[method]
                            if group == BASELINE
                            else fine_fit(method, candidate, ld, 10_000, log)
                        )
                        comparisons = {"full_input": base[method]}
                        if not valid.all():
                            comparisons["common_variants"] = fine_on_shared(
                                method, frame, ld, 10_000, valid, log
                            )
                        included = (
                            set().union(*fit.sets) if fit.status == "ok" else set()
                        )
                        for label, reference in comparisons.items():
                            metrics = fine_metrics(reference, fit, ids)
                            rows.append(
                                dict(
                                    rho=rho,
                                    signals=len(causal),
                                    replicate=replicate + 1,
                                    method=method,
                                    group=group,
                                    comparison=label,
                                    dropped=int((~valid).sum()),
                                    causal_total=len(causal),
                                    causal_covered=len(included.intersection(causal)),
                                    **metrics,
                                )
                            )
    return pd.DataFrame(rows)
