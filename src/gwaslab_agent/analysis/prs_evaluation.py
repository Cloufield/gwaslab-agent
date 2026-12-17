"""Match individual scores to traits and evaluate nested models on common samples."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.core.prs import (
    fit_prs_model,
    prs_liability_r2,
    prs_model_r2,
    prs_roc,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.io.prs import observed_prs, read_prs
from gwaslab_agent.io.samples import sample_table
from gwaslab_agent.ops.samples import join_samples
from gwaslab_agent.schema.samples import canonical_ids, sample_keys


class PRSEvaluation(NamedTuple):
    """Metrics, quantile contrasts and in-sample ROC coordinates."""

    metrics: pd.DataFrame
    quantiles: pd.DataFrame
    roc: pd.DataFrame


def _analysis_samples(data, phenotypes, covariates, id_map, traits, covars, score_columns):
    scores = sample_table(data) if isinstance(data, pd.DataFrame) else read_prs(data)
    frame = canonical_ids(observed_prs(scores, score_columns))
    counts = {"N_SCORED": len(frame)}
    if id_map is not None:
        mapping = canonical_ids(sample_table(id_map))
        targets = [c for c in ("TARGET_FID", "TARGET_IID") if c in mapping]
        if "TARGET_IID" not in targets:
            raise InputError("ID map requires TARGET_IID")
        sample_keys(mapping[targets].rename(columns=lambda c: c.removeprefix("TARGET_")))
        frame = join_samples(frame, mapping, targets)
        frame = canonical_ids(frame.drop(columns=sample_keys(frame)).rename(
            columns={c: c.removeprefix("TARGET_") for c in targets}))
    for source, fields, label in ((phenotypes, list(traits), "PHENOTYPE"), (covariates, covars, "COVARIATE")):
        if source is not None:
            right = canonical_ids(sample_table(source))
            before = len(frame)
            frame = join_samples(frame, right, fields)
            counts[f"N_{label}_ONLY"] = len(right) - len(frame)
            counts[f"N_WITHOUT_{label}"] = before - len(frame)
    counts.update(N_MATCHED=len(frame), N_UNMATCHED=counts["N_SCORED"] - len(frame))
    return frame, counts


def _effect(fit, index, binary):
    low, high = fit.conf_int()[index]
    beta = fit.params[index]
    scale = np.exp if binary else np.asarray
    return {"BETA": beta, "SE": fit.bse[index], "P": fit.pvalues[index],
            "EFFECT": float(scale(beta)), "CI_L": float(scale(low)), "CI_U": float(scale(high)),
            "OR": float(np.exp(beta)) if binary else np.nan}


def _cutpoints(score, probabilities):
    r"""Compute raw-score boundaries for the requested quantile probabilities.

    Notes
    -----
    $$
    h=(m-1)p,\qquad j=\lfloor h\rfloor,\qquad
    Q(p)=x_j+(h-j)(x_{\min(j+1,m-1)}-x_j).
    $$

    Index the sorted $m$ observed raw scores from 0. Apply linear
    interpolation (R type 7) once per score across matched individuals,
    before excluding missing phenotypes or covariates. Equal-frequency
    groups use $p=0,1/G,\ldots,1$. Custom probabilities use the same rule.
    The first interval includes both endpoints and each subsequent interval
    is open on the left and closed on the right. Ties at a boundary stay in
    the lower group. Repeated cutpoints require fewer groups or different
    probabilities. Ties and phenotype-specific exclusions can yield unequal counts.

    References
    ----------
    [R stats, sample quantiles, type 7](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/quantile.html).
    """
    finite = score.dropna()
    if finite.empty:
        raise InputError("No observed scores for quantile groups")
    edges = finite.quantile(probabilities).to_numpy(float)
    if np.any(np.diff(edges) <= 0):
        raise InputError("Repeated score quantile cutpoints; request fewer groups or different probabilities")
    return edges


def _quantile_contrasts(y, base, values, edges, probabilities, ref, binary):
    # Cutpoints are shared across traits; counts use the trait's analysis sample.
    labels = np.searchsorted(edges[1:-1], values, side="left") + 1
    counts = np.bincount(labels, minlength=len(edges))
    cases = np.bincount(labels, weights=y, minlength=len(edges)) if binary else None
    rows = {}
    for group in range(1, len(edges)):
        n = counts[group]
        n_case = int(cases[group]) if binary else np.nan
        rows[group] = dict(GROUP=group, REF=ref, LOWER=edges[group-1], UPPER=edges[group],
                           Q_LOW=probabilities[group-1], Q_HIGH=probabilities[group], N=n, N_CASE=n_case,
                           CASE_FRACTION=n_case / n if n else np.nan,
                           CASE_SHARE=n_case / cases.sum() if binary else np.nan,
                           EFFECT_STATUS="empty_group" if not n else "estimated")
    observed = [g for g in rows if counts[g]]
    others = [g for g in observed if g != ref]
    reason = None
    if not counts[ref]:
        reason = "empty_reference"
        rows[ref]["EFFECT_STATUS"] = reason
    elif binary and any(cases[g] == 0 or cases[g] == counts[g] for g in observed):
        reason = "separation"
    else:
        try:
            if others:
                design = np.column_stack([base, *(labels == g for g in others)])
                fit = fit_prs_model(y, design, binary=binary)
                for index, g in enumerate(others, start=base.shape[1]):
                    rows[g].update(_effect(fit, index, binary))
            rows[ref].update(BETA=0., EFFECT=float(binary), OR=1. if binary else np.nan,
                             EFFECT_STATUS="reference")
        except (ValueError, np.linalg.LinAlgError) as exc:
            reason = str(exc)
    if reason is not None:
        for g in observed:
            rows[g]["EFFECT_STATUS"] = reason
    return rows.values()


class _PRSBaseline(NamedTuple):
    r2: float
    auc: float | None = None
    roc: pd.DataFrame | None = None
    liability_r2: float | None = None


def _roc_curve(y, fit, model):
    fpr, tpr, auc = prs_roc(y, fit.predict())
    return pd.DataFrame({"MODEL": model, "FPR": fpr, "TPR": tpr, "AUC": auc}), auc


def _fit_baseline(y, base, *, binary, prevalence):
    fit = fit_prs_model(y, base, binary=binary)
    r2 = prs_model_r2(fit, binary=binary)
    if not binary:
        return _PRSBaseline(r2)
    from gwaslab_agent.common.registry import record_citation

    record_citation("nagelkerke1991", "robin2011", *(["lee2012"] if prevalence is not None else []))
    roc, auc = _roc_curve(y, fit, "baseline")
    liability = None if prevalence is None else prs_liability_r2(y, base, prevalence)
    return _PRSBaseline(r2, auc, roc, liability)


def _one_score(y, base, baseline, values, *, binary, standardize, prevalence):
    sd = values.std()
    if sd == 0:
        raise ValueError("Constant score in analysis sample")
    x = (values - values.mean()) / sd if standardize else values
    full_x = np.column_stack([base, x])
    full = fit_prs_model(y, full_x, binary=binary)
    metrics = _effect(full, -1, binary)
    rsq = prs_model_r2(full, binary=binary)
    metrics.update(R2_TYPE="nagelkerke" if binary else "ordinary", R2_NULL=baseline.r2, R2_FULL=rsq,
                   DELTA_R2=rsq - baseline.r2)
    curves = []
    if binary:
        roc, auc = _roc_curve(y, full, "full")
        metrics.update(AUC_NULL=baseline.auc, AUC_FULL=auc, DELTA_AUC=auc - baseline.auc)
        curves = [baseline.roc, roc]
        if prevalence is not None:
            liability = prs_liability_r2(y, full_x, prevalence)
            metrics.update(PREVALENCE=prevalence, R2_LIAB_NULL=baseline.liability_r2, R2_LIAB_FULL=liability,
                           DELTA_R2_LIAB=liability - baseline.liability_r2)
    return metrics, curves


def _trait_values(series, kind, case):
    if kind == "quantitative":
        return pd.to_numeric(series, errors="raise")
    observed = series.dropna()
    if len(observed.unique()) != 2:
        raise InputError(f"{series.name} requires exactly two observed classes")
    if case is None:
        numeric = pd.to_numeric(observed, errors="coerce")
        if not numeric.isin([0, 1]).all():
            raise InputError(f"Specify the case label for {series.name}")
        return pd.to_numeric(series)
    matches = observed.astype("string") == str(case)
    if not matches.any() and pd.api.types.is_numeric_dtype(observed):
        matches = observed == pd.to_numeric(case, errors="coerce")
    if not matches.any():
        raise InputError(f"Case label {case!r} absent from {series.name}")
    return matches.astype(float).reindex(series.index)


def evaluate_prs(data, *, scores, traits, covars=None, phenotypes=None, covariates=None,
                 id_map=None, cases=None, prevalence=None, standardize=True, groups=None,
                 probabilities=None, reference_group=1):
    """Evaluate multiple scores per trait on the same complete-case analysis sample."""
    covars = list(covars or [])
    scores = list(scores)
    cases, prevalence = cases or {}, prevalence or {}
    binary_traits = {t for t, kind in traits.items() if kind == "binary"}
    fields = [*scores, *traits, *covars]
    if not scores or not traits or len(set(fields)) != len(fields):
        raise UsageError("Specify distinct score, phenotype and covariate names")
    if set(traits.values()) - {"binary", "quantitative"} or (set(cases) | set(prevalence)) - binary_traits:
        raise UsageError("Specify valid trait types and give cases/prevalence only for binary traits")
    if probabilities is not None and groups is not None:
        raise UsageError("Choose groups or probabilities")
    if groups is not None:
        if groups < 2:
            raise UsageError("At least two quantile groups are required")
        probabilities = np.linspace(0, 1, groups + 1)
    if probabilities is not None:
        p = np.asarray(probabilities, dtype=float)
        if (len(p) < 3 or p[0] != 0 or p[-1] != 1 or not np.all(np.diff(p) > 0)
                or not 1 <= reference_group < len(p)):
            raise UsageError("Use increasing probabilities from 0 to 1 and a valid one-based reference group")
    frame, counts = _analysis_samples(data, phenotypes, covariates, id_map, traits, covars, scores)
    missing = set(fields) - set(frame)
    if missing:
        raise InputError(f"Missing analysis columns: {sorted(missing)}")
    values = frame[fields].replace(["", ".", "NA", "NaN"], np.nan)
    try:
        predictors = values[scores + covars].apply(pd.to_numeric, errors="raise")
    except ValueError as exc:
        raise InputError(f"Score and covariate columns must be numeric: {exc}") from exc
    if np.isinf(predictors.to_numpy(float, na_value=np.nan)).any():
        raise InputError("Infinite score or covariate")
    edges = {} if probabilities is None else {s: _cutpoints(predictors[s], probabilities) for s in scores}
    metrics, quantiles, curves = [], [], []
    for trait, kind in traits.items():
        binary = kind == "binary"
        try:
            y_all = _trait_values(values[trait], kind, cases.get(trait))
            complete = y_all.notna() & predictors.notna().all(axis=1)
            y = y_all[complete].to_numpy(float)
            base = np.column_stack([np.ones(len(y)), predictors.loc[complete, covars].to_numpy(float)])
            trait_prevalence = prevalence.get(trait)
            baseline = _fit_baseline(y, base, binary=binary, prevalence=trait_prevalence)
            for score in scores:
                key = {"TRAIT": trait, "TYPE": kind, "SCORE": score}
                x = predictors.loc[complete, score].to_numpy(float)
                row, roc = _one_score(y, base, baseline, x, binary=binary, standardize=standardize,
                                      prevalence=trait_prevalence)
                metrics.append(dict(key, **counts, N=len(y), N_MISSING=len(frame)-len(y),
                                    N_CASE=int(y.sum()) if binary else np.nan, STANDARDIZED=standardize,
                                    EVALUATION="in_sample", **row))
                curves.extend(c.assign(**key) for c in roc)
                if edges:
                    quantiles.extend(dict(key, **q) for q in _quantile_contrasts(
                        y, base, x, edges[score], probabilities, reference_group, binary))
        except ValueError as exc:
            raise InputError(f"{trait}: {exc}") from exc
    qcols = ["TRAIT", "TYPE", "SCORE", "GROUP", "REF", "LOWER", "UPPER", "Q_LOW", "Q_HIGH", "EFFECT_STATUS", "N", "N_CASE",
             "CASE_FRACTION", "CASE_SHARE", "BETA", "SE", "P", "OR", "EFFECT", "CI_L", "CI_U"]
    roc = pd.concat(curves, ignore_index=True) if curves else pd.DataFrame(
        columns=["MODEL", "FPR", "TPR", "AUC", "TRAIT", "TYPE", "SCORE"])
    return PRSEvaluation(pd.DataFrame(metrics), pd.DataFrame(quantiles, columns=qcols), roc)
