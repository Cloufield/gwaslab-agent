"""Derived quantitative fields and per-outcome sample selection."""

from numbers import Real

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.core.phenotype import ols_residuals
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.qc.fill import rank_based_int
from gwaslab_agent.schema.phenotype import binary_indicator


def transform_values(series, method):
    r"""Derive one quantitative field and report how its values were obtained.

    Notes
    -----
    For z-scores, compute the mean and population SD over the observed
    values in the fitting sample or stratum.

    $$
    z_i=\frac{y_i-\bar y}{s},\qquad
    s^2=\frac{1}{n}\sum_i(y_i-\bar y)^2.
    $$

    Missing values remain missing. A constant observed field cannot be
    standardized.

    References
    ----------
    [NIST, measures of scale](https://www.itl.nist.gov/div898/handbook/eda/section3/eda356.htm).
    """
    observed = series.dropna()
    if observed.empty:
        raise InputError(f"No observed values for {series.name}")
    record = {"source": series.name, "method": method, "n": len(observed)}
    if method == "int":
        return rank_based_int(series), dict(record, c=3 / 8)
    if method != "zscore":
        raise InputError("method must be zscore or int")
    sd = observed.std(ddof=0)
    if sd == 0:
        raise InputError(f"Constant field {series.name} cannot be standardized")
    mean = observed.mean()
    return (series - mean) / sd, dict(record, mean=float(mean), sd=float(sd), ddof=0)


def median_center_frame(frame, fields, group):
    r"""Center each quantitative column on its own observed median in each batch.

    Notes
    -----
    For field $j$ in observed group $g$,

    $$
    y^\star_{ij}=y_{ij}-\operatorname{median}_{k\in g,\ y_{kj}\ {\rm observed}}(y_{kj}).
    $$

    Each field uses its own observed rows. Missing measurements or group
    labels lead to missing centered values.

    References
    ----------
    [NIST, measures of location](https://www.itl.nist.gov/div898/handbook/eda/section3/eda351.htm).
    """
    values = frame[fields]
    batches = values.groupby(frame[group], sort=False, observed=True, dropna=True)
    medians = batches.median()
    counts = batches.count()
    offsets = medians.reindex(frame[group])
    offsets.index = values.index
    strata = [
        {
            "level": label,
            "n": counts.loc[label].to_dict(),
            "median": {field: None if pd.isna(value) else float(value) for field, value in row.items()},
        }
        for label, row in medians.iterrows()
    ]
    return values - offsets, {
        "group": group,
        "n_missing_group": int(frame[group].isna().sum()),
        "strata": strata,
    }


def medication_values(series, medication, method, value, labels):
    r"""Derive a quantitative trait under a study-specified treatment rule.

    Notes
    -----
    For a treated observation $y_i$, the derived value is

    $$
    y_i^\star=\begin{cases}
    y_i+a & \text{add},\\
    y_i/f & \text{divide with }f>0,\\
    \text{missing} & \text{exclude}.
    \end{cases}
    $$

    Untreated values are retained. A missing medication code or
    measurement gives a missing derived value.

    References
    ----------
    [Tobin et al. (2005), adjustment for treatment effects](https://doi.org/10.1002/sim.2165).
    """
    if method not in ("add", "divide", "exclude"):
        raise InputError("Medication method must be add, divide or exclude")
    if method == "exclude":
        if value is not None:
            raise InputError("Omit value when excluding treated observations")
    elif isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
        raise InputError("Specify a finite numeric correction value")
    elif method == "divide" and value <= 0:
        raise InputError("Medication divisor must be positive")

    indicator = binary_indicator(medication, labels)
    treated = indicator.eq(1).fillna(False)
    adjusted = series.astype(float).mask(indicator.isna())
    if method == "add":
        adjusted.loc[treated] += value
    elif method == "divide":
        adjusted.loc[treated] /= value
    else:
        adjusted.loc[treated] = np.nan
    if np.isinf(adjusted).any():
        raise InputError("Non-finite medication-adjusted measurement")
    return adjusted, {
        "method": method,
        "medication": medication.name,
        "labels": list(labels),
        "value": value,
        "n_treated": int(treated.sum()),
        "n_untreated": int(indicator.eq(0).sum()),
        "n_unknown": int(indicator.isna().sum()),
        "n_treated_observed": int((treated & series.notna()).sum()),
        "n": int(adjusted.count()),
    }


def residualize_frame(frame, field, covariates):
    """Fit a continuous outcome using numerical and reference-coded categorical predictors."""
    complete = frame[[field, *covariates]].dropna()
    levels = {
        name: sorted(complete[name].unique()) for name, kind in covariates.items() if kind == "categorical"
    }
    width = 1 + len(covariates) - len(levels) + sum(max(0, len(x) - 1) for x in levels.values())
    if len(complete) <= width:
        raise InputError("OLS needs more complete individuals than fitted coefficients")

    terms = [{"term": "intercept"}]
    columns = [np.ones(len(complete))]
    for name in covariates:
        if name in levels:
            for label in levels[name][1:]:
                terms.append({"field": name, "level": label})
                columns.append(complete[name].eq(label).to_numpy(dtype=float))
        else:
            terms.append({"field": name})
            columns.append(complete[name].to_numpy(dtype=float))
    try:
        residuals, coefficients = ols_residuals(complete[field], np.column_stack(columns))
    except (ValueError, np.linalg.LinAlgError) as exc:
        raise InputError(f"{field}: {exc}") from exc
    values = pd.Series(residuals, index=complete.index).reindex(frame.index)
    for term, coefficient in zip(terms, coefficients):
        term["estimate"] = float(coefficient)
    return values, {
        "n": len(complete),
        "df_resid": len(complete) - width,
        "coefficients": terms,
        "reference_levels": {name: labels[0] for name, labels in levels.items()},
    }


def apply_by_stratum(frame, group, operation):
    """Apply a fitted operation on each observed stratum and restore input row order."""
    if group is None:
        return operation(frame)
    values = pd.Series(np.nan, index=frame.index)
    strata = []
    for label, part in frame.groupby(group, sort=False, observed=True, dropna=True):
        try:
            result, record = operation(part)
        except InputError as exc:
            raise InputError(f"{group}={label}: {exc}") from exc
        values.loc[part.index] = np.asarray(result, dtype=float)
        strata.append({"level": label, **record})
    if not strata:
        raise InputError(f"No observed strata for {group}")
    return values, {
        "group": group,
        "n": int(values.count()),
        "n_missing_group": int(frame[group].isna().sum()),
        "strata": strata,
    }
