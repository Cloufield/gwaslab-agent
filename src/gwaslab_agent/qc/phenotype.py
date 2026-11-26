"""Field summaries and sample-key diagnostics for individual phenotypes."""

import pandas as pd

from gwaslab_agent.common.errors import InputError


def key_issues(frame):
    """Return one-based data-row positions for incomplete or repeated keys."""
    frame = frame.rename(columns={"#FID": "FID", "#IID": "IID"})
    if "IID" not in frame:
        raise InputError("Sample table requires an IID column")
    ids = frame[[k for k in ("FID", "IID") if k in frame]].reset_index(drop=True)
    incomplete = ids.isna().any(axis=1) | ids.eq("").any(axis=1)
    duplicate = ids.duplicated(keep=False) & ~incomplete
    problems = ids.loc[incomplete | duplicate].copy()
    problems.insert(0, "ROW", problems.index + 1)
    problems["ISSUE"] = duplicate.loc[problems.index].map({True: "duplicate", False: "missing"})
    return problems.reset_index(drop=True)


def field_qc(frame, fields):
    """Summarize each declared field on the current sample."""
    rows = []
    for name, kind in fields.items():
        values = frame[name].dropna()
        row = {
            "FIELD": name,
            "TYPE": kind,
            "N": len(values),
            "N_MISSING": len(frame) - len(values),
            "MISSING_RATE": frame[name].isna().mean(),
            "N_UNIQUE": values.nunique(),
        }
        if kind == "quantitative":
            row.update(MEAN=values.mean(), SD=values.std(), MIN=values.min(), MAX=values.max())
        elif kind == "binary":
            row.update(N_CASE=int(values.sum()), N_CONTROL=int(len(values) - values.sum()))
        rows.append(row)
    return pd.DataFrame(rows)


def missing_by_group(frame, fields, group):
    """Count missing records and total records per group and declared field."""
    if frame.empty:
        raise InputError("Missingness requires at least one individual")
    labels = (
        pd.Series("All", index=frame.index)
        if group is None
        else frame[group].astype("string").fillna("(missing)")
    )
    missing = frame[fields].isna().groupby(labels, sort=False).sum()
    totals = labels.value_counts().reindex(missing.index)
    return missing, totals


def pairwise_correlation(frame, fields):
    """Return Pearson correlations and the complete N for each pair of fields."""
    values = frame[fields]
    valid = values.notna().astype("int64")
    return values.corr(min_periods=2), valid.T @ valid


def range_outliers(frame, keys, bounds):
    """Return flagged measurements by sample key for user-defined inclusive ranges."""
    flags = []
    for name, (lower, upper) in bounds.items():
        if pd.isna(lower) or pd.isna(upper) or lower > upper:
            raise InputError(f"Invalid range for {name}")
        values = frame[name]
        outside = values.notna() & ~values.between(lower, upper)
        flags.append(
            frame.loc[outside, keys].assign(FIELD=name, VALUE=values[outside], LOWER=lower, UPPER=upper)
        )
    return (
        pd.concat(flags, ignore_index=True)
        if flags
        else pd.DataFrame(columns=[*keys, "FIELD", "VALUE", "LOWER", "UPPER"])
    )
