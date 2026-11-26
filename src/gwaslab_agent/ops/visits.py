"""Keyed assembly and visit selection for longitudinal phenotype tables."""

import pandas as pd

from gwaslab_agent.common.errors import InputError


def check_keys(frame, keys, source):
    """Require one row per complete key and identify a conflicting record."""
    missing = frame[keys].isna().any(axis=1) | frame[keys].eq("").any(axis=1)
    duplicate = frame.duplicated(keys, keep=False)
    for mask, issue in ((missing, "Missing"), (duplicate, "Duplicate")):
        if mask.any():
            example = frame.loc[mask, keys].iloc[0].to_dict()
            raise InputError(f"{source}: {issue} key {example}")


def align_source(frame, roster, keys, source):
    """Map source identities onto roster keys, including many visits per person."""
    source_keys = [k for k in ("FID", "IID") if k in frame]
    overlap = (set(roster) & set(frame)) - set(source_keys)
    if overlap:
        raise InputError(f"{source}: fields already present in participant table {sorted(overlap)}")
    common = [k for k in keys if k in source_keys]
    if common == ["IID"]:
        for identities in (roster[keys], frame[source_keys].drop_duplicates()):
            check_keys(identities, common, source)
    retained = frame.drop(columns=[k for k in source_keys if k not in keys])
    aligned = retained.merge(roster[keys], on=common, how="inner", validate="many_to_one")
    return aligned, len(frame) - len(aligned)


def add_columns(anchor, source, keys, name):
    """Left-join fields and count matching input rows."""
    overlap = (set(anchor) & set(source)) - set(keys)
    if overlap:
        raise InputError(f"{name}: fields already present {sorted(overlap)}")
    matched = source[keys].merge(anchor[keys], on=keys, validate="one_to_one")
    return anchor.merge(source, on=keys, how="left", validate="one_to_one"), len(matched)


def summarize_visits(visits, keys, date, fields, *, rule, baseline=None, complete=None, tie_break=None):
    """Return one selected visit or per-field means and their contributing dates."""
    if rule == "mean":
        parts = []
        for field in fields:
            observed = visits.dropna(subset=[field]).groupby(keys, sort=False)
            part = observed[field].mean().to_frame()
            part[f"{field}_N"] = observed.size()
            part[f"{field}_FIRST_DATE"] = observed[date].min()
            part[f"{field}_LAST_DATE"] = observed[date].max()
            parts.append(part)
        return pd.concat(parts, axis=1).reset_index()
    if rule == "baseline":
        selected = visits.loc[visits["VISIT"].eq(str(baseline))]
    else:
        eligible = visits.dropna(subset=complete)
        latest = eligible.groupby(keys, sort=False)[date].transform("max")
        selected = eligible.loc[eligible[date].eq(latest)]
        tied = selected.duplicated(keys, keep=False)
        if tied.any():
            if not tie_break:
                raise InputError("Same-date latest visits require a tie_break field")
            check_keys(selected.loc[tied], [*keys, tie_break], "latest_complete tie_break")
            selected = selected.sort_values(tie_break).drop_duplicates(keys, keep="last")
    columns = list(dict.fromkeys([*keys, "VISIT", date, *fields]))
    return selected[columns]
