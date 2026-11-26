"""Field roles, missing codes and binary encoding for sample phenotypes."""

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError


def _label_mask(values, label):
    result = values.astype("string").eq(str(label)).fillna(False)
    if isinstance(label, (int, float, np.number)):
        result |= pd.to_numeric(values, errors="coerce").eq(label).fillna(False)
    return result


def binary_indicator(values, labels):
    """Encode a declared negative/positive pair and preserve unknown status."""
    if not isinstance(labels, (tuple, list)) or len(labels) != 2:
        raise InputError(f"{values.name} needs two binary labels (negative, positive)")
    if any(not pd.api.types.is_scalar(label) or pd.isna(label) for label in labels):
        raise InputError(f"Missing or invalid binary labels for {values.name}")
    negative, positive = (_label_mask(values, label) for label in labels)
    if (
        str(labels[0]) == str(labels[1])
        or labels[0] == labels[1]
        or (negative & positive).any()
        or (values.notna() & ~(negative | positive)).any()
    ):
        raise InputError(f"Invalid or ambiguous binary labels for {values.name}")
    return positive.astype("Int8").mask(values.isna())


def prepare_fields(frame, traits, covariates, binary_labels, missing):
    """Validate declared fields and normalize missing, numeric and binary values."""
    fields = {**traits, **covariates}
    if (
        set(traits) & set(covariates)
        or set(fields) & {"FID", "IID"}
        or set(fields) - set(frame)
        or set(missing) - set(fields)
    ):
        raise InputError("Declare distinct existing non-ID fields and missing codes for declared fields")
    if set(traits.values()) - {"quantitative", "binary"}:
        raise InputError("Trait type must be quantitative or binary")
    if set(covariates.values()) - {"quantitative", "categorical"}:
        raise InputError("Covariate type must be quantitative or categorical")
    if any(traits.get(name) != "binary" for name in binary_labels):
        raise InputError("Case/control labels require a declared binary trait")
    for name, kind in fields.items():
        values = frame[name]
        codes = missing.get(name, ())
        if pd.api.types.is_scalar(codes):
            codes = (codes,)
        is_missing = values.astype("string").isin(("", ".", "NA", "NaN"))
        for code in codes:
            is_missing |= _label_mask(values, code)
        values = values.mask(is_missing)
        if kind == "categorical":
            frame[name] = values.astype("string")
        elif kind == "quantitative":
            numeric = pd.to_numeric(values, errors="coerce")
            if (values.notna() & numeric.isna()).any() or np.isinf(numeric.dropna()).any():
                raise InputError(f"{name} requires finite numeric values or a declared missing code")
            frame[name] = numeric
        else:
            frame[name] = binary_indicator(values, binary_labels.get(name, (0, 1)))
    return frame
