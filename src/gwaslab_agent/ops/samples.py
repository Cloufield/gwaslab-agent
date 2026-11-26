"""One-to-one alignment of keyed sample tables."""

from gwaslab_agent.common.errors import InputError


def join_samples(left, right, fields, *, how="inner"):
    keys = [k for k in ("FID", "IID") if k in left and k in right]
    if left.duplicated(keys).any() or right.duplicated(keys).any():
        raise InputError(f"Duplicate sample keys when matching on {keys}; supply FID on both sides")
    overlap = set(fields) & set(left)
    if overlap:
        raise InputError(f"Ambiguous repeated fields across sample tables: {sorted(overlap)}")
    if set(fields) - set(right):
        raise InputError(f"Missing sample fields: {sorted(set(fields) - set(right))}")
    carried = ["FID"] if "FID" in right and "FID" not in left else []
    return left.merge(right[keys + carried + list(fields)], on=keys, how=how, validate="one_to_one")
