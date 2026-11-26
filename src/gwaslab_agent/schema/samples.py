"""Sample identity and PLINK ID aliases."""

from gwaslab_agent.common.errors import InputError


def sample_keys(frame):
    """Find the family/individual key and require one complete key per sample."""
    iid = next((c for c in ("IID", "#IID") if c in frame), None)
    if iid is None:
        raise InputError("Sample table requires an IID column")
    keys = [c for c in ("FID", "#FID") if c in frame] + [iid]
    ids = frame[keys]
    if ids.isna().any().any() or ids.eq("").any().any() or ids.duplicated().any():
        raise InputError(f"Missing or duplicate sample key: {', '.join(keys)}")
    return keys


def canonical_ids(frame):
    frame = frame.rename(columns={"#FID": "FID", "#IID": "IID"})
    if not frame.columns.is_unique:
        raise InputError("Ambiguous sample ID column names")
    sample_keys(frame)
    return frame
