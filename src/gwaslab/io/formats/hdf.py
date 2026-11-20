"""Readers for GWASLab rsID lookup and PRS-CS reference panel HDF5 layouts."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab.common.extras import missing_extra


def open_rsid_store(path, mode="r", **options):
    """Open the per-chromosome PyTables store containing rsID lookup groups."""
    try:
        return pd.HDFStore(path, mode=mode, **options)
    except ImportError as exc:
        raise missing_extra("tables") from exc


def rsid_group_key(group: int) -> str:
    """Return the on-disk key for one rsID modulo group."""
    return f"group_{group}"


def read_rsid_group(path, group: int) -> pd.DataFrame | None:
    """Read one rsID lookup group if it is present."""
    with open_rsid_store(path) as store:
        key = rsid_group_key(group)
        return store[key] if key in store else None


def iter_prscs_blocks(ref_dir, panel: str, chrom: int, *, variant_ids):
    """Yield selected blocks in file order, with the corresponding variant IDs."""
    try:
        import h5py
    except ImportError as exc:
        raise missing_extra("h5py") from exc

    path = Path(ref_dir) / f"ldblk_{panel}_chr{chrom}.hdf5"
    with h5py.File(path, "r") as store:
        for block in range(1, len(store) + 1):
            group = store[f"blk_{block}"]
            snps = pd.Index(group["snplist"].asstr()[()])
            indices = np.flatnonzero(snps.isin(variant_ids))
            if indices.size:
                values = np.asarray(group["ldblk"][indices, :], dtype=float)[:, indices]
                yield snps[indices], values
