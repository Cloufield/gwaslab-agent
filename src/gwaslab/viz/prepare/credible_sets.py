"""Fine-mapping PIP points of one region (``plot_pipcs``).

pandas/numpy only. Input is the PIP / credible-set table written by ``read_pipcs``.
"""

from __future__ import annotations

from typing import Optional, Tuple

import pandas as pd

from gwaslab.common.errors import InputError

Region = Tuple[int, int, int]


def pip_points(pipcs: pd.DataFrame, *, region: Optional[Region] = None,
               locus: Optional[str] = None) -> Tuple[pd.DataFrame, Region]:
    """Rows of one region with ``CS`` (credible-set index, 0 = none) and the region.

    Parameters
    ----------
    pipcs : DataFrame
        ``CHR``, ``POS``, ``PIP``, ``CREDIBLE_SET_INDEX`` (``LOCUS``, ``CS_CATEGORY``
        optional).
    region : (chr, start, end), optional
        Window to keep.
    locus : str, optional
        Value of ``LOCUS`` to keep; its span is the region when ``region`` is omitted.

    Returns
    -------
    (DataFrame, (int, int, int))

    Raises
    ------
    InputError
        Missing columns, an unknown locus, a region spanning chromosomes, or no rows.
    """
    miss = [c for c in ("CHR", "POS", "PIP", "CREDIBLE_SET_INDEX") if c not in pipcs.columns]
    if miss:
        raise InputError(f"PIP table has no column(s) {', '.join(miss)} (write it with read_pipcs)")
    df = pipcs
    if locus is not None:
        if "LOCUS" not in df.columns:
            raise InputError("locus= needs a LOCUS column in the PIP table")
        df = df.loc[df["LOCUS"].astype("string") == str(locus)]
        if df.empty:
            raise InputError(f"no rows with LOCUS == {locus!r}")
    if region is not None:
        c, s, e = region
        df = df.loc[(pd.to_numeric(df["CHR"], errors="coerce") == int(c)) & (df["POS"] >= s) & (df["POS"] <= e)]
    if df.empty:
        raise InputError("no PIP rows in the requested region")
    if df["CHR"].nunique() > 1:
        raise InputError("PIP rows span several chromosomes; give region= or locus=")
    if region is None:
        region = (int(df["CHR"].iloc[0]), int(df["POS"].min()), int(df["POS"].max()))
    out = df.copy()
    out["CS"] = pd.to_numeric(out["CREDIBLE_SET_INDEX"], errors="coerce").fillna(0).astype(int)
    return out.sort_values("CS"), region
