"""Fine-mapping PIP points of one region (``plot_pipcs``).

pandas/numpy only. Input is the PIP / credible-set table written by ``read_pipcs``.
"""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

import pandas as pd

from gwaslab_agent.common.errors import InputError

Region = Tuple[int, int, int]

#: Largest distance (bp) between a credible set's top variant and the lead it is paired with.
PAIR_WINDOW_BP = 250_000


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


def pair_sets_with_leads(pts: pd.DataFrame, leads: Sequence[float],
                         window_bp: float = PAIR_WINDOW_BP) -> Dict[int, int]:
    """Credible set -> index of the lead it belongs to, by position.

    Each set is represented by its top-PIP variant; pairs are taken nearest first, each set
    and each lead at most once, and only within ``window_bp``. Sets without a lead nearby
    stay unpaired.

    Parameters
    ----------
    pts : pandas.DataFrame
        :func:`pip_points` output (``POS``, ``PIP``, ``CS``).
    leads : sequence of float
        Lead positions (bp), in lead order.
    """
    sets = pts.loc[pts["CS"] > 0]
    if sets.empty or not len(leads):
        return {}
    top = sets.loc[sets.groupby("CS")["PIP"].idxmax(), ["CS", "POS"]]
    pairs = sorted((abs(float(pos) - float(lead)), int(cs), i)
                   for cs, pos in zip(top["CS"], top["POS"]) for i, lead in enumerate(leads))
    paired: Dict[int, int] = {}
    for dist, cs, i in pairs:
        if dist <= window_bp and cs not in paired and i not in paired.values():
            paired[cs] = i
    return paired
