"""Rows of the effect-size (forest-style) plot: one block per variant, one row per study.

pandas/numpy only. Used by :func:`gwaslab_agent.viz.plots.effect.plot_effect`.
"""

from __future__ import annotations

import re
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError

MAX_VARIANTS = 100


ORDERS = ("position", "given", "effect", "p")


def _given_rank(df: pd.DataFrame, ids: Sequence[str]) -> pd.Series:
    """Position in ``ids`` of each row (by SNPID or rsID, else CHR:POS); unmatched rows last."""
    rank = pd.Series(np.inf, index=df.index)
    for i, v in reversed(list(enumerate(str(x) for x in ids))):
        hit = pd.Series(False, index=df.index)
        for col in ("SNPID", "rsID"):
            if col in df.columns:
                hit |= df[col].astype("string").eq(v).fillna(False)
        m = re.match(r"^(?:chr)?(\w+?)[:_-](\d+)", v, flags=re.IGNORECASE)
        if m is not None and m.group(1).isdigit() and {"CHR", "POS"} <= set(df.columns):
            hit |= (pd.to_numeric(df["CHR"], errors="coerce").eq(int(m.group(1)))
                    & pd.to_numeric(df["POS"], errors="coerce").eq(int(m.group(2)))).fillna(False)
        rank[hit.to_numpy()] = i
    return rank


def _variant_key(df: pd.DataFrame, *, label: str, order: str, ids: Optional[Sequence[str]]) -> pd.Series:
    """Sort key of each variant (one value per ``label``), smallest at the top."""
    if order == "position":
        keys = [c for c in ("CHR", "POS") if c in df.columns]
        first = df.sort_values(keys + [label], kind="stable").drop_duplicates(label)[label]
        return pd.Series(np.arange(len(first), dtype=float), index=first.to_numpy())
    if order == "given":
        if not ids:
            raise UsageError('order="given" needs variant_ids (the order to draw)')
        return _given_rank(df, ids).groupby(df[label].to_numpy()).min()
    if order == "effect":  # largest |BETA| (in any study) on top
        return -df["BETA"].abs().groupby(df[label].to_numpy()).max()
    # order == "p": smallest P (in any study) on top
    if "MLOG10P" in df.columns:
        return -pd.to_numeric(df["MLOG10P"], errors="coerce").groupby(df[label].to_numpy()).max()
    if "P" in df.columns:
        return pd.to_numeric(df["P"], errors="coerce").groupby(df[label].to_numpy()).min()
    raise InputError('order="p" needs column P or MLOG10P', hint_op="qc.fill_data")


def effect_rows(data: pd.DataFrame, *, label: str, hue: Optional[str] = None, gap: float = 1.0,
                order: str = "position", ids: Optional[Sequence[str]] = None,
                group: Optional[str] = None) -> pd.DataFrame:
    """Order the variants and give each row a y position.

    Parameters
    ----------
    data : DataFrame
        One row per variant (or per variant and study when ``hue`` is set); BETA, SE.
    label : str
        Column naming the variant (tick label); rows with the same label form a block.
    hue : str, optional
        Column separating rows within a block (e.g. ``STUDY``).
    gap : float
        Empty rows between blocks.
    order : {"position", "given", "effect", "p"}
        Variant order from the top: CHR/POS; the order of ``ids``; largest |BETA| first;
        smallest P first (over the studies of a variant).
    ids : sequence of str, optional
        Variant IDs for ``order="given"`` (SNPID, rsID or ``chr:pos``).
    group : str, optional
        Column grouping the variants: groups are drawn in the order of their first
        variant, each under a heading row; a variant takes its first row's group.

    Returns
    -------
    DataFrame
        Input rows with BETA/SE present, plus ``Y`` (top block has the largest Y) and
        ``BLOCK_Y`` (the block centre, where its tick goes). ``attrs["headings"]`` lists
        ``(group name, y)`` of the heading rows (empty without ``group``).

    Raises
    ------
    InputError
        Missing columns, no rows, or more than :data:`MAX_VARIANTS` variants.
    UsageError
        Unknown ``order``, or ``order="given"`` without ``ids``.
    """
    if order not in ORDERS:
        raise UsageError(f"order must be one of {', '.join(ORDERS)}; got {order!r}")
    miss = [c for c in ("BETA", "SE", label) + ((hue,) if hue else ()) + ((group,) if group else ())
            if c not in data.columns]
    if miss:
        raise InputError(f"effect plot needs column(s) {', '.join(miss)}")
    df = data.dropna(subset=["BETA", "SE"])
    if df.empty:
        raise InputError("no variant with both BETA and SE to plot")
    n_var = df[label].nunique()
    if n_var > MAX_VARIANTS:
        raise InputError(f"too many variants to plot ({n_var}); the maximum is {MAX_VARIANTS} "
                         "(select some with variant_ids)")
    key = _variant_key(df, label=label, order=order, ids=ids)
    df = df.assign(_VKEY=df[label].map(key).astype(float).fillna(np.inf).to_numpy())
    within = [hue] if hue else []
    if group:
        groups = df.sort_values(["_VKEY", label], kind="stable").drop_duplicates(label).set_index(label)[group]
        df = df.assign(_GROUP=df[label].map(groups).astype("string").fillna("NA").to_numpy())
        rank = {g: i for i, g in enumerate(dict.fromkeys(df.sort_values(["_VKEY", label], kind="stable")["_GROUP"]))}
        df = df.assign(_GRANK=df["_GROUP"].map(rank))
        df = df.sort_values(["_GRANK", "_VKEY", label] + within, kind="stable")
    else:
        df = df.sort_values(["_VKEY", label] + within, kind="stable")
    df = df.reset_index(drop=True)
    y = 0.0
    ys = np.zeros(len(df))
    centres = {}
    headings = []
    current = None
    for name, g in df.groupby(label, sort=False):
        if group and g["_GROUP"].iloc[0] != current:
            current = g["_GROUP"].iloc[0]
            headings.append((str(current), -y))
            y += 1
        start = y
        for p in g.index:
            ys[p] = y
            y += 1
        centres[name] = (start + y - 1) / 2
        y += gap
    df = df.drop(columns=[c for c in ("_VKEY", "_GROUP", "_GRANK") if c in df.columns])
    df["Y"] = -ys
    df["BLOCK_Y"] = -df[label].map(centres).astype(float)
    df.attrs["headings"] = headings
    return df
