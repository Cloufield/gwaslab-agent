"""Lead-locus overlap across studies (``SumstatsMulti.plot_lead_overlap``, an UpSet plot).

pandas/numpy only. The leads themselves come from ``gwaslab_agent.ops.signals.get_lead``, called
by the op; here they are merged into loci by position and counted per combination of
studies.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError


def merge_lead_loci(leads: Mapping[str, pd.DataFrame], *, window_kb: float = 500) -> pd.DataFrame:
    """Merge the leads of several studies into loci by position.

    Leads are sorted by chromosome and position; a lead starts a new locus when it is on
    another chromosome or more than ``window_kb`` from the previous lead (of any study).
    Loci chain: leads at 0, 400 and 800 kb form one locus with ``window_kb=500``.

    Parameters
    ----------
    leads : mapping of str to DataFrame
        Study name -> its lead variants, with ``CHR`` and ``POS``. Order = study order.
    window_kb : float
        Largest gap (kb) between neighbouring leads of one locus.

    Returns
    -------
    DataFrame
        One row per lead: ``STUDY``, ``CHR``, ``POS``, ``SNPID`` (when present) and
        ``LOCUS`` (0, 1, ... in genome order).
    """
    frames = []
    for name, df in leads.items():
        missing = [c for c in ("CHR", "POS") if c not in df.columns]
        if missing:
            raise InputError(f"leads of {name} have no column(s) {', '.join(missing)}")
        cols = [c for c in ("SNPID", "CHR", "POS") if c in df.columns]
        frames.append(df[cols].assign(STUDY=str(name)))
    cols = ["STUDY", "CHR", "POS", "SNPID", "LOCUS"]
    if not frames or all(f.empty for f in frames):
        return pd.DataFrame({c: pd.Series(dtype="int64" if c in ("POS", "LOCUS") else "object") for c in cols})
    merged = pd.concat([f for f in frames if not f.empty], ignore_index=True)
    if "SNPID" not in merged.columns:
        merged["SNPID"] = pd.NA
    merged = merged.sort_values(["CHR", "POS"], kind="mergesort").reset_index(drop=True)
    pos = merged["POS"].to_numpy(dtype="int64")
    chrom = merged["CHR"].to_numpy()
    new = np.ones(len(merged), dtype=bool)
    new[1:] = (chrom[1:] != chrom[:-1]) | (np.diff(pos) > window_kb * 1000)
    merged["LOCUS"] = np.cumsum(new) - 1
    return merged[cols]


@dataclass
class LeadOverlap:
    """Exclusive intersections of studies over lead loci (one UpSet column each).

    Attributes
    ----------
    studies : list of str
        Study order (matrix rows, top to bottom).
    matrix : numpy.ndarray of bool
        ``(n_intersections, n_studies)``: which studies have a lead in the loci of each
        intersection; intersections in plot order (largest first).
    size : numpy.ndarray of int
        Loci in each intersection (each locus is counted in exactly one).
    set_size : numpy.ndarray of int
        Loci with a lead of each study.
    loci : DataFrame
        :func:`merge_lead_loci` output.
    """

    studies: list
    matrix: np.ndarray
    size: np.ndarray
    set_size: np.ndarray
    loci: pd.DataFrame


def lead_overlap(leads: Mapping[str, pd.DataFrame], *, window_kb: float = 500,
                 studies: Sequence[str] = ()) -> LeadOverlap:
    """Count lead loci per combination of studies.

    Parameters
    ----------
    leads : mapping of str to DataFrame
        Study name -> its lead variants (``CHR``, ``POS``).
    window_kb : float
        Merge window of :func:`merge_lead_loci`.
    studies : sequence of str, optional
        Study order; the keys of ``leads`` by default. Studies without leads keep a row.

    Returns
    -------
    LeadOverlap
        Intersections sorted by size (largest first), then by number of studies, then by
        study order.
    """
    names = [str(s) for s in (studies or list(leads))]
    loci = merge_lead_loci(leads, window_kb=window_kb)
    n_loci = int(loci["LOCUS"].max()) + 1 if len(loci) else 0
    member = np.zeros((n_loci, len(names)), dtype=bool)
    index = {s: i for i, s in enumerate(names)}
    for locus, study in zip(loci["LOCUS"].to_numpy(dtype="int64"), loci["STUDY"]):
        if study in index:
            member[locus, index[study]] = True
    member = member[member.any(axis=1)]
    if len(member) == 0:
        empty = np.zeros((0, len(names)), dtype=bool)
        return LeadOverlap(names, empty, np.zeros(0, dtype="int64"), np.zeros(len(names), dtype="int64"), loci)
    combos, size = np.unique(member, axis=0, return_counts=True)
    # largest first; ties: fewer studies first, then the combination of the earliest studies
    weights = 2 ** np.arange(len(names))[::-1]
    order = np.lexsort((-(combos @ weights), combos.sum(axis=1), -size))
    return LeadOverlap(names, combos[order], size[order].astype("int64"), member.sum(axis=0).astype("int64"), loci)


__all__ = ["LeadOverlap", "lead_overlap", "merge_lead_loci"]
