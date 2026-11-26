"""The one input clean-up of every association plot (pandas/numpy only).

Manhattan, Miami, MQQ, QQ, SNP density, regional and stacked panels all start from
:func:`plottable`, so a given sumstats table gives the same points in every plot:

- ``CHR`` becomes a chromosome number through the species map of
  ``gwaslab_agent.schema.chromosomes.Chromosomes`` (``chr`` prefix and case ignored; human:
  X/Y/MT -> 23/24/25), ``POS`` a number; rows where either fails, or whose number is not
  a chromosome of the species (``CHR`` 0, negative or beyond the map), are dropped.
- ``y`` is ``MLOG10P``, or ``-log10(P)`` when only ``P`` exists (a transformation, not
  QC: the sumstats are not modified). Missing and negative values (P > 1) are dropped.
- ``P = 0`` (``y = inf``) is not dropped: such variants are drawn at the largest finite
  ``y``, and the note points to ``qc.fill_data``, which computes ``MLOG10P`` from
  ``BETA``/``SE`` without underflow.
- Duplicated variants (same ``CHR``, ``POS``, ``EA``, ``NEA``) are drawn once, the most
  significant copy kept, so a duplicate never hides under (or on top of) its twin.

Every change is counted in :attr:`Plottable.notes`; plots write the notes to their log.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, Iterable, List, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError

DEFAULT_SPECIES = "homo sapiens"
#: ``y`` given to P = 0 when no variant has a finite one (-log10 of the smallest double).
Y_FOR_P0 = 324.0


@lru_cache(maxsize=None)
def _maps(species: str):
    from gwaslab_agent.schema.chromosomes import Chromosomes

    chroms = Chromosomes(species)
    to_number = {k.upper(): int(v) for k, v in chroms.get_chr_to_number_dict().items()}
    to_name = {int(k): str(v) for k, v in chroms.get_number_to_chr_dict().items()}
    return to_number, to_name


def chrom_numbers(chrom: pd.Series, species: Optional[str] = None) -> pd.Series:
    """Chromosome numbers of ``chrom`` (``Int64``; ``<NA>`` where not a chromosome of ``species``).

    Numeric values are kept; text is upper-cased, stripped of a ``chr`` prefix and mapped
    with the species map (human by default: ``X``/``Y``/``MT``/``M`` -> 23/24/25/25).
    """
    to_number, _ = _maps((species or DEFAULT_SPECIES).lower())
    with np.errstate(invalid="ignore"):
        if pd.api.types.is_numeric_dtype(chrom) and not isinstance(chrom.dtype, pd.CategoricalDtype):
            return pd.to_numeric(chrom, errors="coerce").astype("Int64")
        text = chrom.astype("string").str.strip().str.upper().str.replace(r"^CHR", "", regex=True)
        numeric = pd.to_numeric(text, errors="coerce")
        return numeric.fillna(text.map(to_number)).astype("Int64")


def chromosome_names(numbers: Iterable, species: Optional[str] = None) -> Dict[int, str]:
    """Tick label of each chromosome number (human: 23 -> X, 24 -> Y, 25 -> MT)."""
    _, to_name = _maps((species or DEFAULT_SPECIES).lower())
    return {int(c): to_name.get(int(c), str(int(c))) for c in numbers}


def significance(df: pd.DataFrame, *, op_name: str = "plot") -> pd.Series:
    """``MLOG10P`` as float, or ``-log10(P)`` when the frame has only ``P``.

    Raises
    ------
    InputError
        Neither ``MLOG10P`` nor ``P`` exists (``qc.fill_data`` derives ``P`` from ``Z`` or ``CHISQ``).
    """
    if "MLOG10P" in df.columns:
        return pd.to_numeric(df["MLOG10P"], errors="coerce").astype("float64")
    if "P" in df.columns:
        p = pd.to_numeric(df["P"], errors="coerce").astype("float64")
        with np.errstate(divide="ignore", invalid="ignore"):
            return -np.log10(p)
    raise InputError(f"{op_name} needs column MLOG10P or P", hint_op="qc.fill_data",
                     hint_command="gwaslab-agent qc fill-data --in IN.gsf --cols P --out IN.gsf (needs Z or CHISQ)")


@dataclass
class Plottable:
    """Output of :func:`plottable`.

    Attributes
    ----------
    frame : DataFrame
        Kept rows (original index and order) with numeric ``CHR`` (int64) and ``POS``
        (int64) when positions are used, float ``y``, and the requested columns.
    notes : list of str
        One line per change (rows dropped, P = 0 drawn at the top, duplicates).
    """

    frame: pd.DataFrame
    notes: List[str] = field(default_factory=list)

    def log_to(self, log) -> None:
        """Write the notes to a ``gwaslab_agent.common.log.Log`` (nothing when there are none)."""
        for note in self.notes:
            log.write(f" -{note}")


def _duplicated(out: pd.DataFrame, ea: pd.Series, nea: pd.Series) -> np.ndarray:
    """Copies of a variant (same CHR, POS, EA, NEA) after the one with the highest y.

    Only rows sharing CHR and POS with another row can be copies, so the allele strings are
    compared for those alone (cheap on genome-wide data, where nearly all positions are unique).
    """
    chrom, pos = out["CHR"].to_numpy(dtype="float64"), out["POS"].to_numpy(dtype="float64")
    candidates = np.flatnonzero(pd.Series(chrom * 1e10 + pos).duplicated(keep=False).to_numpy())
    dup = np.zeros(len(out), dtype=bool)
    if candidates.size:
        key = pd.DataFrame({"CHR": chrom[candidates], "POS": pos[candidates],
                            "EA": ea.iloc[candidates].astype("string").to_numpy(),
                            "NEA": nea.iloc[candidates].astype("string").to_numpy()})
        order = np.argsort(-out["y"].to_numpy()[candidates], kind="stable")
        dup[candidates[order]] = key.iloc[order].duplicated().to_numpy()
    return dup


def plottable(df: pd.DataFrame, *, y: Optional[pd.Series] = None, species: Optional[str] = None,
              positions: bool = True, columns: Optional[Iterable[str]] = None,
              dedup: bool = True, op_name: str = "plot") -> Plottable:
    """Rows of ``df`` that can be plotted, with numeric coordinates and ``y`` (``df`` is not modified).

    Parameters
    ----------
    df : DataFrame
        Sumstats: ``CHR``/``POS`` (when ``positions``), ``MLOG10P`` or ``P`` (unless ``y``),
        ``EA``/``NEA`` for duplicate detection.
    y : Series, optional
        y values aligned with ``df`` (SNP density); :func:`significance` by default. P = 0
        handling applies only to the default.
    species : str, optional
        Species of the chromosome map; human by default.
    positions : bool
        Need ``CHR`` and ``POS`` (False for the QQ plot, which uses only ``y``).
    columns : iterable of str, optional
        Columns of ``df`` carried over; all columns when omitted. Missing ones are skipped.
    dedup : bool
        Draw duplicated variants once.

    Returns
    -------
    Plottable
    """
    from_significance = y is None
    yv = significance(df, op_name=op_name) if from_significance else pd.to_numeric(y, errors="coerce").astype("float64")
    yv = pd.Series(yv.to_numpy(dtype="float64"), index=df.index)
    keep_cols = list(df.columns) if columns is None else [c for c in dict.fromkeys(columns) if c in df.columns]
    out = df[keep_cols].copy() if keep_cols else pd.DataFrame(index=df.index)
    notes: List[str] = []
    ok = np.ones(len(df), dtype=bool)
    if positions:
        chrom = chrom_numbers(df["CHR"], species)
        pos = pd.to_numeric(df["POS"], errors="coerce")
        out["CHR"], out["POS"] = chrom, pos
        _, to_name = _maps((species or DEFAULT_SPECIES).lower())
        known = chrom.isin(list(to_name)).fillna(False).to_numpy(dtype=bool)
        bad = (chrom.isna() | pos.isna()).to_numpy() | ~known
        if bad.any():
            notes.append(f"Variants without a valid CHR/POS, not plotted: {int(bad.sum())}")
        ok &= ~bad

    y_arr = yv.to_numpy()
    is_inf = np.isposinf(y_arr) & ok
    if from_significance and is_inf.any():
        finite = y_arr[ok & np.isfinite(y_arr)]
        top = float(finite.max()) if finite.size else Y_FOR_P0
        y_arr = np.where(is_inf, top, y_arr)
        source = "MLOG10P = inf" if "MLOG10P" in df.columns else "P = 0"
        notes.append(f"Variants with {source} drawn at the top (y = {top:.3g}): {int(is_inf.sum())}; "
                     f"qc.fill_data(cols=['MLOG10P']) computes MLOG10P from BETA/SE")
    bad_y = ok & ~(np.isfinite(y_arr) & (y_arr >= 0 if from_significance else True))
    if bad_y.any():
        what = "P/MLOG10P" if from_significance else "y value"
        notes.append(f"Variants without a valid {what}, not plotted: {int(bad_y.sum())}")
    ok &= ~bad_y
    out["y"] = y_arr
    out = out.loc[ok]

    if dedup and positions and len(out) and {"EA", "NEA"} <= set(df.columns):
        dup = _duplicated(out, df.loc[ok, "EA"], df.loc[ok, "NEA"])
        if dup.any():
            notes.append(f"Duplicated variants (same CHR, POS, EA, NEA) drawn once: {int(dup.sum())} "
                         f"copies left out; qc.remove_dup removes them")
            out = out.loc[~dup]
    if positions:
        out = out.assign(CHR=out["CHR"].astype("int64"), POS=out["POS"].astype("int64"))
    return Plottable(out, notes)


def region_rows(df: pd.DataFrame, region, *, species: Optional[str] = None,
                columns: Optional[Iterable[str]] = None, op_name: str = "plot") -> Plottable:
    """:func:`plottable` restricted to ``region = (chromosome number, start, end)``, sorted by POS."""
    chrom, start, end = region
    c = chrom_numbers(df["CHR"], species)
    p = pd.to_numeric(df["POS"], errors="coerce")
    inside = ((c == int(chrom)) & (p >= start) & (p <= end)).fillna(False).to_numpy(dtype=bool)
    res = plottable(df.loc[inside], species=species, columns=columns, op_name=op_name)
    res.frame = res.frame.sort_values("POS", kind="stable")
    return res


__all__ = ["DEFAULT_SPECIES", "Plottable", "chrom_numbers", "chromosome_names", "plottable",
           "region_rows", "significance"]
