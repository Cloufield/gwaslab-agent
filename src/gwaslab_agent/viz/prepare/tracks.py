"""Plot-ready tables for genomic track panels (ARCHITECTURE.md §3 L3 viz, rule 2).

Inputs are already loaded (``gwaslab_agent.io.formats.tracks.read_track`` -> ``TrackData``,
``read_arcs`` -> BEDPE table, ``read_chromatin_states``, AlphaGenome bundles); the
functions here select the region, convert coordinates to 1-based bp and compute row
stacking, arc heights and score scaling. pandas/numpy only, no matplotlib.

Tables produced (all x values are 1-based bp on the region's chromosome):

- features: ``name, start, end, strand, kind ("feature" | "part"), row, highlight``
  (layer ``feature_track``; ``part`` rows are exons drawn thicker on the feature's row).
- signal: ``x, value, series`` (layer ``signal_track``).
- arcs: ``start1, end1, start2, end2, height (0..1), score (0..1 or NaN)`` (layer ``arcs``).
- chromatin: ``row, start, end, state`` (layer ``chromatin``).
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

RegionTuple = Tuple[int, int, int]

FEATURE_COLUMNS = ["name", "start", "end", "strand", "kind", "row", "highlight"]
SIGNAL_COLUMNS = ["x", "value", "series"]
ARC_COLUMNS = ["start1", "end1", "start2", "end2", "height", "score"]


def _norm_chrom(value: Any) -> str:
    text = str(value).strip()
    return text[3:] if text.lower().startswith("chr") else text


def _region_chrom(region: RegionTuple, species: Optional[str] = None) -> str:
    chrom = region[0]
    if isinstance(chrom, (int, np.integer)):
        from gwaslab_agent.schema.chromosomes import get_number_to_chr

        return str(get_number_to_chr(species=species or "homo sapiens").get(int(chrom), int(chrom)))
    return _norm_chrom(chrom)


def _flank(region: RegionTuple, flank_factor: float) -> float:
    return flank_factor * (region[2] - region[1])


# --------------------------------------------------------------------------- features

def stack_rows(starts: Sequence[float], ends: Sequence[float], pad: float = 0.0) -> np.ndarray:
    """Greedy row assignment so that intervals on one row do not overlap.

    Intervals are taken in start order; each goes to the first row whose last interval
    ends (plus ``pad``) before it starts.

    Returns
    -------
    numpy.ndarray of int
        Row (0 = top) per interval, in input order.
    """
    starts = np.asarray(starts, dtype=float)
    ends = np.asarray(ends, dtype=float)
    rows = np.zeros(len(starts), dtype=int)
    row_ends: List[float] = []
    for i in np.argsort(starts, kind="stable"):
        for r, last in enumerate(row_ends):
            if starts[i] > last + pad:
                rows[i] = r
                row_ends[r] = ends[i]
                break
        else:
            rows[i] = len(row_ends)
            row_ends.append(ends[i])
    return rows


def _names(df: pd.DataFrame, column: Optional[str]) -> pd.Series:
    if column is not None and column in df.columns:
        names = df[column].astype("string").fillna("")
    else:
        names = pd.Series([""] * len(df), index=df.index, dtype="string")
    empty = names == ""
    return names.where(~empty, "feature_" + df.index.astype(str)).astype(str)


def _gtf_features(gtf: pd.DataFrame, region: RegionTuple, flank: float,
                  name_column: Optional[str], feature_type: str,
                  species: Optional[str] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    chrom = _region_chrom(region, species)
    seq = gtf["seqname"].map(_norm_chrom)
    in_region = (seq == chrom) & (gtf["start"] < region[2] + flank) & (gtf["end"] > region[1] - flank)
    rows = gtf.loc[in_region]
    if name_column is None:
        name_column = "gene_name" if "gene_name" in rows.columns else "gene_id"
    feats = rows.loc[rows["feature"] == feature_type]
    feats = pd.DataFrame({"name": _names(feats, name_column), "start": feats["start"],
                          "end": feats["end"], "strand": feats.get("strand", "")})
    parts = pd.DataFrame(columns=["name", "start", "end", "strand"])
    if feature_type == "gene":
        exons = rows.loc[rows["feature"] == "exon"]
        parts = pd.DataFrame({"name": _names(exons, name_column), "start": exons["start"],
                              "end": exons["end"], "strand": exons.get("strand", "")})
        parts = parts.loc[parts["name"].isin(set(feats["name"]))]
    return feats, parts


def _bed_features(bed: pd.DataFrame, region: RegionTuple, flank: float,
                  name_column: Optional[str], zero_based_cols: Tuple[str, str, str],
                  species: Optional[str] = None) -> pd.DataFrame:
    chrom_col, start_col, end_col = zero_based_cols
    if chrom_col in bed.columns:
        same_chrom = bed[chrom_col].map(_norm_chrom) == _region_chrom(region, species)
    else:  # bigBed rows were read for the region's chromosome already
        same_chrom = pd.Series(True, index=bed.index)
    start = bed[start_col].astype(float) + 1  # 0-based half-open -> 1-based closed
    end = bed[end_col].astype(float)
    keep = same_chrom & (start < region[2] + flank) & (end > region[1] - flank)
    sub = bed.loc[keep]
    if name_column is None and "name" in sub.columns:
        name_column = "name"
    names = _names(sub, name_column)
    if name_column is None and "rest" in sub.columns:  # bigBed: name is the first extra field
        first = sub["rest"].astype("string").str.split("\t").str[0].str.strip()
        names = first.where(first != "", names)
    strand = sub["strand"] if "strand" in sub.columns else pd.Series("", index=sub.index)
    return pd.DataFrame({"name": names, "start": start[keep], "end": end[keep], "strand": strand})


def track_features(track: Any, region: RegionTuple, *, name_column: Optional[str] = None,
                   feature_type: str = "gene", flank_factor: float = 0.05,
                   highlight_positions: Optional[Iterable[float]] = None,
                   species: Optional[str] = None) -> pd.DataFrame:
    """Features of a GTF/BED/bigBed track in ``region`` with their stacking rows.

    ``species`` names the chromosome of ``region`` (human by default).

    Parameters
    ----------
    track : TrackData
        From ``gwaslab_agent.io.formats.tracks.read_track`` (format gtf, bed or bigbed).
    region : tuple
        ``(chromosome, start, end)``, 1-based.
    name_column : str, optional
        Column with feature names (GTF: ``gene_name``, then ``gene_id``; BED: ``name``).
    feature_type : str
        GTF feature drawn as a feature (``gene``); exons of drawn genes become ``part`` rows.
    flank_factor : float
        Features within this fraction of the region length outside it are kept; the same
        flank is the horizontal gap kept between features on one row (room for names).
    highlight_positions : iterable of float, optional
        bp positions; features containing one (and their parts) get ``highlight``.

    Returns
    -------
    pandas.DataFrame
        Columns ``name, start, end, strand, kind, row, highlight``.
    """
    flank = _flank(region, flank_factor)
    table = track.table if track.table is not None else pd.DataFrame()
    if len(table) == 0:
        return pd.DataFrame(columns=FEATURE_COLUMNS)
    if track.format == "gtf":
        feats, parts = _gtf_features(table, region, flank, name_column, feature_type, species)
    elif track.format == "bed":
        feats = _bed_features(table, region, flank, name_column, ("chrom", "chromStart", "chromEnd"), species)
        parts = pd.DataFrame(columns=feats.columns)
    elif track.format == "bigbed":
        feats = _bed_features(table, region, flank, name_column, ("chrom", "start", "end"), species)
        parts = pd.DataFrame(columns=feats.columns)
    else:
        raise ValueError(f"track_features needs a gtf, bed or bigbed track, got {track.format!r}")
    return features_table(feats, parts, pad=flank, highlight_positions=highlight_positions)


def features_table(features: pd.DataFrame, parts: Optional[pd.DataFrame] = None, *, pad: float = 0.0,
                   highlight_positions: Optional[Iterable[float]] = None) -> pd.DataFrame:
    """Stack ``features`` (``name, start, end[, strand]``) into rows; attach ``parts`` by name."""
    features = features.reset_index(drop=True)
    if len(features) == 0:
        return pd.DataFrame(columns=FEATURE_COLUMNS)
    features = features.assign(kind="feature",
                               strand=features["strand"] if "strand" in features else "")
    features["row"] = stack_rows(features["start"], features["end"], pad=pad)
    hl = np.zeros(len(features), dtype=bool)
    for pos in highlight_positions or ():
        hl |= (features["start"] <= pos).to_numpy() & (features["end"] >= pos).to_numpy()
    features["highlight"] = hl
    out = [features]
    if parts is not None and len(parts) > 0:
        info = features.drop_duplicates("name").set_index("name")
        parts = parts.loc[parts["name"].isin(info.index)].reset_index(drop=True)
        parts = parts.assign(kind="part", strand=parts["name"].map(info["strand"]),
                             row=parts["name"].map(info["row"]).astype(int),
                             highlight=parts["name"].map(info["highlight"]).astype(bool))
        out.append(parts)
    table = pd.concat(out, ignore_index=True)[FEATURE_COLUMNS]
    table["start"] = table["start"].astype(float)
    table["end"] = table["end"].astype(float)
    return table


# --------------------------------------------------------------------------- signal

def track_signal(track: Any, region: RegionTuple, series: str = "") -> pd.DataFrame:
    """bigWig values of ``track`` inside ``region`` as ``x, value, series`` (NaN dropped)."""
    if track.values is None or len(track.values) == 0:
        return pd.DataFrame(columns=SIGNAL_COLUMNS)
    values = np.asarray(track.values, dtype=float)
    x = np.arange(track.start_0based + 1, track.start_0based + 1 + len(values), dtype=float)
    keep = (x >= region[1]) & (x <= region[2]) & ~np.isnan(values)
    return pd.DataFrame({"x": x[keep], "value": values[keep], "series": series})


def bundle_signal(bundle: Any, index: int, region: Optional[RegionTuple] = None,
                  series: str = "") -> pd.DataFrame:
    """One track of a ``TrackBundle`` (bin centres) as ``x, value, series``."""
    values = np.asarray(bundle.values, dtype=float)
    if values.ndim == 1:
        values = values.reshape(-1, 1)
    x = np.arange(values.shape[0]) * bundle.resolution + bundle.region[1] + bundle.resolution / 2.0
    y = values[:, index]
    keep = ~np.isnan(y)
    if region is not None:
        keep &= (x >= region[1]) & (x <= region[2])
    return pd.DataFrame({"x": x[keep], "value": y[keep], "series": series})


def overlay_signal(bundle: Any, index: int, region: Optional[RegionTuple] = None) -> pd.DataFrame:
    """REF and ALT of an ``OverlayBundle`` track as two series of one signal table."""
    keys = list(bundle.tracks)
    ref = "REF" if "REF" in bundle.tracks else keys[0]
    alt = "ALT" if "ALT" in bundle.tracks else keys[-1]
    return pd.concat([bundle_signal(bundle.tracks[ref], index, region, series=ref),
                      bundle_signal(bundle.tracks[alt], index, region, series=alt)], ignore_index=True)


def contact_matrix(bundle: Any, index: int, region: Optional[RegionTuple]) -> Dict[str, Any]:
    """Slice one map of a ``ContactBundle`` to ``region``: ``{"values", "edges"}``."""
    start, res = bundle.region[1], bundle.resolution
    values = np.asarray(bundle.values, dtype=float)
    if values.ndim == 2:
        values = values[:, :, np.newaxis]
    n = values.shape[0]
    i0, i1 = 0, n
    if region is not None:
        i0 = max(0, int((region[1] - start) // res))
        i1 = min(n, int(-(-(region[2] - start) // res)))
    edges = start + np.arange(i0, i1 + 1, dtype=float) * res
    return {"values": values[i0:i1, i0:i1, index], "edges": edges}


# --------------------------------------------------------------------------- arcs

def _scaled(values: pd.Series) -> pd.Series:
    lo, hi = float(values.min()), float(values.max())
    if hi > lo:
        return (values - lo) / (hi - lo)
    return pd.Series(1.0, index=values.index)


#: ``score_col`` default of :func:`arcs_table`: the BEDPE ``score`` column when numeric.
AUTO_SCORE = "auto"


def arcs_table(bedpe: pd.DataFrame, region: RegionTuple, *, flank_factor: float = 0.05,
               score_col: Optional[str] = AUTO_SCORE, min_score: Optional[float] = None,
               max_arcs: Optional[int] = None, species: Optional[str] = None) -> pd.DataFrame:
    """Cis contacts of a BEDPE table touching ``region``, with arc heights.

    Heights are the contact distance divided by the largest distance in the region
    (before ``max_arcs`` keeps the first rows). ``score`` is ``score_col`` scaled to
    0..1 (NaN when ``score_col`` is None), used for colour. The default ``"auto"`` uses
    the BEDPE ``score`` column when it holds numbers (as v4 did), else no score; the
    column used is in ``attrs["score_col"]``.

    Returns
    -------
    pandas.DataFrame
        Columns ``start1, end1, start2, end2, height, score`` in 1-based bp, plus
        ``raw_score`` (the unscaled score).
    """
    score_col = resolve_score_col(bedpe, score_col)
    if len(bedpe) == 0:
        return _with_score_col(pd.DataFrame(columns=ARC_COLUMNS + ["raw_score"]), score_col)
    chrom = _region_chrom(region, species)
    c1 = bedpe["chrom1"].map(_norm_chrom)
    c2 = bedpe["chrom2"].map(_norm_chrom)
    flank = _flank(region, flank_factor)
    lo, hi = region[1] - flank, region[2] + flank
    touches = ((c1 == chrom) & (bedpe["chromEnd1"] >= lo) & (bedpe["chromStart1"] <= hi)) | \
              ((c2 == chrom) & (bedpe["chromEnd2"] >= lo) & (bedpe["chromStart2"] <= hi))
    df = bedpe.loc[touches & (c1 == c2)]
    if score_col is not None:
        if score_col not in df.columns:
            raise ValueError(f"BEDPE has no column {score_col!r}; columns: {', '.join(map(str, bedpe.columns))}")
        if min_score is not None:
            df = df.loc[df[score_col] >= min_score]
    if len(df) == 0:
        return _with_score_col(pd.DataFrame(columns=ARC_COLUMNS + ["raw_score"]), score_col)
    out = pd.DataFrame({"start1": df["chromStart1"].astype(float) + 1, "end1": df["chromEnd1"].astype(float),
                        "start2": df["chromStart2"].astype(float) + 1, "end2": df["chromEnd2"].astype(float)})
    distance = ((out["start2"] + out["end2"]) - (out["start1"] + out["end1"])).abs() / 2.0
    out["height"] = distance / distance.max() if distance.max() > 0 else 1.0
    if score_col is not None:
        out["raw_score"] = pd.to_numeric(df[score_col], errors="coerce").astype(float).to_numpy()
        out["score"] = _scaled(out["raw_score"])
    else:
        out["raw_score"] = np.nan
        out["score"] = np.nan
    if max_arcs is not None:
        out = out.head(max_arcs)
    return _with_score_col(out.reset_index(drop=True), score_col)


def resolve_score_col(bedpe: pd.DataFrame, score_col: Optional[str]) -> Optional[str]:
    """The column colouring arcs: ``score_col``; for ``"auto"`` the ``score`` column when it
    holds numbers, else None ("none" is None too)."""
    if score_col is None or str(score_col).lower() == "none":
        return None
    if score_col != AUTO_SCORE:
        return score_col
    if "score" in bedpe.columns and pd.to_numeric(bedpe["score"], errors="coerce").notna().any():
        return "score"
    return None


def _with_score_col(table: pd.DataFrame, score_col: Optional[str]) -> pd.DataFrame:
    table.attrs["score_col"] = score_col
    return table


def junction_arcs(bundle: Any, strand: Optional[str] = None, region: Optional[RegionTuple] = None,
                  min_fraction: float = 0.05) -> pd.DataFrame:
    """Splice junctions of a ``JunctionBundle`` as an arcs table (height = junction value).

    Junctions below ``min_fraction`` of the largest value are dropped.
    """
    j = bundle.junctions
    if strand is not None and "strand" in j.columns:
        j = j.loc[j["strand"] == strand]
    if region is not None:
        j = j.loc[(j["donor"] >= region[1]) & (j["acceptor"] <= region[2])]
    value_col = "value" if "value" in j.columns else ("count" if "count" in j.columns else None)
    w = j[value_col].astype(float) if value_col else pd.Series(1.0, index=j.index)
    if len(w):
        keep = w >= min_fraction * float(w.max())
        j, w = j.loc[keep], w.loc[keep]
    if len(j) == 0:
        return pd.DataFrame(columns=ARC_COLUMNS + ["raw_score"])
    donor = j["donor"].astype(float).to_numpy()
    acceptor = j["acceptor"].astype(float).to_numpy()
    return pd.DataFrame({"start1": donor, "end1": donor, "start2": acceptor, "end2": acceptor,
                         "height": (w / w.max()).to_numpy(), "score": np.nan, "raw_score": w.to_numpy()})


# --------------------------------------------------------------------------- chromatin

def chromatin_rows(samples: Sequence[pd.DataFrame], region: RegionTuple) -> pd.DataFrame:
    """Stack chromatin-state tables (``START, END, STATE_i``) into ``row, start, end, state``.

    Row ``i`` is ``samples[i]``; segments are clipped to ``region``.
    """
    frames = []
    for row, df in enumerate(samples):
        if len(df) == 0:
            continue
        keep = (df["END"] > region[1]) & (df["START"] < region[2])
        sub = df.loc[keep]
        frames.append(pd.DataFrame({"row": row, "start": sub["START"].clip(lower=region[1]).astype(float),
                                    "end": sub["END"].clip(upper=region[2]).astype(float),
                                    "state": sub["STATE_i"].astype(int)}))
    if not frames:
        return pd.DataFrame(columns=["row", "start", "end", "state"])
    return pd.concat(frames, ignore_index=True)


def region_ticks(region: RegionTuple, n: int = 5) -> Tuple[np.ndarray, List[str]]:
    """Tick positions (bp) and labels (Mb) for a region axis."""
    ticks = np.linspace(region[1], region[2], n)
    span = (region[2] - region[1]) / 1e6
    decimals = 3 if span < 0.5 else (2 if span < 5 else 1)
    return ticks, [f"{t / 1e6:.{decimals}f}" for t in ticks]


def chromosome_label(region: RegionTuple) -> str:
    """``Chromosome 7 (Mb)`` for a region axis (``Position (Mb)`` for chromosome 0 = unnamed)."""
    chrom = _region_chrom(region)
    return "Position (Mb)" if chrom == "0" else f"Chromosome {chrom} (Mb)"


__all__ = [
    "ARC_COLUMNS", "FEATURE_COLUMNS", "SIGNAL_COLUMNS", "arcs_table", "bundle_signal",
    "chromatin_rows", "chromosome_label", "contact_matrix", "features_table", "junction_arcs", "overlay_signal",
    "region_ticks", "stack_rows", "track_features", "track_signal",
]
