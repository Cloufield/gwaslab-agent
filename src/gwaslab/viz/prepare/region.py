"""Regional-plot data: window, lead variants, LD with the leads, gene rows (ARCHITECTURE.md §3 L3 viz).

pandas/numpy only. Functions return new objects and never modify their input.

- :func:`region_window` — variants of one ``(chrom, start, end)`` window with ``MLOG10P``.
- :func:`find_lead` / :func:`find_leads` — the lead variants: given variant IDs or the most
  significant one.
- :func:`match_reference` / :func:`ld_r2` / :func:`join_ld` — r² of every variant with the
  leads from reference genotypes (``gwaslab.io.formats.regional.read_vcf_region``); with
  several leads, each variant takes the lead it is in highest LD with (``LEAD_GROUP``).
- :func:`ld_bin` — the 5 r² bins of the style (``ld.bins``).
- :func:`mark_ids` — variants named by ``highlight``.
- :func:`stack_genes` — one row per gene so that genes (with their labels) do not overlap
  (:func:`name_bp_per_char`: name width at the plot's scale); used by the regional gene
  track and ``feature_track``.
- :func:`region_panel` — the above for one study: window, leads, ``R2``, ``LEAD``,
  ``LEAD_GROUP``, ``HIGHLIGHT``, ``LABEL`` (``plot_region`` and each regional panel of ``plot_stacked``).
"""

from __future__ import annotations

from typing import Iterable, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError, UsageError

RegionTuple = Tuple[int, int, int]
#: Columns searched for a variant ID (``lead``, ``highlight``).
ID_COLUMNS = ("SNPID", "rsID")
#: Free space after a gene before the next gene in the same row, as a fraction of the window.
GENE_GAP = 0.03
#: Glyph width of gene names (sans-serif, mostly capitals), in em.
CHAR_EM = 0.8


def name_bp_per_char(width_pt: float, fontsize: float, span: float) -> float:
    """Width of one name character in bp, on an axis ``width_pt`` points wide showing ``span`` bp."""
    return CHAR_EM * float(fontsize) / max(float(width_pt), 1.0) * float(span)


def region_window(data: pd.DataFrame, region: RegionTuple, *, species: Optional[str] = None,
                  log=None) -> pd.DataFrame:
    """Plottable variants of ``data`` inside ``region``, sorted by position.

    Parameters
    ----------
    data : pandas.DataFrame
        Sumstats with ``CHR``, ``POS`` and ``MLOG10P`` or ``P``.
    region : tuple of int
        ``(chromosome number, start, end)``, 1-based inclusive.
    species : str, optional
        Chromosome map for text ``CHR`` (``chr7``, ``X``); human by default.
    log : Log, optional
        Receives the clean-up notes (``prepare.variants.plottable``: P = 0 at the top,
        duplicates drawn once).

    Returns
    -------
    pandas.DataFrame
        A copy with numeric ``CHR``/``POS`` and float ``MLOG10P`` (the plotted value); the
        original index is kept.
    """
    from gwaslab.viz.prepare.variants import region_rows

    res = region_rows(data, region, species=species, op_name="viz.plot_region")
    if log is not None:
        res.log_to(log)
    return res.frame.drop(columns="MLOG10P", errors="ignore").rename(columns={"y": "MLOG10P"})


def _id_match(window: pd.DataFrame, ids: Iterable[str], id_columns: Sequence[str]) -> np.ndarray:
    ids = set(map(str, ids))
    hit = np.zeros(len(window), dtype=bool)
    for col in id_columns:
        if col in window.columns:
            hit |= window[col].astype("string").isin(ids).fillna(False).to_numpy(dtype=bool)
    return hit


def find_lead(window: pd.DataFrame, lead: Optional[str] = None,
              id_columns: Sequence[str] = ID_COLUMNS):
    """Index label of the lead variant.

    Parameters
    ----------
    window : pandas.DataFrame
        Output of :func:`region_window`.
    lead : str, optional
        Variant ID (``SNPID`` or ``rsID``); the variant with the largest ``MLOG10P`` when
        omitted (first in position order on ties).

    Raises
    ------
    InputError
        Empty window, or ``lead`` not found in the window.
    """
    if len(window) == 0:
        raise InputError("no variant with a valid P/MLOG10P in the region")
    if lead is None:
        return window["MLOG10P"].astype("float64").idxmax()
    hit = _id_match(window, [lead], id_columns)
    if not hit.any():
        raise InputError(f"lead variant {lead!r} is not in the region "
                         f"(looked in {', '.join(c for c in id_columns if c in window.columns) or 'no ID column'})")
    return window.index[np.flatnonzero(hit)[0]]


def find_leads(window: pd.DataFrame, leads: Optional[Sequence[str]] = None,
               id_columns: Sequence[str] = ID_COLUMNS) -> list:
    """Index labels of the lead variants, in the order given (duplicates dropped).

    ``leads`` is a list of variant IDs (``SNPID`` or ``rsID``); the most significant
    variant of the window when omitted or empty. A string is refused (``lead=["rs1"]``).
    """
    if isinstance(leads, str):
        raise UsageError(f"lead takes a list of variant IDs: lead=[{leads!r}]")
    if not leads:
        return [find_lead(window, None, id_columns)]
    return list(dict.fromkeys(find_lead(window, v, id_columns) for v in leads))


def mark_ids(window: pd.DataFrame, ids: Optional[Iterable[str]],
             id_columns: Sequence[str] = ID_COLUMNS) -> np.ndarray:
    """Boolean array: the variant's ``SNPID`` or ``rsID`` is in ``ids``."""
    if not ids:
        return np.zeros(len(window), dtype=bool)
    return _id_match(window, ids, id_columns)


def match_reference(window: pd.DataFrame, pos: np.ndarray, ref: np.ndarray, alt: np.ndarray) -> np.ndarray:
    """Row of the reference panel matching each variant, or -1.

    A variant matches a reference variant at the same position whose ``{REF, ALT}`` equals
    ``{EA, NEA}`` (either orientation). Without ``EA``/``NEA`` columns, the first reference
    variant at the position is used.

    Returns
    -------
    numpy.ndarray of int64
        One value per row of ``window``.
    """
    out = np.full(len(window), -1, dtype="int64")
    if len(pos) == 0 or len(window) == 0:
        return out
    has_alleles = "EA" in window.columns and "NEA" in window.columns
    lookup: dict = {}
    for j in range(len(pos) - 1, -1, -1):  # reversed: the first occurrence wins
        p = int(pos[j])
        lookup[(p, frozenset((str(ref[j]), str(alt[j]))))] = j
        lookup[(p, None)] = j
    positions = window["POS"].to_numpy()
    if has_alleles:
        ea = window["EA"].astype("string").to_numpy(dtype=object)
        nea = window["NEA"].astype("string").to_numpy(dtype=object)
        for i in range(len(window)):
            out[i] = lookup.get((int(positions[i]), frozenset((str(ea[i]), str(nea[i])))), -1)
    else:
        for i in range(len(window)):
            out[i] = lookup.get((int(positions[i]), None), -1)
    return out


def ld_r2(dosage: np.ndarray, lead_row: int) -> np.ndarray:
    r"""Squared Pearson correlation of every variant's dosage with ``dosage[lead_row]``.

    Samples missing in either variant are left out pair by pair. Monomorphic variants get
    NaN.

    Parameters
    ----------
    dosage : numpy.ndarray
        ``(n_variants, n_samples)`` alternative-allele counts, NaN for missing calls.
    lead_row : int

    Returns
    -------
    numpy.ndarray of float64

    Notes
    -----
    $$
    r=\operatorname{corr}(X,Y), \qquad r^2=\operatorname{corr}(X,Y)^2.
    $$

    For paired dosages $x_i,y_i$ and their means $\bar x,\bar y$ over the
    jointly observed sample, the signed dosage correlation is

    $$
    r=\frac{\sum_i (x_i-\bar x)(y_i-\bar y)}
      {\sqrt{\sum_i (x_i-\bar x)^2\sum_i (y_i-\bar y)^2}}.
    $$

    Replacing one biallelic diploid dosage by $2-x_i$ reverses the sign of
    $r$ and preserves $r^2$. The regional-plot calculation returns NaN if
    either population variance over the paired sample is at most $10^{-12}$.

    References
    ----------
    [PLINK 2.0 linkage disequilibrium documentation](https://www.cog-genomics.org/plink/2.0/ld).

    Rogers, A. R., & Huff, C. (2009). [Linkage disequilibrium between loci with unknown phase](https://pmc.ncbi.nlm.nih.gov/articles/PMC2710162/). Genetics, 182(3), 839–844.
    """
    dosage = np.asarray(dosage, dtype="float64")
    x = dosage[lead_row]
    valid = ~np.isnan(dosage) & ~np.isnan(x)[None, :]
    n = valid.sum(axis=1).astype("float64")
    xm = np.where(valid, x[None, :], 0.0)
    ym = np.where(valid, dosage, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mx = xm.sum(axis=1) / n
        my = ym.sum(axis=1) / n
        cov = (xm * ym).sum(axis=1) / n - mx * my
        vx = (xm * xm).sum(axis=1) / n - mx * mx
        vy = (ym * ym).sum(axis=1) / n - my * my
        r2 = cov * cov / (vx * vy)
    r2[~(vx > 1e-12) | ~(vy > 1e-12)] = np.nan
    return np.clip(r2, 0.0, 1.0)


def join_ld(window: pd.DataFrame, lead, *, pos: Optional[np.ndarray] = None,
            ref: Optional[np.ndarray] = None, alt: Optional[np.ndarray] = None,
            dosage: Optional[np.ndarray] = None) -> pd.DataFrame:
    """Add ``R2``, ``LEAD`` (bool) and ``LEAD_GROUP`` (int) to the window.

    Parameters
    ----------
    window : pandas.DataFrame
        Output of :func:`region_window`.
    lead
        Index label of the lead variant (:func:`find_lead`), or a list of them
        (:func:`find_leads`).
    pos, ref, alt, dosage : numpy.ndarray, optional
        Reference genotypes of the region (``RegionGenotypes`` fields). Without them, or
        when a lead is not in the reference, r² with that lead is NaN (1 for the lead).

    Returns
    -------
    pandas.DataFrame
        ``R2`` is the highest r² with any lead (NaN when unknown for all), ``LEAD_GROUP``
        the position in ``lead`` of that lead (-1 when ``R2`` is NaN; a lead's own group
        for the lead).
    """
    leads = list(lead) if isinstance(lead, (list, tuple)) else [lead]
    out = window.copy()
    is_lead = out.index.isin(leads)
    out["LEAD"] = is_lead
    per_lead = np.full((len(leads), len(out)), np.nan)
    if pos is not None and dosage is not None and len(pos) > 0:
        rows = match_reference(out, pos, ref, alt)
        found = rows >= 0
        for i, label in enumerate(leads):
            lead_row = rows[out.index.get_loc(label)]
            if lead_row >= 0:
                per_lead[i, found] = ld_r2(dosage, int(lead_row))[rows[found]]
    for i, label in enumerate(leads):
        per_lead[i, out.index.get_loc(label)] = np.inf  # a lead belongs to its own group
    known = ~np.all(np.isnan(per_lead), axis=0)
    group = np.full(len(out), -1, dtype="int64")
    group[known] = np.nanargmax(per_lead[:, known], axis=0)
    with np.errstate(invalid="ignore"):
        r2 = np.where(known, np.nanmax(np.where(np.isnan(per_lead), -np.inf, per_lead), axis=0), np.nan)
    r2[is_lead] = 1.0
    out["R2"] = r2
    out["LEAD_GROUP"] = group
    return out


def ld_link_pairs(window: pd.DataFrame, threshold: float) -> pd.DataFrame:
    """Links from each variant to the lead it is in highest LD with, for r² >= ``threshold``.

    Parameters
    ----------
    window : pandas.DataFrame
        :func:`join_ld` output with ``POS`` and ``MLOG10P`` (``R2``, ``LEAD``, ``LEAD_GROUP``).
    threshold : float
        Smallest r² linked (v4 ``ld_link_thr``).

    Returns
    -------
    pandas.DataFrame
        ``x1, y1`` (the lead), ``x2, y2`` (the variant), ``r2``; weakest first, so strong
        links are drawn on top. Empty without LD or without a lead in the window.
    """
    columns = ["x1", "y1", "x2", "y2", "r2"]
    if not {"LEAD", "R2", "LEAD_GROUP"} <= set(window.columns):
        return pd.DataFrame(columns=columns)
    leads = window.loc[window["LEAD"].astype(bool)]
    xy = {int(g): (float(p), float(y)) for g, p, y in zip(leads["LEAD_GROUP"], leads["POS"], leads["MLOG10P"])}
    r2 = pd.to_numeric(window["R2"], errors="coerce")
    linked = window.loc[~window["LEAD"].astype(bool) & (r2 >= threshold) & window["LEAD_GROUP"].isin(list(xy))]
    if linked.empty:
        return pd.DataFrame(columns=columns)
    lead_x = [xy[int(g)][0] for g in linked["LEAD_GROUP"]]
    lead_y = [xy[int(g)][1] for g in linked["LEAD_GROUP"]]
    out = pd.DataFrame({"x1": lead_x, "y1": lead_y, "x2": linked["POS"].to_numpy(float),
                        "y2": linked["MLOG10P"].to_numpy(float), "r2": r2.loc[linked.index].to_numpy(float)})
    return out.sort_values("r2", kind="stable").reset_index(drop=True)


def ld_bin(r2, bins: Sequence[float]) -> np.ndarray:
    """Bin index of each r² for the 5 upper edges in ``bins``; -1 for NaN.

    ``r2 <= bins[0]`` is bin 0, ``bins[0] < r2 <= bins[1]`` bin 1, ... (``ld.bins`` of the
    gwaslab theme: 0.2, 0.4, 0.6, 0.8, 1.0).
    """
    r2 = np.asarray(r2, dtype="float64")
    idx = np.searchsorted(np.asarray(bins, dtype="float64"), r2, side="left")
    idx = np.minimum(idx, len(bins) - 1)
    return np.where(np.isnan(r2), -1, idx).astype("int64")


def stack_genes(genes: pd.DataFrame, *, window: Optional[Tuple[float, float]] = None,
                min_gap: float = 0.0, bp_per_char: float = 0.0) -> pd.DataFrame:
    """Assign each gene a ``row`` (0 = top) and a label position so that genes and names do not overlap.

    A gene's name (``bp_per_char`` bp per character, plus 2 for the strand arrow) is
    centred on the visible part of the gene and kept inside ``window``. A gene occupies
    its body and its name, plus ``min_gap``; rows are filled greedily in start order.

    Parameters
    ----------
    genes : pandas.DataFrame
        ``gwaslab.io.formats.regional.gene_table`` output (``name``, ``feature``,
        ``start``, ``end``).
    window : tuple of float, optional
        ``(start, end)`` of the plot; the genes' extent when omitted.
    min_gap : float
        Space, in bp, kept free between two genes of a row.
    bp_per_char : float
        Width of one character of a gene name, in bp at the plot's scale.

    Returns
    -------
    pandas.DataFrame
        A copy with int ``row`` and float ``label_x`` (centre of the name; NaN for exons).
    """
    out = genes.copy()
    out["row"] = 0
    out["label_x"] = np.nan
    if len(out) == 0:
        return out
    lo, hi = window if window is not None else (float(out["start"].min()), float(out["end"].max()))
    gene_rows = out.loc[out["feature"] == "gene"].sort_values(["start", "end"], kind="stable")
    row_end: list = []
    row_of: dict = {}
    for idx, g in gene_rows.iterrows():
        width = (len(str(g["name"])) + 2) * bp_per_char
        centre = (max(g["start"], lo) + min(g["end"], hi)) / 2
        if width < hi - lo:
            centre = min(max(centre, lo + width / 2), hi - width / 2)
        left, right = min(g["start"], centre - width / 2), max(g["end"], centre + width / 2)
        for r, last in enumerate(row_end):
            if left > last + min_gap:
                row_end[r] = right
                break
        else:
            r = len(row_end)
            row_end.append(right)
        out.at[idx, "row"] = r
        out.at[idx, "label_x"] = centre
        row_of.setdefault(g["name"], r)
    exons = out["feature"] != "gene"
    out.loc[exons, "row"] = out.loc[exons, "name"].map(row_of).fillna(0).astype("int64")
    out["row"] = out["row"].astype("int64")
    return out


def genes_at(genes: pd.DataFrame, positions: Iterable[float]) -> np.ndarray:
    """Boolean array: the row's gene contains one of ``positions`` (lead variants)."""
    positions = list(positions)
    hit_names = set()
    gene_rows = genes.loc[genes["feature"] == "gene"]
    for p in positions:
        hit_names |= set(gene_rows.loc[(gene_rows["start"] <= p) & (gene_rows["end"] >= p), "name"])
    return genes["name"].isin(hit_names).to_numpy(dtype=bool)


def gene_leads(genes: pd.DataFrame, positions: Iterable[float], scores: Iterable[float]) -> np.ndarray:
    """Index into ``positions`` of the lead in each row's gene (-1: none); with several in one
    gene, the one with the highest score (``MLOG10P``; the first on ties)."""
    positions, scores = list(positions), list(scores)
    best: dict = {}
    gene_rows = genes.loc[genes["feature"] == "gene"]
    for i, p in enumerate(positions):
        for name in gene_rows.loc[(gene_rows["start"] <= p) & (gene_rows["end"] >= p), "name"]:
            if name not in best or scores[i] > scores[best[name]]:
                best[name] = i
    return genes["name"].map(best).fillna(-1).to_numpy(dtype="int64")


def region_panel(data: pd.DataFrame, region: RegionTuple, *, lead: Optional[Sequence[str]] = None,
                 genotypes=None, highlight: Optional[Iterable[str]] = None, species: Optional[str] = None,
                 log=None) -> pd.DataFrame:
    """Plot-ready variants of one study in ``region``.

    Parameters
    ----------
    data : pandas.DataFrame
        Sumstats with ``CHR``, ``POS`` and ``MLOG10P`` (``-log10(P)`` is used when only
        ``P`` exists); ``EA``/``NEA`` to match genotypes; ``SNPID``/``rsID`` for ``lead``
        and ``highlight``.
    region : tuple of int
        ``(chromosome number, start, end)``.
    lead : list of str, optional
        Lead variant IDs (r² references); the most significant variant of the window by
        default. With several, each variant is coloured by the lead it is in highest LD with.
    genotypes : optional
        Reference genotypes of the region: any object with ``pos``, ``ref``, ``alt`` and
        ``dosage`` arrays (``gwaslab.io.formats.regional.RegionGenotypes``).
    highlight : iterable of str, optional
        Variant IDs to mark.
    species, log
        As in :func:`region_window`.

    Returns
    -------
    pandas.DataFrame
        :func:`join_ld` output plus bool ``HIGHLIGHT`` and ``LABEL`` (lead or highlighted).
    """
    if isinstance(lead, str):
        raise UsageError(f"lead takes a list of variant IDs: lead=[{lead!r}]")
    window = region_window(data, region, species=species, log=log)
    lead_label = find_leads(window, lead)
    geno = {}
    if genotypes is not None:
        geno = dict(pos=genotypes.pos, ref=genotypes.ref, alt=genotypes.alt, dosage=genotypes.dosage)
    window = join_ld(window, lead_label, **geno)
    window["HIGHLIGHT"] = mark_ids(window, highlight)
    window["LABEL"] = window["LEAD"] | window["HIGHLIGHT"]
    return window


__all__ = [
    "CHAR_EM", "GENE_GAP", "ID_COLUMNS", "find_lead", "find_leads", "genes_at", "join_ld", "ld_bin", "ld_link_pairs",
    "ld_r2", "mark_ids",
    "match_reference", "name_bp_per_char", "region_panel", "region_window", "stack_genes",
]
