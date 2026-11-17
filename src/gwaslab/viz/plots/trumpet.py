"""Trumpet plot: effect size of significant variants against MAF, with power curves.

L3 plot: prepare (:mod:`gwaslab.viz.prepare.trumpet`, :mod:`gwaslab.viz.prepare.power`)
-> draw -> layout. Op: ``Sumstats.plot_trumpet``. Theoretical curves alone are
:func:`gwaslab.viz.plots.power.plot_power`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError, UsageError
from gwaslab.viz.layers.labels import labels as label_row
from gwaslab.viz.layers.regression import reference_lines
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.plots.power import MAF_TICKS, _fmt, draw_power_contours
from gwaslab.viz.prepare.power import LABELS, power_curves
from gwaslab.viz.prepare.labels import GENENAME, check_anno, id_mask, select_labels
from gwaslab.viz.prepare.manhattan import highlight_groups
from gwaslab.viz.prepare.trumpet import trumpet_points
from gwaslab.viz.themes import Style, resolve_style, style_context


#: Default y range: the largest |effect| of the points times this.
Y_MARGIN = 1.25
#: Size legend: this many example sizes.
SIZE_STEPS = 3
#: Label bands: width of a character in font sizes, room for the leader elbow (pt), and
#: the largest share of the axes height one band may take.
CHAR_EM = 0.62
LEADER_PT = 10.0
MAX_BAND = 0.3


def _limits(lim: Optional[Sequence[float]], name: str) -> Optional[Tuple[float, float]]:
    if lim is None:
        return None
    if len(lim) != 2 or not lim[0] < lim[1]:
        raise UsageError(f"{name} must be [low, high] with low < high; got {list(lim)!r}")
    return float(lim[0]), float(lim[1])


def _sizes(values: pd.Series, small: float, large: float) -> np.ndarray:
    """Diameters from ``small`` to ``large`` along ``values`` (area grows with the value)."""
    v = pd.to_numeric(values, errors="coerce").to_numpy(float)
    lo, hi = np.nanmin(v), np.nanmax(v)
    frac = np.zeros_like(v) if not hi > lo else (v - lo) / (hi - lo)
    return np.sqrt(small ** 2 + np.nan_to_num(frac) * (large ** 2 - small ** 2))


def _label_candidates(pts: pd.DataFrame, highlight, max_maf: Optional[float],
                      min_effect: Optional[float], window_kb: float) -> pd.Series:
    """Default label rows: highlighted variants, else the largest |effect| per locus
    (``window_kb``); then the MAF and effect filters."""
    keep = id_mask(pts, highlight) if highlight else pd.Series(True, index=pts.index)
    if max_maf is not None:
        keep &= pts["MAF"] < max_maf
    if min_effect is not None:
        keep &= pts["BETA_MINOR"].abs() > min_effect
    if highlight or not {"CHR", "POS"} <= set(pts.columns):
        return keep
    # one label per locus: greedily keep the largest effect, drop its neighbours
    order = pts.loc[keep, "BETA_MINOR"].abs().sort_values(ascending=False).index
    taken: Dict[Any, list] = {}
    chosen = []
    for i in order:
        c, p = pts.at[i, "CHR"], float(pts.at[i, "POS"])
        if all(abs(p - q) > window_kb * 1e3 for q in taken.get(c, [])):
            taken.setdefault(c, []).append(p)
            chosen.append(i)
    return pd.Series(pts.index.isin(chosen), index=pts.index)


def _stack_legends(ax, legends: Sequence[Any], top: float) -> None:
    """Legends one under another beside the right edge of ``ax``, from ``top`` (axes fraction) down."""
    y = top
    for leg in legends:
        leg.set_loc("upper left")
        leg.set_bbox_to_anchor((1.02, y), transform=ax.transAxes)
        box = leg.get_window_extent().transformed(ax.transAxes.inverted())
        y -= box.height


def _label_band(ax, texts: Sequence[str], section: Mapping[str, Any]) -> float:
    """Share of the axes height one row of vertical labels needs (text, gap and elbow)."""
    longest = max((len(str(s)) for s in texts), default=0)
    if longest == 0:
        return 0.0
    height_pt = ax.get_position().height * ax.figure.get_figheight() * 72.0
    angle = np.radians(float(section["rotation"]))
    fs = float(section["fontsize"])
    text_pt = CHAR_EM * fs * longest * np.sin(angle) + fs * np.cos(angle)  # height of the rotated text
    need = text_pt + float(section["text_gap"]) + LEADER_PT
    return min(need / max(height_pt, 1.0), MAX_BAND)


def _power_values(data: pd.DataFrame, binary: bool, sig_level: float, power: Sequence[float],
                  n: Optional[float], n_case: Optional[float], n_control: Optional[float],
                  prevalence: Optional[float]) -> Dict[str, list]:
    """Parameter grid of the power curves."""
    if binary:
        if n_case is None or n_control is None:
            raise InputError("a binary trumpet plot needs n_case and n_control")
        if prevalence is None:
            prevalence = n_case / (n_case + n_control)
        return {"power": list(power), "sig_level": [sig_level], "n_case": [n_case], "n_control": [n_control],
                "prevalence": [prevalence]}
    if n is None:
        if "N" not in data.columns:
            raise InputError("a quantitative trumpet plot needs n or an N column")
        n = float(data["N"].median())
    return {"power": list(power), "sig_level": [sig_level], "n": [n]}


def _draw_points(ax, pts: pd.DataFrame, st: Style, hue: Optional[str], size: Optional[str]) -> list:
    """Scatter the points (by ``hue``, sized by ``size``) and the highlights; the hue and size legends."""
    sc = st.section("scatter")
    palette, base_color = st["palette"], st["chromosome.colors"][0]
    legends = []
    base = pts.loc[pts["HL"] < 0]
    diam = (_sizes(pts[size], sc["size"], st["highlight.size"] * 1.5) if size is not None
            else np.full(len(pts), float(sc["size"])))
    diam = pd.Series(diam, index=pts.index)
    groups = ([(str(c), base.loc[base[hue].astype("string") == c])
               for c in pd.unique(base[hue].dropna().astype("string"))] if hue is not None else [(None, base)])
    handles = [ax.scatter(g["MAF"], g["BETA_MINOR"], s=diam[g.index] ** 2,
                          c=palette[k % len(palette)] if hue is not None else base_color, marker=sc["marker"],
                          alpha=sc["alpha"], linewidths=sc["edgewidth"], rasterized=sc["rasterized"], zorder=2,
                          label=cat)
               for k, (cat, g) in enumerate(groups)]
    if hue is not None:
        legends.append(ax.legend(handles=handles, title=hue, loc="lower right"))
    if size is not None and len(pts):
        from matplotlib.lines import Line2D

        v = pd.to_numeric(pts[size], errors="coerce")
        steps = np.linspace(v.min(), v.max(), SIZE_STEPS)
        ds = _sizes(pd.Series(np.r_[v.min(), v.max(), steps]), sc["size"], st["highlight.size"] * 1.5)[2:]
        keys = [Line2D([], [], linestyle="none", marker=sc["marker"], markersize=d, color=base_color)
                for d in ds]
        legends.append(ax.legend(handles=keys, labels=[f"{s:.3g}" for s in steps], title=size,
                                 loc="lower left"))
    hcols = st["highlight.colors"]
    for i, g in pts.loc[pts["HL"] >= 0].groupby("HL"):
        ax.scatter(g["MAF"], g["BETA_MINOR"], s=np.maximum(st["highlight.size"], diam[g.index]) ** 2,
                   c=hcols[int(i) % len(hcols)], marker=sc["marker"], linewidths=sc["edgewidth"], zorder=3)
    return legends


def _draw_labels(ax, pts: pd.DataFrame, data: pd.DataFrame, st: Style, legends: Sequence[Any], *, anno: str,
                 anno_set, anno_alias, default, build: Optional[str]) -> None:
    """Label rows: positive effects above the points, negative below, each in a band of its own."""
    y0, y1 = ax.get_ylim()
    lab = select_labels(pts.assign(ABS_BETA=pts["BETA_MINOR"].abs()), anno=anno, default=default,
                        rank="ABS_BETA", max_rows=int(st["labels.max"]), anno_set=anno_set,
                        anno_alias=anno_alias, source=data, build=build, op_name="plot_trumpet")
    lab = lab.assign(BETA_MINOR=lab["BETA_MINOR"].clip(y0, y1))
    section = st.section("labels")
    if anno == GENENAME:
        section = {**section, "fontstyle": st["genes.fontstyle"]}
    up, down = lab.loc[lab["BETA_MINOR"] >= 0], lab.loc[lab["BETA_MINOR"] < 0]
    # a band inside the axes for each label row, so labels clear the ticks and the title
    f_up, f_down = _label_band(ax, up["label"], section), _label_band(ax, down["label"], section)
    span = (y1 - y0) / max(1.0 - f_up - f_down, 0.2)
    ticks = [v for v in ax.get_yticks() if y0 - 1e-9 <= v <= y1 + 1e-9]  # none in the label bands
    ax.set_ylim(y0 - f_down * span, y1 + f_up * span)
    ax.set_yticks(ticks)
    _stack_legends(ax, legends, top=1.0 - f_up)  # the label bands stay clear
    label_row(ax, up, section, y_text=y1, x="MAF", y="BETA_MINOR")
    label_row(ax, down, section, y_text=y0, x="MAF", y="BETA_MINOR", below=True)


def plot_trumpet(data: pd.DataFrame, *, binary: bool = False, sig_level: float = 5e-8,
                 power: Sequence[float] = (0.2, 0.4, 0.6, 0.8), n: Optional[float] = None,
                 n_case: Optional[float] = None, n_control: Optional[float] = None,
                 prevalence: Optional[float] = None, anno: Optional[str] = None,
                 anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None,
                 anno_max_maf: Optional[float] = None, anno_min_effect: Optional[float] = None,
                 highlight: Optional[Sequence[str]] = None, highlight_window_kb: float = 500,
                 hue: Optional[str] = None, size: Optional[str] = None,
                 xlim: Optional[Sequence[float]] = None, ylim: Optional[Sequence[float]] = None,
                 build: Optional[str] = None,
                 style: Union[str, Style] = "academic", style_overrides: Optional[Dict[str, Any]] = None):
    """Draw the trumpet plot.

    Parameters
    ----------
    data : DataFrame
        Sumstats with ``EAF``, ``BETA``, ``MLOG10P`` (``CHR``/``POS`` for highlight
        windows).
    binary : bool
        Case-control trait (power from ``n_case``, ``n_control``, ``prevalence``).
    sig_level : float
        Variants with P < ``sig_level`` are drawn; also the power-curve threshold.
    power : sequence of float
        Power levels of the curves.
    n : float, optional
        Sample size (quantitative); median ``N`` of the data when omitted.
    n_case, n_control : float, optional
        Case and control counts (binary; required).
    prevalence : float, optional
        Disease prevalence (binary); ``n_case / (n_case + n_control)`` when omitted.
    anno : str, optional
        Column with label text for highlighted variants (or, without highlights, the
        ``labels.max`` variants with the largest effects); ``CHR:POS``: position;
        ``GENENAME``: nearest gene (needs ``build``) unless the column exists. Labels
        sit in a row above the plot (positive effects) or below it (negative effects).
    anno_set : sequence of str, optional
        Label these variants (``SNPID`` or ``rsID``) instead.
    anno_alias : mapping, optional
        Variant ID -> label text, replacing the ``anno`` text of those variants.
    anno_max_maf, anno_min_effect : float, optional
        Label only variants with MAF below / |effect| above these (v4 ``anno_x``,
        ``anno_y``): the rare variants of large effect.
    highlight : sequence of str, optional
        Variant IDs whose loci (``highlight_window_kb``) are highlighted.
    highlight_window_kb : float
        Window around each highlighted variant.
    hue : str, optional
        Categorical column colouring the points (palette, with a legend).
    size : str, optional
        Numeric column setting the point area (e.g. ``MLOG10P``), with a legend.
    xlim, ylim : sequence of float, optional
        Axis ranges ``[low, high]``; default: the points' MAF decade to 0.5, and
        +/- 1.25 x the largest |effect|.
    build : str, optional
        Genome build for ``anno="GENENAME"``.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    from gwaslab.algorithm.core.power import infer_beta_range, infer_maf_range

    st = resolve_style(style, style_overrides)
    xlim, ylim = _limits(xlim, "xlim"), _limits(ylim, "ylim")
    values = _power_values(data, binary, sig_level, power, n, n_case, n_control, prevalence)
    check_anno(anno, data.columns, op_name="plot_trumpet", genename=True, anno_set=anno_set, anno_alias=anno_alias)
    for col in (hue, size):
        if col is not None and col not in data.columns:
            raise InputError(f"plot_trumpet: column {col!r} is not in the sumstats")
    pts = trumpet_points(data, sig_level=sig_level)
    pts["HL"] = highlight_groups(pts, highlight, highlight_window_kb)
    if len(pts):
        maf_range = infer_maf_range(float(pts["MAF"].min()))
        beta_range = infer_beta_range(float(pts["BETA_MINOR"].abs().max()))
        x_lo = 10.0 ** np.floor(np.log10(max(float(pts["MAF"].min()), 1e-6)))
        y_hi = Y_MARGIN * float(pts["BETA_MINOR"].abs().max())
    else:
        maf_range, beta_range = (1e-3, 0.5), (1e-4, 3.0)
        x_lo, y_hi = maf_range[0], beta_range[1]
    if xlim is not None:
        maf_range = (min(maf_range[0], xlim[0]), maf_range[1])
    curves = power_curves(binary=binary, values=values, maf_range=maf_range, beta_range=beta_range)
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=0.8)
        draw_power_contours(ax, curves, st)
        legends = [ax.legend(title=LABELS["power"], loc="upper right")]
        legends += _draw_points(ax, pts, st, hue, size)
        for leg in legends[:-1]:
            ax.add_artist(leg)
        reference_lines(ax, None, st.section("thresholds"), y=[0.0])
        ax.set_xscale("log")
        x0, x1 = xlim if xlim is not None else (x_lo, 0.52)
        ax.set_xticks([t for t in MAF_TICKS if x0 <= t <= x1], [_fmt(t) for t in MAF_TICKS if x0 <= t <= x1])
        ax.set_xlim(x0, x1)
        y0, y1 = ylim if ylim is not None else (-y_hi, y_hi)
        ax.set_ylim(y0, y1)
        ax.set_xlabel("Minor allele frequency")
        ax.set_ylabel("Effect size of the minor allele" if not binary else "Effect size of the minor allele (log OR)")
        if anno is not None and len(pts):  # placed in points, so after the axes are set
            _draw_labels(ax, pts, data, st, legends, anno=anno, anno_set=anno_set, anno_alias=anno_alias,
                         default=_label_candidates(pts, highlight, anno_max_maf, anno_min_effect,
                                                   highlight_window_kb), build=build)
    return fig


def trumpet_figure(data: pd.DataFrame, *, out: Optional[Path] = None, style: Union[str, Style] = "academic",
                   style_overrides: Optional[Dict[str, Any]] = None, **kwargs: Any):
    """:func:`plot_trumpet` and, with ``out``, save it (the ``Sumstats.plot_trumpet`` op)."""
    from gwaslab.viz.layout.save import save_figure

    st = resolve_style(style, style_overrides)
    fig = plot_trumpet(data, style=st, **kwargs)
    if out is not None:
        save_figure(fig, out, st)
    return fig
