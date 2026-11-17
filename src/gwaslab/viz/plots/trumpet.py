"""Trumpet plot: effect size of significant variants against MAF, with power curves.

L3 plot: prepare (:mod:`gwaslab.viz.prepare.trumpet`, :mod:`gwaslab.viz.prepare.power`)
-> draw -> layout. Op: ``Sumstats.plot_trumpet``. Theoretical curves alone are
:func:`gwaslab.viz.plots.power.plot_power`.
"""

from __future__ import annotations

from typing import Any, Dict, Mapping, Optional, Sequence, Union

import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.viz.layers.labels import side_labels
from gwaslab.viz.layers.regression import reference_lines
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.plots.power import MAF_TICKS, _fmt, draw_power_contours
from gwaslab.viz.prepare.power import LABELS, power_curves
from gwaslab.viz.prepare.labels import check_anno, id_mask, select_labels
from gwaslab.viz.prepare.manhattan import highlight_groups
from gwaslab.viz.prepare.trumpet import trumpet_points
from gwaslab.viz.themes import Style, resolve_style, style_context


def plot_trumpet(data: pd.DataFrame, *, binary: bool = False, sig_level: float = 5e-8,
                 power: Sequence[float] = (0.2, 0.4, 0.6, 0.8), n: Optional[float] = None,
                 n_case: Optional[float] = None, n_control: Optional[float] = None,
                 prevalence: Optional[float] = None, anno: Optional[str] = None,
                 anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None,
                 highlight: Optional[Sequence[str]] = None, highlight_window_kb: float = 500,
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
        ``labels.max`` variants with the largest effects); ``CHR:POS``: position.
    anno_set : sequence of str, optional
        Label these variants (``SNPID`` or ``rsID``) instead.
    anno_alias : mapping, optional
        Variant ID -> label text, replacing the ``anno`` text of those variants.
    highlight : sequence of str, optional
        Variant IDs whose loci (``highlight_window_kb``) are highlighted.
    highlight_window_kb : float
        Window around each highlighted variant.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    from gwaslab.algorithm.core.power import infer_beta_range, infer_maf_range

    st = resolve_style(style, style_overrides)
    if binary:
        if n_case is None or n_control is None:
            raise InputError("a binary trumpet plot needs n_case and n_control")
        if prevalence is None:
            prevalence = n_case / (n_case + n_control)
        values = {"power": list(power), "sig_level": [sig_level], "n_case": [n_case], "n_control": [n_control],
                  "prevalence": [prevalence]}
    else:
        if n is None:
            if "N" not in data.columns:
                raise InputError("a quantitative trumpet plot needs n or an N column")
            n = float(data["N"].median())
        values = {"power": list(power), "sig_level": [sig_level], "n": [n]}
    check_anno(anno, data.columns, op_name="plot_trumpet", anno_set=anno_set, anno_alias=anno_alias)
    pts = trumpet_points(data, sig_level=sig_level)
    pts["HL"] = highlight_groups(pts, highlight, highlight_window_kb)
    if len(pts):
        maf_range = infer_maf_range(float(pts["MAF"].min()))
        beta_range = infer_beta_range(float(pts["BETA_MINOR"].abs().max()))
    else:
        maf_range, beta_range = (1e-3, 0.5), (1e-4, 3.0)
    curves = power_curves(binary=binary, values=values, maf_range=maf_range, beta_range=beta_range)
    sc = st.section("scatter")
    with style_context(st):
        fig, (ax,) = make_figure(st, aspect=0.8)
        draw_power_contours(ax, curves, st)
        curve_legend = ax.legend(title=LABELS["power"], loc="upper right")
        base = pts.loc[pts["HL"] < 0]
        ax.scatter(base["MAF"], base["BETA_MINOR"], s=sc["size"] ** 2, c=st["chromosome.colors"][0],
                   marker=sc["marker"], alpha=sc["alpha"], linewidths=sc["edgewidth"],
                   rasterized=sc["rasterized"], zorder=2)
        hcols = st["highlight.colors"]
        for i, g in pts.loc[pts["HL"] >= 0].groupby("HL"):
            ax.scatter(g["MAF"], g["BETA_MINOR"], s=st["highlight.size"] ** 2, c=hcols[int(i) % len(hcols)],
                       marker=sc["marker"], linewidths=sc["edgewidth"], zorder=3)
        ax.add_artist(curve_legend)
        reference_lines(ax, None, st.section("thresholds"), y=[0.0])
        ax.set_xscale("log")
        ax.set_xticks(MAF_TICKS, [_fmt(t) for t in MAF_TICKS])
        ax.set_xlim(maf_range[0] / 2, 0.52)
        ax.set_xlabel("Minor allele frequency")
        ax.set_ylabel("Effect size of the minor allele" if not binary else "Effect size of the minor allele (log OR)")
        if anno is not None and len(pts):  # placed in points, so after the axes are set
            # highlighted variants, or the largest effects
            default = id_mask(pts, highlight) if highlight else pd.Series(True, index=pts.index)
            lab = select_labels(pts.assign(ABS_BETA=pts["BETA_MINOR"].abs()), anno=anno, default=default,
                                rank="ABS_BETA", max_rows=int(st["labels.max"]), anno_set=anno_set,
                                anno_alias=anno_alias, source=data, op_name="plot_trumpet")
            side_labels(ax, lab, st.section("labels"), x="MAF", y="BETA_MINOR")
    return fig
