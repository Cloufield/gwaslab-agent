"""L4 api: plots drawn from files or parameters, without a loaded Sumstats object."""

from __future__ import annotations

import functools
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional

import pandas as pd

from gwaslab.common.errors import UsageError
from gwaslab.common.registry import op
from gwaslab.sumstats.viz_support import save_if_missing, style_params, viz_op_doc

if TYPE_CHECKING:
    from matplotlib.figure import Figure

_VIZ_PARAMS: list[Any] = []


def _viz_params() -> Any:
    """The shared ``VizParamsManager`` for ``gl.*`` plot functions, loaded on first use."""
    if not _VIZ_PARAMS:
        from gwaslab.viz.components.params import VizParamsManager, load_viz_config

        manager = VizParamsManager()
        load_viz_config(manager)
        _VIZ_PARAMS.append(manager)
    return _VIZ_PARAMS[0]


def _resolve(impl: Callable[..., Any], key: str, kwargs: dict[str, Any], log: Any, mode: Optional[str] = None) -> dict[str, Any]:
    manager = _viz_params()
    params = manager.merge(key, kwargs, mode=mode) if mode is not None else manager.merge(key, kwargs)
    if mode is not None:
        return manager.filter(impl, params, key=key, mode=mode, log=log, verbose=params.get("verbose", True))
    return manager.filter(impl, params, key=key, log=log, verbose=params.get("verbose", True))


@op(group="viz", input="none", output="figure")
@viz_op_doc("plot_forest")
def plot_forest(
    data: Path,
    *,
    study_col: str,
    group_col: Optional[str] = None,
    meta: bool = True,
    out: Optional[Path] = None,
    style_overrides: Optional[Dict[str, Any]] = None,
    verbose: bool = True,
) -> "Figure":
    """Forest plot of study effects, with a combined meta-analysis estimate per group.

Parameters
----------
data : Path
    Whitespace-delimited table with one row per study (effect and standard error
    columns, ``beta`` and ``se`` unless set in ``style_overrides``).
study_col : str
    Column with the study labels.
group_col : str, optional
    Column that splits studies into groups (one panel block and estimate per group).
meta : bool
    Add the combined meta-analysis estimate.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this function are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The forest plot.
"""
    from gwaslab.common.log import Log
    from gwaslab.viz.plots.forest import plot_forest as _plot_forest

    log = Log()
    log.write(f" -Loading data from file: {data}", verbose=verbose)
    table = pd.read_csv(data, sep=r"\s+")
    values = {"study_col": study_col, "group_col": group_col, "meta": meta, "verbose": verbose}
    params = _resolve(_plot_forest, "plot_forest", style_params("viz.plot_forest", style_overrides, values, out=out), log)
    params["study_col"] = study_col
    fig = _plot_forest(table, log=log, **params)
    save_if_missing(fig, out)
    return fig


@op(group="viz", input="none", output="figure")
@viz_op_doc("plot_power", "q", replaced={"sig_levels": "sig_level"})
def plot_power(
    *,
    mode: Literal["q", "b"] = "q",
    sig_level: float = 5e-8,
    out: Optional[Path] = None,
    style_overrides: Optional[Dict[str, Any]] = None,
    verbose: bool = True,
) -> "Figure":
    """Theoretical GWAS power curves of effect size against minor allele frequency.

Parameters
----------
mode : {"q", "b"}
    Quantitative (``q``) or binary (``b``) trait; binary-trait keys (``ncases``,
    ``ncontrols``, ``prevalences``) go to ``style_overrides``.
sig_level : float
    Significance threshold on the P scale.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this function are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The power curves.
"""
    from gwaslab.common.log import Log
    from gwaslab.viz.plots.trumpet import plot_power as _plot_power

    log = Log()
    values = {"mode": mode, "sig_levels": sig_level, "verbose": verbose}
    params = _resolve(_plot_power, "plot_power",
                      style_params("viz.plot_power", style_overrides, values, renamed={"sig_levels": "sig_level"}, out=out),
                      log, mode=mode)
    fig = _plot_power(log=log, **params)
    save_if_missing(fig, out)
    return fig


@op(group="viz", input="none", output="figure")
@viz_op_doc("plot_power_x", replaced={"sig_levels": "sig_level"})
def plot_power_x(
    *,
    x: Optional[str] = None,
    mode: Literal["q", "b"] = "q",
    sig_level: float = 5e-8,
    out: Optional[Path] = None,
    style_overrides: Optional[Dict[str, Any]] = None,
    verbose: bool = True,
) -> "Figure":
    """Power curves against a chosen x-axis variable (sample size, MAF, prevalence, ...).

Parameters
----------
x : str, optional
    X-axis variable: ``N`` or ``MAF`` (quantitative), ``N_CASE``, ``N_CONTROL``,
    ``PREVALENCE`` or ``BETA`` (binary). Defaults to ``N`` or ``N_CASE``.
mode : {"q", "b"}
    Quantitative (``q``) or binary (``b``) trait.
sig_level : float
    Significance threshold on the P scale.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this function are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The power curves.
"""
    from gwaslab.common.log import Log
    from gwaslab.viz.plots.trumpet import plot_power_x as _plot_power_x

    log = Log()
    values = {"x": x, "mode": mode, "sig_levels": sig_level, "verbose": verbose}
    params = _resolve(_plot_power_x, "plot_power_x",
                      style_params("viz.plot_power_x", style_overrides, values, renamed={"sig_levels": "sig_level"}, out=out),
                      log)
    fig = _plot_power_x(log=log, **params)
    save_if_missing(fig, out)
    return fig


def _with_new_log(fn: Callable[..., Any]) -> Callable[..., Any]:
    """Python helper behind ``gl.plot_sankey`` (not an op): the L3
    plot functions take a required ``log``; these entry points create one per call."""

    @functools.wraps(fn)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        from gwaslab.common.log import Log

        if len(args) > 1:  # gl.plot_sankey(data, columns, ...)
            kwargs.setdefault("columns", args[1])
            args = args[:1]
        kwargs.setdefault("log", Log())
        return fn(*args, **kwargs)

    return wrapper


def _plot_sankey_impl() -> Callable[..., Any]:
    from gwaslab.viz.plots.sankey import plot_sankey

    return plot_sankey


plot_sankey_with_log = _with_new_log(_plot_sankey_impl())


# --------------------------------------------------------------------------- region panels (8b.2)

def _region_tuple(region: Any, log: Any) -> tuple:
    from gwaslab.qc.normalize_args import _normalize_region

    if region is None:
        raise UsageError("a region is required, e.g. region='7:126253550-128253550'")
    return _normalize_region(region, log=log, verbose=False)


def _finish(fig: "Figure", out: Optional[Path], style: Any, style_overrides: Optional[Dict[str, Any]]) -> "Figure":
    if out is not None:
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.themes import resolve_style

        save_figure(fig, out, resolve_style(style, style_overrides))
    return fig


@op(group="viz", input="none", output="figure")
def plot_track(
    track_path: Path,
    *,
    region: str,
    file_format: Optional[Literal["gtf", "bed", "bigwig", "bigbed"]] = None,
    feature_type: str = "gene",
    name_column: Optional[str] = None,
    highlight: Optional[List[int]] = None,
    ylabel: Optional[str] = None,
    style: str = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Genomic track of a region: genes/intervals (GTF, BED, bigBed) or a signal (bigWig).

Parameters
----------
track_path : Path
    GTF/GFF, BED, bigBed or bigWig file.
region : str
    ``CHR:START-END`` to draw.
file_format : {"gtf", "bed", "bigwig", "bigbed"}, optional
    File format; detected from the extension when omitted.
feature_type : str
    GTF feature drawn (``gene``; exons of drawn genes are drawn as boxes).
name_column : str, optional
    Column with feature names (GTF ``gene_name`` then ``gene_id``; BED ``name``).
highlight : list of int, optional
    bp positions marked by vertical lines; features containing one are highlighted.
ylabel : str, optional
    Track name on the y axis.
style : str
    Theme (``gwaslab list styles``); the ``tracks`` style section applies.
style_overrides : dict, optional
    Dotted style keys, e.g. ``{"tracks.color": "#000000", "figure.width": "double"}``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The track figure.
"""
    from gwaslab.common.log import Log
    from gwaslab.io.formats.tracks import read_track
    from gwaslab.viz.plots.track import plot_track as _plot_track
    from gwaslab.viz.prepare.tracks import track_features, track_signal

    log = Log()
    reg = _region_tuple(region, log)
    track = read_track(str(track_path), reg, file_format=file_format, verbose=verbose, log=log)
    if track.format == "bigwig":
        data = track_signal(track, reg)
    else:
        data = track_features(track, reg, name_column=name_column, feature_type=feature_type,
                              highlight_positions=highlight)
    log.write(f" -Drawing {len(data)} {'values' if track.format == 'bigwig' else 'features'}", verbose=verbose)
    fig = _plot_track(data, reg, style, style_overrides, ylabel=ylabel, variant_positions=highlight)
    return _finish(fig, out, style, style_overrides)


@op(group="viz", input="none", output="figure")
def plot_arc(
    bedpe_path: Path,
    *,
    region: str,
    score_col: Optional[str] = None,
    min_score: Optional[float] = None,
    max_arcs: Optional[int] = None,
    highlight: Optional[List[int]] = None,
    style: str = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Arcs joining the two ends of each cis contact of a BEDPE file in a region.

Parameters
----------
bedpe_path : Path
    BEDPE file (0-based, half-open ends).
region : str
    ``CHR:START-END`` to draw; contacts touching it (5% flank) are drawn.
score_col : str, optional
    Column colouring arcs (``arcs.cmap``, with a colour bar); uniform ``arcs.color`` when omitted.
min_score : float, optional
    Drop contacts with ``score_col`` below this value.
max_arcs : int, optional
    Draw at most this many contacts (first rows of the file).
highlight : list of int, optional
    bp positions marked by vertical lines.
style : str
    Theme (``gwaslab list styles``); the ``arcs`` style section applies.
style_overrides : dict, optional
    Dotted style keys, e.g. ``{"arcs.alpha": 0.5}``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The arc figure.
"""
    from gwaslab.common.log import Log
    from gwaslab.io.formats.tracks import read_arcs
    from gwaslab.viz.plots.arc import plot_arc as _plot_arc
    from gwaslab.viz.prepare.tracks import arcs_table

    log = Log()
    reg = _region_tuple(region, log)
    table = arcs_table(read_arcs(str(bedpe_path), verbose=verbose, log=log), reg, score_col=score_col,
                       min_score=min_score, max_arcs=max_arcs)
    table.attrs["score_col"] = score_col
    log.write(f" -Drawing {len(table)} cis contacts", verbose=verbose)
    fig = _plot_arc(table, reg, style, style_overrides, variant_positions=highlight)
    return _finish(fig, out, style, style_overrides)


@op(group="viz", input="none", output="figure")
def plot_panels(
    layout: Path,
    *,
    region: Optional[str] = None,
    data: Optional[Dict[str, Any]] = None,
    style: Optional[str] = None,
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Stacked panels over one region from a YAML layout of named layers.

Parameters
----------
layout : Path
    YAML file (or, from Python, a dict) with ``panels: [{layers: [{layer: <name>, ...}]}]``
    and optional ``region``, ``figure`` (``width``, ``height``, ``aspect``,
    ``height_ratios``), ``style``, ``style_overrides`` and ``variants`` (bp positions
    marked on every panel). Layers: ``feature_track`` (``file:`` GTF/BED/bigBed),
    ``signal_track`` (``file:`` bigWig, or ``data:`` a track bundle), ``arcs`` (``file:``
    BEDPE, ``score:``), ``chromatin`` (``files:``, ``labels:``), ``ld_block`` (``vcf:``,
    ``data:`` sumstats), ``contact_map`` (``data:`` a contact bundle), ``variant_lines``;
    see ``docs/reference/viz.md``.
region : str, optional
    ``CHR:START-END``; overrides the layout's ``region``.
data : dict, optional
    Python only: objects named by ``data:`` in layer entries (Sumstats, DataFrames,
    AlphaGenome bundles). An ``ld_block`` layer uses ``data["sumstats"]`` by default.
style : str, optional
    Theme; overrides the layout's ``style`` (default ``academic``).
style_overrides : dict, optional
    Dotted style keys; applied over the layout's ``style_overrides`` and ``figure``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The stacked panels.
"""
    from gwaslab.api.panels import LayoutContext, build_panels, figure_overrides, read_layout
    from gwaslab.common.log import Log
    from gwaslab.viz.plots.panels import plot_panels as _plot_panels

    log = Log()
    spec, base_dir = read_layout(layout)
    reg = _region_tuple(region if region is not None else spec.get("region"), log)
    theme = style or spec.get("style") or "academic"
    overrides = {**figure_overrides(spec), **(spec.get("style_overrides") or {}), **(style_overrides or {})}
    log.write("Start to create stacked panels...", verbose=verbose)
    ctx = LayoutContext(region=reg, data=dict(data or {}), base_dir=base_dir, log=log, verbose=verbose)
    panels, titles = build_panels(spec, ctx)
    fig = _plot_panels(panels, reg, theme, overrides, titles=titles, variant_positions=spec.get("variants"))
    log.write("Finished creating stacked panels.", verbose=verbose)
    return _finish(fig, out, theme, overrides)


def plot_ld_block(
    r2: Any,
    pos: Any,
    *,
    region: Optional[Any] = None,
    highlight: Optional[List[int]] = None,
    style: str = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
) -> "Figure":
    """LD block from an r2 matrix (Python helper ``gl.plot_ld_block``; not an op).

    For LD computed from a reference panel use ``Sumstats.plot_ld_block``.

    Parameters
    ----------
    r2 : array-like
        ``n x n`` r2 matrix (NaN for missing pairs).
    pos : array-like
        bp position of each of the ``n`` variants (increasing).
    region : str or tuple, optional
        ``CHR:START-END`` spanned by the triangle; ``min(pos)..max(pos)`` when omitted.
    highlight : list of int, optional
        Positions of variants whose connectors are highlighted.
    style, style_overrides, out
        Theme, dotted overrides (sections ``ld`` and ``ld_block``) and output file.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import numpy as np

    from gwaslab.common.log import Log
    from gwaslab.viz.plots.ld_heatmap import plot_ld_block as _plot_ld_block
    from gwaslab.viz.prepare.ld_block import LDBlock

    pos = np.asarray(pos, dtype=float)
    reg = (0, int(pos.min()), int(pos.max())) if region is None else _region_tuple(region, Log())
    hl = np.isin(pos, np.asarray(highlight or [], dtype=float))
    block = LDBlock(r2=np.asarray(r2, dtype=float), pos=pos, xspan=(reg[1], reg[2]), highlight=hl)
    fig = _plot_ld_block(block, reg, style, style_overrides)
    return _finish(fig, out, style, style_overrides)
