"""L4 api: plots drawn from files or parameters, without a loaded Sumstats object."""

from __future__ import annotations

from gwaslab_agent.io.formats.tabular import read_delimited

from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Literal, Mapping, Optional

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def _finish(fig: "Figure", out: Optional[Path], style: Any, **titles: Optional[str]) -> "Figure":
    """Set the user's ``title``/``xlabel``/``ylabel``, write ``out`` with the theme's save settings."""
    from gwaslab_agent.viz.layout.titles import label_figure

    label_figure(fig, style, **titles)
    if out is not None:
        from gwaslab_agent.viz.layout.save import save_figure

        save_figure(fig, out, style)
    return fig


def _read_table(data: Any, log: Any, verbose: bool) -> pd.DataFrame:
    if isinstance(data, pd.DataFrame):
        return data
    log.write(f" -Loading data from file: {data}", verbose=verbose)
    return read_delimited(data, sep=r"\s+")


@op(group="viz", input="none", output="figure", topic="plot_effect")
def plot_forest(
    data: Path,
    *,
    study_col: str,
    beta_col: str = "beta",
    se_col: str = "se",
    group_col: Optional[str] = None,
    meta: bool = True,
    ratio: bool = True,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Forest plot of study effects, with a fixed-effect meta-analysis estimate per group.

Parameters
----------
data : Path
    Whitespace-delimited table with one row per study (a DataFrame is accepted from
    Python).
study_col : str
    Column with the study labels.
beta_col : str
    Column with the effects (log odds ratios when ``ratio``).
se_col : str
    Column with the standard errors.
group_col : str, optional
    Column that splits studies into groups (one block and estimate per group).
meta : bool
    Add the inverse-variance fixed-effect estimate and Cochran's Q per group.
ratio : bool
    Show exp(effect) (odds ratios) with the reference at 1; otherwise the effects.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys (``{"errorbar.linewidth": 1}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The forest plot.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.viz.plots.forest import plot_forest as _plot_forest
    from gwaslab_agent.viz.themes import resolve_style

    log = Log()
    st = resolve_style(style, style_overrides)
    table = _read_table(data, log, verbose)
    fig = _plot_forest(table, study_col=study_col, beta_col=beta_col, se_col=se_col, group_col=group_col,
                       meta=meta, ratio=ratio, style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


_POWER_DEFAULTS: Dict[str, List[float]] = {
    "power": [0.2, 0.4, 0.6, 0.8], "sig_level": [5e-8], "n": [1000], "n_case": [5000], "n_control": [5000],
    "prevalence": [0.1], "maf": [0.1], "beta": [0.1]}


def _power_values(binary: bool, **values: Optional[List[float]]) -> Dict[str, List[float]]:
    """Fill defaults; keep ``n`` (quantitative) or ``n_case``/``n_control``/``prevalence`` (binary)."""
    keep = ("n_case", "n_control", "prevalence") if binary else ("n",)
    out = {}
    for k, v in values.items():
        if k in ("n", "n_case", "n_control", "prevalence") and k not in keep:
            continue
        out[k] = list(v) if v is not None else list(_POWER_DEFAULTS[k])
    swept_other = any(len(v) > 1 for k, v in out.items() if k != "power" and values.get(k) is not None)
    if values.get("power") is None and swept_other:
        out["power"] = [0.8]
    return out


@op(group="viz", input="none", output="figure", topic="plot_other", see_also="stats", cite_when={"skol2006": "trait=\"binary\""})
def plot_power(
    *,
    trait: Literal["quantitative", "binary"] = "quantitative",
    power: Optional[List[float]] = None,
    sig_level: Optional[List[float]] = None,
    n_samples: Optional[List[int]] = None,
    n_case: Optional[List[int]] = None,
    n_control: Optional[List[int]] = None,
    prevalence: Optional[List[float]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Theoretical GWAS power curves: effect size reaching a power against minor allele frequency.

Each quantity is a list; one of them may hold several values, giving one curve per value
(by default one curve per power level).

Parameters
----------
trait : {"quantitative", "binary"}
    Trait type; binary traits use ``n_case``, ``n_control`` and ``prevalence``,
    quantitative traits use ``n``.
power : list of float, optional
    Target power; default ``[0.2, 0.4, 0.6, 0.8]``, or ``[0.8]`` when another
    quantity holds several values.
sig_level : list of float, optional
    Significance threshold on the P scale; default ``[5e-8]``.
n_samples : list of int, optional
    Sample size (quantitative); default ``[1000]``.
n_case : list of int, optional
    Number of cases (binary); default ``[5000]``.
n_control : list of int, optional
    Number of controls (binary); default ``[5000]``.
prevalence : list of float, optional
    Disease prevalence (binary); default ``[0.1]``.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys; see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The power curves.
"""
    from gwaslab_agent.viz.plots.power import plot_power as _plot_power
    from gwaslab_agent.viz.themes import resolve_style

    binary = trait == "binary"
    if binary:
        from gwaslab_agent.common.registry import record_citation

        record_citation("skol2006")
    st = resolve_style(style, style_overrides)
    values = _power_values(binary, power=power, sig_level=sig_level, n=n_samples, n_case=n_case,
                           n_control=n_control, prevalence=prevalence)
    return _finish(_plot_power(binary=binary, values=values, style=st), out, st, title=title, xlabel=xlabel,
                   ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="plot_other", see_also="stats", cite_when={"skol2006": "trait=\"binary\""})
def plot_power_x(
    *,
    x: Optional[Literal["n_samples", "n_case", "n_control", "maf", "effect", "prevalence"]] = None,
    trait: Literal["quantitative", "binary"] = "quantitative",
    x_range: Optional[List[float]] = None,
    maf: Optional[List[float]] = None,
    effect: Optional[List[float]] = None,
    sig_level: Optional[List[float]] = None,
    n_samples: Optional[List[int]] = None,
    n_case: Optional[List[int]] = None,
    n_control: Optional[List[int]] = None,
    prevalence: Optional[List[float]] = None,
    power_lines: Optional[List[float]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Power curves against a chosen x-axis variable (sample size, MAF, effect size, prevalence).

The other quantities are lists; one of them may hold several values, giving one curve per
value.

Parameters
----------
x : {"n_samples", "n_case", "n_control", "maf", "effect", "prevalence"}, optional
    X-axis variable: ``n_samples``, ``maf`` or ``effect`` (quantitative); ``n_case``,
    ``n_control``, ``maf``, ``effect`` or ``prevalence`` (binary). Defaults to
    ``n_samples`` or ``n_case``.
trait : {"quantitative", "binary"}
    Trait type.
x_range : list of float, optional
    ``[low, high]`` of the x axis; a default range per variable otherwise.
maf : list of float, optional
    Minor (risk) allele frequency; default ``[0.1]``.
effect : list of float, optional
    Effect size (log OR for binary traits); default ``[0.1]``.
sig_level : list of float, optional
    Significance threshold on the P scale; default ``[5e-8]``.
n_samples : list of int, optional
    Sample size (quantitative); default ``[1000]``.
n_case : list of int, optional
    Number of cases (binary); default ``[5000]``.
n_control : list of int, optional
    Number of controls (binary); default ``[5000]``.
prevalence : list of float, optional
    Disease prevalence (binary); default ``[0.1]``.
power_lines : list of float, optional
    Horizontal guides at these power levels; default ``[0.8]``.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys; see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The power curves.
"""
    from gwaslab_agent.common.errors import UsageError
    from gwaslab_agent.viz.plots.power import plot_power_x as _plot_power_x
    from gwaslab_agent.viz.themes import resolve_style

    binary = trait == "binary"
    if binary:
        from gwaslab_agent.common.registry import record_citation

        record_citation("skol2006")
    x = {"n_samples": "n", "effect": "beta"}.get(x, x) if x is not None else ("n_case" if binary else "n")
    if x_range is not None and len(x_range) != 2:
        raise UsageError(f"x_range must be [low, high]; got {x_range!r}")
    st = resolve_style(style, style_overrides)
    values = _power_values(binary, maf=maf, beta=effect, sig_level=sig_level, n=n_samples, n_case=n_case,
                           n_control=n_control, prevalence=prevalence)
    fig = _plot_power_x(binary=binary, x=x, values=values,
                        power_lines=power_lines if power_lines is not None else [0.8],
                        x_range=tuple(x_range) if x_range is not None else None, style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="plot_other", see_also="h2_rg")
def plot_rg(
    data: Path,
    *,
    sig_level: float = 0.05,
    correction: Literal["fdr", "bonferroni", "none"] = "fdr",
    show_rg: Literal["none", "upper", "all"] = "none",
    stars: Optional[List[str]] = None,
    order: Optional[List[str]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Genetic correlation heatmap from LDSC rg results.

Colour is rg on the diverging scale; a cell is full size when significant after
``correction`` and shrinks with -log10(P) otherwise. Stars mark P < ``sig_level``; by
default raw (``*``), after FDR (``**``) and after Bonferroni (``***``) correction.

Parameters
----------
data : Path
    LDSC ``--rg`` log (``.log``) or a whitespace-delimited table with ``p1``, ``p2``,
    ``rg`` and ``p`` columns (a DataFrame, e.g. from ``read_ldsc(mode="rg")``, is
    accepted from Python).
sig_level : float
    Significance level for stars and full-size cells.
correction : {"fdr", "bonferroni", "none"}
    Multiple-testing correction deciding the cell size.
show_rg : {"none", "upper", "all"}
    Write rg values (bold, in their scale colour) instead of squares: ``"upper"`` in the
    upper triangle, with squares and stars below the diagonal (needs ``order``, so both
    axes hold the same traits); ``"all"`` in every off-diagonal cell, stars after the
    value.
stars : list of {"none", "fdr", "bonferroni"}, optional
    Star rules from least to most stringent: the k-th correction passed at
    ``sig_level`` gives k stars. Default ``["none", "fdr", "bonferroni"]``; ``[]`` = no
    stars.
order : list of str, optional
    Traits of both axes, in this order (traits not listed are left out). Without it,
    rows are the ``p1`` traits and columns the ``p2`` traits, in first-seen order.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys (``{"diverging.colors": [...]}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The heatmap.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.viz.plots.rg_heatmap import plot_rg as _plot_rg
    from gwaslab_agent.viz.themes import resolve_style

    log = Log()
    st = resolve_style(style, style_overrides)
    if not isinstance(data, pd.DataFrame) and str(data).endswith(".log"):
        from gwaslab_agent.io.formats.ldsc_results import read_ldsc

        table = read_ldsc([str(data)], mode="rg")
    else:
        table = _read_table(data, log, verbose)
    fig = _plot_rg(table, sig_level=sig_level, correction=correction, show_rg=show_rg, order=order,
                   stars=tuple(stars) if stars is not None else ("none", "fdr", "bonferroni"), style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="plot_other", see_also="plot_effect")
def plot_scatter(
    data: Path,
    *,
    x: str,
    y: str,
    x_se: Optional[str] = None,
    y_se: Optional[str] = None,
    hue: Optional[str] = None,
    regression: bool = True,
    diagonal: bool = False,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Scatter plot of two numeric columns of a table, with optional error bars and fitted line.

The regression line is the least-squares fit of ``y`` on ``x`` over all plotted rows;
its text gives ``y = a + bx``, Pearson's r and the P value of the slope. Rows where
``x`` or ``y`` is not a number are left out.

Parameters
----------
data : Path
    Whitespace-delimited table (a DataFrame is accepted from Python).
x : str
    Column on the x axis (also its title).
y : str
    Column on the y axis (also its title).
x_se : str, optional
    Column with the standard errors of ``x``, drawn as ± 1 SE horizontal bars.
y_se : str, optional
    Column with the standard errors of ``y``, drawn as ± 1 SE vertical bars.
hue : str, optional
    Column whose values get one palette colour each, with a key.
regression : bool
    Draw the fitted line and its text (``y = a + bx``, r, P).
diagonal : bool
    Draw the y = x line.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the column name.
ylabel : str, optional
    y-axis title, replacing the column name.
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys (``{"scatter.size": 5}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The scatter plot.
"""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.viz.plots.scatter import plot_scatter as _plot_scatter
    from gwaslab_agent.viz.themes import resolve_style

    log = Log()
    st = resolve_style(style, style_overrides)
    table = _read_table(data, log, verbose)
    fig = _plot_scatter(table, x=x, y=y, x_se=x_se, y_se=y_se, hue=hue, regression=regression,
                        diagonal=diagonal, style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


def plot_sankey(
    data: Any,
    columns: List[str],
    *,
    weight: Optional[str] = None,
    color_by: Literal["first", "source", "target"] = "first",
    stage_labels: Optional[List[str]] = None,
    colors: Optional[Dict[str, str]] = None,
    beta_bins: Optional[List[float]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
) -> "Figure":
    """Sankey diagram of rows flowing across ordered categorical stages (``gl.plot_sankey``).

Python helper over the ``viz.plot_sankey`` op for a DataFrame or a Sumstats object.

Parameters
----------
data : pandas.DataFrame or Sumstats
    Input table.
columns : list of str
    Ordered stages: presets ``MAF``, ``P``, ``BETA``, ``STATUS`` or categorical column
    names.
weight : str, optional
    Column with row weights; each row counts 1 otherwise.
color_by : {"first", "source", "target"}
    Ribbon colour from the first stage, the source node or the target node.
stage_labels : list of str, optional
    Titles under the stages (default: the stage names).
colors : dict, optional
    Category -> colour, overriding the preset scales (``sankey.*_colors``) and the
    palette.
beta_bins : list of float, optional
    |BETA| thresholds of the ``BETA`` preset (default 0.3, 0.1, 0.05).
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys; see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).

Returns
-------
matplotlib.figure.Figure
    The Sankey diagram.
"""
    from gwaslab_agent.viz.plots.sankey import sankey_figure

    kwargs = dict(columns=list(columns), weight=weight, color_by=color_by, stage_labels=stage_labels,
                  colors=colors, style=style, style_overrides=style_overrides, out=out, title=title,
                  xlabel=xlabel, ylabel=ylabel)
    if hasattr(data, "plot_sankey") and hasattr(data, "data"):
        return data.plot_sankey(beta_bins=beta_bins, **kwargs)
    return sankey_figure(data, beta_bins=beta_bins or (0.3, 0.1, 0.05), **kwargs)


# --------------------------------------------------------------------------- region panels (8b.2)

def _region_tuple(region: Any, log: Any, species: Optional[str] = None) -> tuple:
    from gwaslab_agent.qc.normalize_args import _normalize_region

    if region is None:
        raise UsageError("a region is required, e.g. region='7:126253550-128253550'")
    with log.muted():
        return _normalize_region(region, species=species, log=log)


def _data_build(data: Optional[Mapping[str, Any]]) -> Optional[str]:
    """Genome build of the first Sumstats among the layout's ``data`` (gene tracks)."""
    from gwaslab_agent.sumstats.sumstats import Sumstats

    for value in (data or {}).values():
        if isinstance(value, Sumstats) and value.build not in (None, "99"):
            return value.build
    return None


def _finish_styled(fig: "Figure", out: Optional[Path], style: Any, style_overrides: Optional[Dict[str, Any]],
                   **titles: Optional[str]) -> "Figure":
    from gwaslab_agent.viz.themes import resolve_style

    return _finish(fig, out, resolve_style(style, style_overrides), **titles)


@op(group="viz", input="none", output="figure", topic="plot_region")
def plot_track(
    track_path: Path,
    *,
    region: str,
    file_format: Optional[Literal["gtf", "bed", "bigwig", "bigbed"]] = None,
    feature_type: str = "gene",
    name_column: Optional[str] = None,
    highlight: Optional[List[int]] = None,
    ylabel: Optional[str] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None,
    style: str = "gwaslab",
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
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
style : str
    Theme (``gwaslab`` or a theme YAML file); the ``tracks`` style section applies.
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
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.io.formats.tracks import read_track
    from gwaslab_agent.viz.plots.track import plot_track as _plot_track
    from gwaslab_agent.viz.prepare.tracks import track_features, track_signal

    log = Log()
    reg = _region_tuple(region, log)
    track = read_track(str(track_path), reg, file_format=file_format, log=log)
    if track.format == "bigwig":
        data = track_signal(track, reg)
    else:
        data = track_features(track, reg, name_column=name_column, feature_type=feature_type,
                              highlight_positions=highlight)
    log.write(f" -Drawing {len(data)} {'values' if track.format == 'bigwig' else 'features'}", verbose=verbose)
    fig = _plot_track(data, reg, style, style_overrides, ylabel=ylabel, variant_positions=highlight)
    return _finish_styled(fig, out, style, style_overrides, title=title, xlabel=xlabel)


@op(group="viz", input="none", output="figure", topic="plot_region")
def plot_arc(
    bedpe_path: Path,
    *,
    region: str,
    score_col: Optional[str] = "auto",
    min_score: Optional[float] = None,
    max_arcs: Optional[int] = None,
    highlight: Optional[List[int]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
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
    Column colouring arcs (``arcs.cmap``, with a colour bar). ``"auto"`` uses the BEDPE ``score``
    column when it holds numbers; ``None`` or ``"none"``: uniform ``arcs.color``.
min_score : float, optional
    Drop contacts with ``score_col`` below this value.
max_arcs : int, optional
    Draw at most this many contacts (first rows of the file).
highlight : list of int, optional
    bp positions marked by vertical lines.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file); the ``arcs`` style section applies.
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
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.io.formats.tracks import read_arcs
    from gwaslab_agent.viz.plots.arc import plot_arc as _plot_arc
    from gwaslab_agent.viz.prepare.tracks import arcs_table

    log = Log()
    reg = _region_tuple(region, log)
    table = arcs_table(read_arcs(str(bedpe_path), log=log), reg, score_col=score_col,
                       min_score=min_score, max_arcs=max_arcs)
    log.write(f" -Drawing {len(table)} cis contacts"
              + (f", coloured by {table.attrs['score_col']}" if table.attrs.get("score_col") else ""), verbose=verbose)
    fig = _plot_arc(table, reg, style, style_overrides, variant_positions=highlight)
    return _finish_styled(fig, out, style, style_overrides, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="plot_region")
def plot_panels(
    layout: Path,
    *,
    region: Optional[str] = None,
    data: Optional[Dict[str, Any]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: Optional[str] = None,
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Stacked panels from a YAML layout: named layers over a region, or whole panels by kind.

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
    see ``docs/reference/viz.md``. A panel may instead be ``{kind: <name>, ...}``:
    ``regional`` (``data:``, ``ld_vcf:``, ``lead:``, ``anno:``), ``genes`` (``gtf:``),
    ``pip`` (``pipcs:``, optional ``title:`` for the y-axis label) over a region,
    or ``association`` (``data:``, ``anno:``) for
    genome-wide Manhattan panels in a layout without a region.
region : str, optional
    ``CHR:START-END``; overrides the layout's ``region``. Required unless every panel is
    ``kind: association``.
data : dict, optional
    Python only: objects named by ``data:`` in layer entries (Sumstats, DataFrames,
    AlphaGenome bundles). An ``ld_block`` layer uses ``data["sumstats"]`` by default.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str, optional
    Theme; overrides the layout's ``style`` (default ``gwaslab``).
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
    from gwaslab_agent.api.panels import LayoutContext, build_panels, figure_overrides, read_layout
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.viz.plots.panels import plot_panels as _plot_panels

    log = Log()
    spec, base_dir = read_layout(layout)
    reg_value = region if region is not None else spec.get("region")
    ctx = LayoutContext(region=None, data=dict(data or {}), base_dir=base_dir, build=_data_build(data), log=log,
                        verbose=verbose)
    ctx.region = _region_tuple(reg_value, log, ctx.species()) if reg_value is not None else None
    reg = ctx.region
    theme = style or spec.get("style") or "gwaslab"
    overrides = {**figure_overrides(spec), **(spec.get("style_overrides") or {}), **(style_overrides or {})}
    log.write(" -Creating stacked panels...", verbose=verbose)
    panels, titles = build_panels(spec, ctx)
    fig = _plot_panels(panels, reg, theme, overrides, titles=titles, variant_positions=spec.get("variants"),
                       species=ctx.species(), build=ctx.build, log=log if verbose else None)
    return _finish_styled(fig, out, theme, overrides, title=title, xlabel=xlabel, ylabel=ylabel)


def plot_ld_block(
    r2: Any,
    pos: Any,
    *,
    region: Optional[Any] = None,
    highlight: Optional[List[int]] = None,
    title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
    style: str = "gwaslab",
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
    title : str, optional
        Figure title, above the plot at the left.
    xlabel : str, optional
        x-axis title, replacing the plot's own.
    ylabel : str, optional
        y-axis title of the main panels (the last line of a study-name title).
    style, style_overrides, out
        Theme, dotted overrides (sections ``ld`` and ``ld_block``) and output file.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import numpy as np

    from gwaslab_agent.common.log import Log
    from gwaslab_agent.viz.plots.ld_heatmap import plot_ld_block as _plot_ld_block
    from gwaslab_agent.viz.prepare.ld_block import LDBlock

    pos = np.asarray(pos, dtype=float)
    reg = (0, int(pos.min()), int(pos.max())) if region is None else _region_tuple(region, Log())
    hl = np.isin(pos, np.asarray(highlight or [], dtype=float))
    block = LDBlock(r2=np.asarray(r2, dtype=float), pos=pos, xspan=(reg[1], reg[2]), highlight=hl)
    fig = _plot_ld_block(block, reg, style, style_overrides)
    return _finish_styled(fig, out, style, style_overrides, title=title, xlabel=xlabel, ylabel=ylabel)


def _prs_plot_table(data, traits=None, scores=None):
    from gwaslab_agent.io import read_table

    if isinstance(data, pd.DataFrame):
        frame = data
    elif Path(data).suffix == ".parquet":
        frame = read_table(data)
    else:
        frame = read_table(data, dtype=dict.fromkeys(("TRAIT", "SCORE", "MODEL"), "string"),
                           keep_default_na=False, na_values=[""])
    if traits:
        frame = frame.loc[frame["TRAIT"].isin(traits)]
    if scores:
        frame = frame.loc[frame["SCORE"].isin(scores)]
    return frame


@op(group="viz", input="none", output="figure", topic="prs")
def plot_prs_distribution(data: Path, *, score: str, group: Optional[str] = None, bins: int = 30,
                          style: str = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None,
                          title: Optional[str] = None, xlabel: Optional[str] = None,
                          ylabel: Optional[str] = None, out: Optional[Path] = None) -> "Figure":
    """Plot individual score distributions with shared bin boundaries.

    Parameters
    ----------
    data : Path
        Sample table or PLINK scores. Python accepts a DataFrame.
    score : str
        Numeric score column.
    group : str, optional
        Label column for overlaid histograms.
    bins : int
        Number of histogram bins.
    style : str
        GWASLab figure theme.
    style_overrides : dict, optional
        Dotted theme key overrides.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis title.
    ylabel : str, optional
        Vertical axis title.
    out : Path, optional
        Destination figure path.
    """
    from gwaslab_agent.io.prs import observed_prs, read_prs
    from gwaslab_agent.viz.plots.prs import draw_prs_distribution
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    frame = data if isinstance(data, pd.DataFrame) else read_prs(data)
    fig = draw_prs_distribution(observed_prs(frame, [score]), score, group, bins, st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="prs")
def plot_prs_roc(data: Path, *, traits: Optional[list[str]] = None, scores: Optional[list[str]] = None,
                 style: str = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None,
                 title: Optional[str] = None, xlabel: Optional[str] = None,
                 ylabel: Optional[str] = None, out: Optional[Path] = None) -> "Figure":
    """Plot in-sample ROC curves using predictions from the fitted evaluation models.

    Parameters
    ----------
    data : Path
        Evaluation ROC table or DataFrame.
    traits : list of str, optional
        Binary traits to display.
    scores : list of str, optional
        Score names to display.
    style : str
        GWASLab figure theme.
    style_overrides : dict, optional
        Dotted theme key overrides.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis title.
    ylabel : str, optional
        Vertical axis title.
    out : Path, optional
        Destination figure path.
    """
    from gwaslab_agent.viz.plots.prs import draw_prs_roc
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    fig = draw_prs_roc(_prs_plot_table(data, traits, scores), st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="prs")
def plot_prs_quantiles(data: Path, *, metric: Literal["effect", "case_fraction", "case_share", "case_ratio"] = "effect",
                       ratio_traits: Optional[list[str]] = None, traits: Optional[list[str]] = None,
                       scores: Optional[list[str]] = None, style: str = "gwaslab",
                       style_overrides: Optional[Dict[str, Any]] = None, title: Optional[str] = None,
                       xlabel: Optional[str] = None, ylabel: Optional[str] = None,
                       out: Optional[Path] = None) -> "Figure":
    """Plot adjusted quantile effects or observed case proportions and count ratios.

    Parameters
    ----------
    data : Path
        Evaluation quantiles table or DataFrame.
    metric : str
        Adjusted effect, within-group case fraction, share of cases, or case count ratio.
    ratio_traits : list of str, optional
        Numerator and denominator binary traits for case_ratio.
    traits : list of str, optional
        Phenotypes to display.
    scores : list of str, optional
        Score names to display.
    style : str
        GWASLab figure theme.
    style_overrides : dict, optional
        Dotted theme key overrides.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis title.
    ylabel : str, optional
        Vertical axis title.
    out : Path, optional
        Destination figure path.
    """
    from gwaslab_agent.viz.plots.prs import draw_prs_quantiles
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    fig = draw_prs_quantiles(_prs_plot_table(data, traits, scores), metric, ratio_traits, st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="viz", input="none", output="figure", topic="prs")
def plot_prs_comparison(data: Path, *, kind: Literal["effect", "bar", "heatmap"] = "effect",
                        metric: str = "EFFECT", best_by: Optional[str] = None, ascending: bool = False,
                        traits: Optional[list[str]] = None, scores: Optional[list[str]] = None,
                        style: str = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None,
                        title: Optional[str] = None, xlabel: Optional[str] = None,
                        ylabel: Optional[str] = None, out: Optional[Path] = None) -> "Figure":
    """Compare score effects or performance metrics across phenotypes.

    Parameters
    ----------
    data : Path
        Evaluation metrics table or DataFrame.
    kind : str
        Effect with confidence interval, bar chart or heatmap.
    metric : str
        Numeric result column to display.
    best_by : str, optional
        Rank by this metric and display one score per phenotype.
    ascending : bool
        Select smallest values when ranking, for example for P.
    traits : list of str, optional
        Phenotypes to display.
    scores : list of str, optional
        Score names to display.
    style : str
        GWASLab figure theme.
    style_overrides : dict, optional
        Dotted theme key overrides.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis title.
    ylabel : str, optional
        Vertical axis title.
    out : Path, optional
        Destination figure path.
    """
    from gwaslab_agent.viz.plots.prs import draw_prs_comparison
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    fig = draw_prs_comparison(_prs_plot_table(data, traits, scores), kind, metric, best_by, ascending, st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)
