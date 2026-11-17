"""L4 api: plots drawn from files or parameters, without a loaded Sumstats object."""

from __future__ import annotations

import functools
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Union

import pandas as pd

from gwaslab.common.registry import op

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def _finish(fig: "Figure", out: Optional[Path], style: Any) -> "Figure":
    """Write ``out`` with the theme's save settings and return the figure."""
    if out is not None:
        from gwaslab.viz.layout.save import save_figure

        save_figure(fig, out, style)
    return fig


def _read_table(data: Any, log: Any, verbose: bool) -> pd.DataFrame:
    if isinstance(data, pd.DataFrame):
        return data
    log.write(f" -Loading data from file: {data}", verbose=verbose)
    return pd.read_csv(data, sep=r"\s+")


@op(group="viz", input="none", output="figure")
def plot_forest(
    data: Path,
    *,
    study_col: str,
    beta_col: str = "beta",
    se_col: str = "se",
    group_col: Optional[str] = None,
    meta: bool = True,
    ratio: bool = True,
    style: str = "academic",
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
style : str
    Theme (``gwaslab list styles``).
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
    from gwaslab.common.log import Log
    from gwaslab.viz.plots.forest import plot_forest as _plot_forest
    from gwaslab.viz.themes import resolve_style

    log = Log()
    st = resolve_style(style, style_overrides)
    table = _read_table(data, log, verbose)
    fig = _plot_forest(table, study_col=study_col, beta_col=beta_col, se_col=se_col, group_col=group_col,
                       meta=meta, ratio=ratio, style=st)
    return _finish(fig, out, st)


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


@op(group="viz", input="none", output="figure")
def plot_power(
    *,
    trait: Literal["quantitative", "binary"] = "quantitative",
    power: Optional[List[float]] = None,
    sig_level: Optional[List[float]] = None,
    n_samples: Optional[List[int]] = None,
    n_case: Optional[List[int]] = None,
    n_control: Optional[List[int]] = None,
    prevalence: Optional[List[float]] = None,
    style: str = "academic",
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
style : str
    Theme (``gwaslab list styles``).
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
    from gwaslab.viz.plots.power import plot_power as _plot_power
    from gwaslab.viz.themes import resolve_style

    binary = trait == "binary"
    st = resolve_style(style, style_overrides)
    values = _power_values(binary, power=power, sig_level=sig_level, n=n_samples, n_case=n_case,
                           n_control=n_control, prevalence=prevalence)
    return _finish(_plot_power(binary=binary, values=values, style=st), out, st)


@op(group="viz", input="none", output="figure")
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
    style: str = "academic",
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
style : str
    Theme (``gwaslab list styles``).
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
    from gwaslab.common.errors import UsageError
    from gwaslab.viz.plots.power import plot_power_x as _plot_power_x
    from gwaslab.viz.themes import resolve_style

    binary = trait == "binary"
    x = {"n_samples": "n", "effect": "beta"}.get(x, x) if x is not None else ("n_case" if binary else "n")
    if x_range is not None and len(x_range) != 2:
        raise UsageError(f"x_range must be [low, high]; got {x_range!r}")
    st = resolve_style(style, style_overrides)
    values = _power_values(binary, maf=maf, beta=effect, sig_level=sig_level, n=n_samples, n_case=n_case,
                           n_control=n_control, prevalence=prevalence)
    fig = _plot_power_x(binary=binary, x=x, values=values,
                        power_lines=power_lines if power_lines is not None else [0.8],
                        x_range=tuple(x_range) if x_range is not None else None, style=st)
    return _finish(fig, out, st)


@op(group="viz", input="none", output="figure")
def plot_rg(
    data: Path,
    *,
    sig_level: float = 0.05,
    correction: Literal["fdr", "bonferroni", "none"] = "fdr",
    show_rg: bool = False,
    order: Optional[List[str]] = None,
    style: str = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    out: Optional[Path] = None,
    verbose: bool = True,
) -> "Figure":
    """Genetic correlation heatmap from LDSC rg results.

Colour is rg on the diverging scale; a cell is full size when significant after
``correction`` and shrinks with -log10(P) otherwise. Stars mark P < ``sig_level`` raw
(``*``), after FDR (``**``) and after Bonferroni (``***``) correction.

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
show_rg : bool
    Write the rg value in each cell instead of the stars.
order : list of str, optional
    Trait order of both axes (traits not listed are left out); rows are the ``p1``
    traits and columns the ``p2`` traits, in first-seen order otherwise.
style : str
    Theme (``gwaslab list styles``).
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
    from gwaslab.common.log import Log
    from gwaslab.viz.plots.rg_heatmap import plot_rg as _plot_rg
    from gwaslab.viz.themes import resolve_style

    log = Log()
    st = resolve_style(style, style_overrides)
    if not isinstance(data, pd.DataFrame) and str(data).endswith(".log"):
        from gwaslab.io.formats.ldsc_results import read_ldsc

        table = read_ldsc([str(data)], mode="rg")
    else:
        table = _read_table(data, log, verbose)
    fig = _plot_rg(table, sig_level=sig_level, correction=correction, show_rg=show_rg, order=order, style=st)
    return _finish(fig, out, st)


def plot_sankey(
    data: Any,
    columns: List[str],
    *,
    weight: Optional[str] = None,
    color_by: Literal["first", "source", "target"] = "first",
    style: str = "academic",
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
style : str
    Theme (``gwaslab list styles``).
style_overrides : dict, optional
    Dotted style keys; see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).

Returns
-------
matplotlib.figure.Figure
    The Sankey diagram.
"""
    from gwaslab.viz.plots.sankey import plot_sankey as _plot_sankey
    from gwaslab.viz.themes import resolve_style

    if hasattr(data, "plot_sankey") and hasattr(data, "data"):
        return data.plot_sankey(columns=list(columns), weight=weight, color_by=color_by, style=style,
                                style_overrides=style_overrides, out=out)
    st = resolve_style(style, style_overrides)
    fig = _plot_sankey(data, columns=list(columns), weight=weight, color_by=color_by, style=st)
    return _finish(fig, out, st)


def _with_new_log(fn: Callable[..., Any]) -> Callable[..., Any]:
    """Python helper behind ``gl.plot_ld_block`` (not an op): the L3 plot function takes a
    required ``log``; this entry point creates one per call."""

    @functools.wraps(fn)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        from gwaslab.common.log import Log

        kwargs.setdefault("log", Log())
        return fn(*args, **kwargs)

    return wrapper


def _plot_ld_block_impl() -> Callable[..., Any]:
    from gwaslab.viz.plots.ld_block import plot_ld_block

    return plot_ld_block


plot_ld_block_with_log = _with_new_log(_plot_ld_block_impl())
