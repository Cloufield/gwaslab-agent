"""L4 api: plots drawn from files or parameters, without a loaded Sumstats object."""

from __future__ import annotations

import functools
from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, Literal, Optional

import pandas as pd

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
    """Python helper behind ``gl.plot_ld_block`` / ``gl.plot_sankey`` (not ops): the L3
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


def _plot_ld_block_impl() -> Callable[..., Any]:
    from gwaslab.viz.plots.ld_block import plot_ld_block

    return plot_ld_block


def _plot_sankey_impl() -> Callable[..., Any]:
    from gwaslab.viz.plots.sankey import plot_sankey

    return plot_sankey


plot_ld_block_with_log = _with_new_log(_plot_ld_block_impl())
plot_sankey_with_log = _with_new_log(_plot_sankey_impl())
