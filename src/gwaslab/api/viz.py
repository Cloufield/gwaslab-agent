"""L4 api: plots drawn from files or parameters, without a loaded Sumstats object."""

from __future__ import annotations

from typing import Any, Callable, Optional, Sequence

from gwaslab.common.registry import op
from gwaslab.viz.components.doc import build_gl_viz_docstring
from gwaslab.viz.plots.compare_effect import compare_effect as _compare_effect_impl
from gwaslab.viz.plots.forest import plot_forest as _plot_forest_impl
from gwaslab.viz.plots.miami import plot_miami2 as _plot_miami2_impl
from gwaslab.viz.plots.trumpet import plot_power as _plot_power_impl
from gwaslab.viz.plots.trumpet import plot_power_x as _plot_power_x_impl

_VIZ_PARAMS: list[Any] = []


def _viz_params() -> Any:
    """The shared ``VizParamsManager`` for ``gl.*`` plot functions, loaded on first use."""
    if not _VIZ_PARAMS:
        from gwaslab.viz.components.params import VizParamsManager, load_viz_config

        manager = VizParamsManager()
        load_viz_config(manager)
        _VIZ_PARAMS.append(manager)
    return _VIZ_PARAMS[0]


def _resolve(impl: Callable[..., Any], key: str, kwargs: dict[str, Any], mode: Optional[str] = None) -> dict[str, Any]:
    from gwaslab.common.log import Log

    manager = _viz_params()
    params = manager.merge(key, kwargs, mode=mode) if mode is not None else manager.merge(key, kwargs)
    if mode is not None:
        return manager.filter(impl, params, key=key, mode=mode, log=Log(), verbose=params.get("verbose", True))
    return manager.filter(impl, params, key=key, log=Log(), verbose=params.get("verbose", True))


def _viz_doc(
    key: str,
    impl: Callable[..., Any],
    summary: str,
    positional: Sequence[tuple[str, str, str]] = (),
) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Set the registry-aligned NumPy docstring of a plot op (style keys from the viz registry)."""

    def deco(fn: Callable[..., Any]) -> Callable[..., Any]:
        fn.__doc__ = build_gl_viz_docstring(key, impl, None, summary=summary, positional_params=positional or None)
        return fn

    return deco


@op(group="viz", input="none", output="figure", params_from=_compare_effect_impl)
@_viz_doc("compare_effect", _compare_effect_impl, "Compare effect sizes between two GWAS summary-statistics files.", (
    ("path1", "str", "Path to the first summary-statistics file."),
    ("path2", "str", "Path to the second summary-statistics file."),
))
def compare_effect(path1: str, path2: str, **kwargs: Any) -> Any:
    from gwaslab.viz.plots.compare_effect import compare_effect as _compare_effect

    return _compare_effect(path1, path2, **_resolve(_compare_effect, "compare_effect", kwargs))


@op(group="viz", input="none", output="figure", params_from=_plot_forest_impl)
@_viz_doc("plot_forest", _plot_forest_impl, "Forest plot for meta-analysis study effects.", (
    ("data", "str or pandas.DataFrame", "Study-level effect summary table, or the path of a whitespace-delimited file."),
))
def plot_forest(data: Any, **kwargs: Any) -> Any:
    from gwaslab.viz.plots.forest import plot_forest as _plot_forest

    return _plot_forest(data, **_resolve(_plot_forest, "plot_forest", kwargs))


@op(group="viz", input="none", output="figure", params_from=_plot_miami2_impl)
@_viz_doc("plot_miami2", _plot_miami2_impl, "Mirrored Manhattan plot comparing two traits or studies.", (
    ("path1", "str, optional", "Path to the first summary-statistics file."),
    ("path2", "str, optional", "Path to the second summary-statistics file."),
    ("merged_sumstats", "pandas.DataFrame or Sumstats, optional", "Pre-merged sumstats instead of two files (Python only)."),
))
def plot_miami2(path1: Optional[str] = None, path2: Optional[str] = None, merged_sumstats: Any = None, **kwargs: Any) -> Any:
    from gwaslab.viz.plots.miami import plot_miami2 as _plot_miami2

    return _plot_miami2(path1=path1, path2=path2, merged_sumstats=merged_sumstats,
                        **_resolve(_plot_miami2, "plot_miami2", kwargs))


@op(group="viz", input="none", output="figure", params_from=_plot_power_impl)
@_viz_doc("plot_power", _plot_power_impl, "Theoretical GWAS power curves (mode='q' quantitative or 'b' binary).")
def plot_power(**kwargs: Any) -> Any:
    from gwaslab.viz.plots.trumpet import plot_power as _plot_power

    mode = "b" if kwargs.get("mode") == "b" else "q"
    return _plot_power(**_resolve(_plot_power, "plot_power", kwargs, mode=mode))


@op(group="viz", input="none", output="figure", params_from=_plot_power_x_impl)
@_viz_doc("plot_power_x", _plot_power_x_impl, "Extended power curves with custom MAF/beta grids.")
def plot_power_x(**kwargs: Any) -> Any:
    from gwaslab.viz.plots.trumpet import plot_power_x as _plot_power_x

    return _plot_power_x(**_resolve(_plot_power_x, "plot_power_x", kwargs))
