"""MultiVizMixin: ``viz`` ops of ``SumstatsMulti`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional

import pandas as pd

from gwaslab.common.registry import op
from gwaslab.sumstats.viz_support import save_if_missing, style_params, viz_op_doc
from gwaslab.sumstats.doc_helpers import suppress_display

if TYPE_CHECKING:
    from matplotlib.figure import Figure


class MultiVizMixin:
    """``viz`` ops; mixed into ``SumstatsMulti``."""

    def _viz_manager(self) -> Any:
        manager = getattr(self, "viz_params", None)
        if manager is None:
            from gwaslab.viz.components.params import VizParamsManager, load_viz_config

            manager = VizParamsManager()
            load_viz_config(manager)
            self.viz_params = manager
        return manager

    def _apply_viz_params(self, func: Callable[..., Any], kwargs: Dict[str, Any], key: Optional[str] = None,
                          mode: Optional[str] = None) -> Dict[str, Any]:
        manager = self._viz_manager()
        plot_key = key or func.__name__
        user_keys = set(kwargs.keys()) | set(manager.get(plot_key, mode).keys())
        params = manager.merge(plot_key, kwargs, mode=mode)
        return manager.filter(func, params, key=plot_key, mode=mode, log=self.log,
                              verbose=kwargs.get("verbose", True), user_keys=user_keys)

    def _plot_build(self, build: Optional[str]) -> str:
        if build is not None:
            return build
        return self.build if self.build != "99" else "19"

    # ------------------------------------------------------------------ pairwise
    @op(group="viz", input="multi", n_inputs=2, output="figure", needs=["CHR", "POS"])
    def plot_miami(
        self,
        *,
        sig_level: float = 5e-8,
        suggestive_level: Optional[float] = None,
        anno: Optional[str] = None,
        window_kb: int = 500,
        highlight_by_study: Optional[Dict[str, List[str]]] = None,
        highlight_window_kb: int = 500,
        build: Optional[str] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Miami plot: mirrored Manhattan plots of the two studies (study 1 up, study 2 down).

Parameters
----------
sig_level : float
    Genome-wide significance level (P scale): threshold lines and lead variants.
suggestive_level : float, optional
    Suggestive significance level (P scale), drawn as a second line.
anno : str, optional
    Column whose value labels each lead variant in both panels (e.g. ``rsID``);
    ``GENENAME`` labels it with the nearest gene.
window_kb : int
    Distance in kb that separates two loci when finding the lead variants to label.
highlight_by_study : dict of str to list of str, optional
    Study name -> variant IDs (SNPID or rsID) whose loci are highlighted in that study's
    panel.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
build : str, optional
    Genome build for ``anno="GENENAME"``; the studies' build when omitted.
style : str
    Theme (``gwaslab list styles``); one theme for both panels.
style_overrides : dict, optional
    Dotted style keys (``{"axes.ylim": [0, 30]}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The Miami plot.
"""
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.miami import plot_miami
        from gwaslab.viz.themes import resolve_style

        self._require_n(2, "viz.plot_miami")
        st = resolve_style(style, style_overrides)
        fig = plot_miami([s.data for s in self.studies], names=list(self.names), sig_level=sig_level,
                         suggestive_level=suggestive_level, anno=anno, window_kb=window_kb,
                         highlight_by_study=highlight_by_study, highlight_window_kb=highlight_window_kb,
                         build=self._plot_build(build), style=st, log=self.log, verbose=verbose)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="multi", n_inputs=2, output="figure")
    def plot_compare_af(
        self,
        *,
        daf_threshold: float = 0.16,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Scatter plot of the effect allele frequencies of the two studies (EAF_2 against EAF_1).

Parameters
----------
daf_threshold : float
    Absolute allele-frequency difference above which a variant is marked as an outlier.
style : str
    Theme (``gwaslab list styles``).
style_overrides : dict, optional
    Dotted style keys (``{"scatter.size": 2}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    EAF scatter and the two frequency distributions.
"""
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.compare_af import plot_af_comparison
        from gwaslab.viz.themes import resolve_style

        self._require_n(2, "viz.plot_compare_af")
        missing = [c for c in ("EAF_1", "EAF_2") if c not in self.data.columns]
        if missing:
            from gwaslab.common.errors import InputError

            raise InputError(f"viz.plot_compare_af needs column(s) {', '.join(missing)} (EAF in both studies)")
        st = resolve_style(style, style_overrides)
        fig = plot_af_comparison(self.data, x="EAF_1", y="EAF_2", threshold=daf_threshold,
                                 xlabel=f"Effect allele frequency in {self.names[0]}",
                                 ylabel=f"Effect allele frequency in {self.names[1]}", style=st)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="multi", n_inputs=2, output="figure")
    def plot_compare_effect(
        self,
        *,
        sig_level: float = 5e-8,
        variant_ids: Optional[List[str]] = None,
        window_kb: int = 500,
        het_test: Literal["none", "q", "fdr", "bonferroni"] = "none",
        het_level: float = 0.05,
        wc_correction: bool = False,
        anno: Optional[str] = None,
        build: Optional[str] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Compare the effect sizes of the lead variants of the two studies.

Lead variants are extracted from each component study (``sig_level``, ``window_kb``);
their effects in both studies are aligned to the effect allele of study 1 and plotted
against each other with SE bars, a regression line and, optionally, a per-variant
heterogeneity test. A lead missing from one study is left out of the scatter and of the
multiple-testing correction. The merged table is
``gwaslab.viz.prepare.compare.compare_effect_table``.

Parameters
----------
sig_level : float
    Significance threshold on the P scale for lead variants and the colour categories.
variant_ids : list of str, optional
    Compare these SNPIDs instead of the leads.
window_kb : int
    Lead clumping window in kb.
het_test : {"none", "q", "fdr", "bonferroni"}
    Cochran's Q heterogeneity test per variant: raw P (``q``), Benjamini-Hochberg FDR or
    Bonferroni; heterogeneous variants get a marker edge.
het_level : float
    Level for the (corrected) heterogeneity P.
wc_correction : bool
    Correct significant effects for the winner's curse before comparing.
anno : str, optional
    Column of the component studies with label text (e.g. ``rsID``); heterogeneous
    variants are labelled (the largest differences without a het test).
build : str, optional
    Genome build; the studies' build when omitted (``19`` if unknown).
style : str
    Theme (``gwaslab list styles``).
style_overrides : dict, optional
    Dotted style keys (``{"regression.color": "#000000"}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    Effect-size scatter of the variants significant in either study.
"""
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.compare_effect import plot_compare_effect as _plot_compare_effect
        from gwaslab.viz.prepare.compare import compare_effect_table
        from gwaslab.viz.themes import resolve_style

        self._require_n(2, "viz.plot_compare_effect")
        st = resolve_style(style, style_overrides)
        d1, d2 = self.studies[0].data, self.studies[1].data
        table = compare_effect_table(d1, d2, sig_level=sig_level, variants=variant_ids, window_kb=window_kb,
                                     build=self._plot_build(build), het_test=het_test,
                                     wc_correction=wc_correction, log=self.log, verbose=verbose)
        if anno is not None and anno not in table.columns:
            labels = pd.concat([d.loc[:, ["SNPID", anno]] for d in (d1, d2) if anno in d.columns])
            table = table.merge(labels.drop_duplicates("SNPID").astype({"SNPID": str}), on="SNPID", how="left")
        fig = _plot_compare_effect(table, names=self.names[:2], sig_level=sig_level, het_test=het_test,
                                   het_level=het_level, anno=anno, style=st)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    # ------------------------------------------------------------------ N-way
    @op(group="viz", input="multi", n_inputs=">=2", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_stacked_mqq", "r", fixed=("objects", "mode", "titles"))
    @suppress_display
    def plot_stacked(
        self,
        *,
        region: Optional[str] = None,
        vcfs: Optional[List[str]] = None,
        pipcs: Optional[Path] = None,
        build: Optional[str] = None,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Stack one Manhattan (or regional) panel per study, optionally with a fine-mapping PIP panel.

Parameters
----------
region : str, optional
    ``CHR:START-END``; regional panels of this region when given, genome-wide Manhattan
    panels otherwise.
vcfs : list of str, optional
    LD reference VCF for the regional panels, one for all panels or one per panel.
pipcs : Path, optional
    PIP and credible-set table (e.g. from :meth:`run_mesusie`) drawn as an extra panel.
build : str, optional
    Genome build; the studies' build when omitted.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The stacked panels, titled with the study names.
"""
        from gwaslab.analysis.outputs import read_table
        from gwaslab.viz.plots.stacked_regional import plot_stacked_mqq

        mode = "r" if region is not None else "m"
        objects: List[pd.DataFrame] = []
        for i in range(self.n):
            cols = ["SNPID", "CHR", "POS", "EA", "NEA"] + [c for c in (f"P_{i + 1}", f"MLOG10P_{i + 1}")
                                                            if c in self.data.columns]
            objects.append(self.data[cols].rename(columns={f"P_{i + 1}": "P", f"MLOG10P_{i + 1}": "MLOG10P"}))
        titles = list(self.names)
        if pipcs is not None:
            objects.append(read_table(pipcs))
            titles.append("PIP")
        values: Dict[str, Any] = {"region": region, "vcfs": vcfs if vcfs is not None else [None],
                                  "build": self._plot_build(build), "verbose": verbose}
        params = style_params("viz.plot_stacked", style_overrides, values, out=out)
        params.setdefault("titles", titles)
        params["mode"] = mode
        resolved = self._apply_viz_params(plot_stacked_mqq, params, key="plot_stacked_mqq", mode=mode)
        # plot_stacked_mqq reads keys ending in a panel number as per-panel keys, so the
        # plot_mqq default ``ytick3`` would reach panel 3 as ``ytick``.
        if "ytick3" not in (style_overrides or {}):
            resolved.pop("ytick3", None)
        fig = plot_stacked_mqq(objects, log=self.log, **resolved)
        if isinstance(fig, tuple):
            fig = fig[0]
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="multi", n_inputs=">=2", output="figure", needs=["SNPID"])
    def plot_effect_multi(
        self,
        *,
        variant_ids: Optional[List[str]] = None,
        label: Optional[str] = None,
        side_panels: bool = True,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Effect sizes (95% CI) of selected variants in every study, coloured by study.

Parameters
----------
variant_ids : list of str, optional
    Variants to plot (SNPID or rsID); every variant of the wide table when omitted (at
    most 100).
label : str, optional
    Column with the variant names on the y axis; ``SNPID`` by default.
side_panels : bool
    Add EAF and SNPR2 bar panels when those columns exist.
style : str
    Theme (``gwaslab list styles``).
style_overrides : dict, optional
    Dotted style keys (``{"palette": [...]}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The effect-size plot (one colour per study).
"""
        from gwaslab.ops.merge import select_variants, to_long
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.effect import plot_effect as _plot_effect
        from gwaslab.viz.themes import resolve_style

        long = to_long(self.data, names=self.names)
        if variant_ids is not None:
            long = select_variants(long, variant_ids)
        st = resolve_style(style, style_overrides)
        fig = _plot_effect(long, label=label or "SNPID", hue="STUDY", side_panels=side_panels, style=st)
        if out is not None:
            save_figure(fig, out, st)
        return fig
