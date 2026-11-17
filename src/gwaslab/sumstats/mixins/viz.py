"""VizMixin: ``viz`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from typing import TYPE_CHECKING
from gwaslab.common.registry import op
from typing import Optional
from typing import Dict
from typing import Any
from typing import List
from typing import Literal
from typing import Callable
from pathlib import Path
import pandas as pd
from gwaslab.sumstats.doc_helpers import suppress_display
from gwaslab.sumstats.viz_support import save_if_missing
from gwaslab.sumstats.viz_support import style_params
from gwaslab.sumstats.viz_support import viz_op_doc
from gwaslab.viz.components.panel import Panel

if TYPE_CHECKING:
    from matplotlib.figure import Figure


class VizMixin:
    """``viz`` ops; mixed into ``Sumstats``."""

    def _apply_viz_params(self, func: Callable[..., Any], kwargs: Dict[str, Any], key: Optional[str] = None, mode: Optional[str] = None) -> Dict[str, Any]:
        plot_key = key or func.__name__
        user_keys = set(kwargs.keys()) | set(self.viz_params.get(plot_key, mode).keys())
        params = self.viz_params.merge(plot_key, kwargs, mode=mode)
        return self.viz_params.filter(
            func,
            params,
            key=plot_key,
            mode=mode,
            log=self.log,
            verbose=kwargs.get("verbose", True),
            user_keys=user_keys,
        )

    def _fill_build(self, params: Dict[str, Any], build: Optional[str] = None) -> Dict[str, Any]:
        """Prefer call-time build= over viz-params, then object build.

        self.build is read only when neither the named argument nor params
        provide a value, so plot_mqq(build="19") does not warn when the
        object build is still unknown.
        """
        if build is not None:
            params["build"] = build
        elif params.get("build") is None:
            params["build"] = self.build
        return params

    @op(group="viz", input="sumstats", output="figure", needs=["EAF"])
    @viz_op_doc("plot_daf", replaced={"threshold": "daf_threshold"})
    @suppress_display
    def plot_daf(
        self,
        *,
        daf_threshold: float = 0.16,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Compare effect allele frequencies with reference allele frequencies (DAF plot).

Parameters
----------
daf_threshold : float
    Absolute allele-frequency difference above which a variant is marked as an outlier.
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
    EAF against RAF scatter and the allele-frequency distributions.
"""
        from gwaslab.viz.plots.compare_af import plotdaf

        params = style_params("viz.plot_daf", style_overrides, {"threshold": daf_threshold, "verbose": verbose},
                              renamed={"threshold": "daf_threshold"}, out=out)
        fig = plotdaf(self.data, log=self.log, **self._apply_viz_params(plotdaf, params, key="plot_daf"))
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_gwheatmap", replaced={"cis_windowsizekb": "cis_window_kb"})
    @suppress_display
    def plot_gwheatmap(
        self,
        *,
        cis_window_kb: int = 100,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Genome-wide heatmap of association positions against target-gene positions.

Parameters
----------
cis_window_kb : int
    Window around the target gene, in kb, within which an association counts as cis.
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
    The heatmap; Manhattan-style keywords go to ``mqq_kwargs`` in ``style_overrides``.
"""
        from gwaslab.viz.plots.phe_heatmap import _gwheatmap

        params = style_params("viz.plot_gwheatmap", style_overrides,
                              {"cis_windowsizekb": cis_window_kb, "verbose": verbose},
                              renamed={"cis_windowsizekb": "cis_window_kb"}, out=out)
        fig = _gwheatmap(self.data, log=self.log,
                         **self._apply_viz_params(_gwheatmap, params, key="plot_gwheatmap"))
        save_if_missing(fig, out)
        return fig

    def _mqq_figure(
        self,
        op_name: str,
        key: str,
        mode: str,
        style_overrides: Optional[Dict[str, Any]],
        values: Dict[str, Any],
        out: Optional[Path],
        renamed: Optional[Dict[str, str]] = None,
        registry_mode: Optional[str] = None,
    ) -> "Figure":
        """v4 ``_mqqplot`` call of ``plot_region`` (until it migrates in 8b.2)."""
        from gwaslab.viz.plots.mqq import _mqqplot

        params = style_params(op_name, style_overrides, {**values, "mode": mode}, renamed=renamed, out=out)
        params = self._fill_build(self._apply_viz_params(_mqqplot, params, key=key, mode=registry_mode),
                                  values.get("build"))
        params["mode"] = mode
        qc_performed = self.meta.get("gwaslab", {}).get("basic_check", {}).get("performed", False)
        fig = _mqqplot(self.data, log=self.log, qc_performed=bool(qc_performed), **params)
        save_if_missing(fig, out)
        return fig

    def _plot_build(self, build: Optional[str]) -> str:
        """Call-time build, else the object's build, else 19 (used for ``anno="GENENAME"``)."""
        if build is not None:
            return str(build)
        return self.build if self.build not in (None, "99") else "19"

    @staticmethod
    def _finish_figure(fig: "Figure", style: Any, out: Optional[Path]) -> "Figure":
        """Write ``fig`` to ``out`` with the resolved style's ``save.*`` keys."""
        if out is not None:
            from gwaslab.viz.layout.save import save_figure

            save_figure(fig, out, style)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    def plot_mqq(
        self,
        *,
        sig_level: float = 5e-8,
        suggestive_level: Optional[float] = None,
        anno: Optional[str] = None,
        window_kb: int = 500,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        stratified: bool = False,
        build: Optional[str] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Manhattan plot and QQ plot side by side, on one -log10(P) range.

Parameters
----------
sig_level : float
    Genome-wide significance level (P scale): threshold line and lead variants.
suggestive_level : float, optional
    Suggestive significance level (P scale), drawn as a second line.
anno : str, optional
    Column whose value labels each lead variant (e.g. ``rsID``); ``GENENAME`` labels it
    with the nearest gene.
window_kb : int
    Distance in kb that separates two loci when finding the lead variants to label.
highlight : list of str, optional
    Variant IDs (SNPID or rsID) whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
stratified : bool
    QQ panel: one curve per minor-allele-frequency bin (needs ``EAF``).
build : str, optional
    Genome build for ``anno="GENENAME"``; defaults to the build in meta.
style : str
    Theme (``gwaslab list styles``): ``academic`` or ``presentation``, or a theme YAML.
style_overrides : dict, optional
    Dotted style keys (``{"axes.ylim": [0, 50], "figure.width": "double"}``); see
    ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    Manhattan panel (a) and QQ panel (b).
"""
        from gwaslab.viz.plots.manhattan_qq import plot_mqq
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_mqq(self.data, sig_level=sig_level, suggestive_level=suggestive_level, anno=anno,
                       window_kb=window_kb, highlight=highlight, highlight_window_kb=highlight_window_kb,
                       stratified=stratified, build=self._plot_build(build) if anno == "GENENAME" else "19",
                       style=st, log=self.log, verbose=verbose)
        return self._finish_figure(fig, st, out)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    def plot_manhattan(
        self,
        *,
        sig_level: float = 5e-8,
        suggestive_level: Optional[float] = None,
        anno: Optional[str] = None,
        window_kb: int = 500,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        build: Optional[str] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Genome-wide Manhattan plot of -log10(P) (MLOG10P, or -log10 of P).

Parameters
----------
sig_level : float
    Genome-wide significance level (P scale): threshold line and lead variants.
suggestive_level : float, optional
    Suggestive significance level (P scale), drawn as a second line.
anno : str, optional
    Column whose value labels each lead variant (e.g. ``rsID``); ``GENENAME`` labels it
    with the nearest gene.
window_kb : int
    Distance in kb that separates two loci when finding the lead variants to label.
highlight : list of str, optional
    Variant IDs (SNPID or rsID) whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
build : str, optional
    Genome build for ``anno="GENENAME"``; defaults to the build in meta.
style : str
    Theme (``gwaslab list styles``): ``academic`` or ``presentation``, or a theme YAML.
style_overrides : dict, optional
    Dotted style keys (``{"axes.ylim": [0, 50], "scatter.size": 2}``); see
    ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The Manhattan plot.
"""
        from gwaslab.viz.plots.manhattan import plot_manhattan
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_manhattan(self.data, sig_level=sig_level, suggestive_level=suggestive_level, anno=anno,
                             window_kb=window_kb, highlight=highlight, highlight_window_kb=highlight_window_kb,
                             build=self._plot_build(build) if anno == "GENENAME" else "19",
                             style=st, log=self.log, verbose=verbose)
        return self._finish_figure(fig, st, out)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    def plot_snp_density(
        self,
        *,
        window_kb: int = 100,
        sig_level: Optional[float] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Brisbane plot: number of variants within a window of each variant, along the genome.

Parameters
----------
window_kb : int
    Window on each side of a variant, in kb, in which variants are counted (an existing
    ``DENSITY`` column from ``ops.get_density`` is used as is).
sig_level : float, optional
    Count and draw only variants with P below this level; all variants when omitted
    (e.g. a table of lead variants).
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
    The density plot.
"""
        from gwaslab.viz.plots.snp_density import plot_snp_density
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_snp_density(self.data, window_kb=window_kb, sig_level=sig_level, style=st, log=self.log,
                               verbose=verbose)
        return self._finish_figure(fig, st, out)

    @op(group="viz", input="sumstats", output="figure")
    def plot_qq(
        self,
        *,
        stratified: bool = False,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Quantile-quantile plot of the association P values with lambda GC.

Parameters
----------
stratified : bool
    Draw one curve per minor-allele-frequency bin (needs ``EAF``).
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
    The QQ plot.
"""
        from gwaslab.viz.plots.qqplot import plot_qq
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_qq(self.data, stratified=stratified, style=st, log=self.log, verbose=verbose)
        return self._finish_figure(fig, st, out)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_region", "r", replaced={"windowsizekb": "window_kb"}, fixed=("mode",))
    @suppress_display
    def plot_region(
        self,
        *,
        region: str,
        build: Optional[str] = None,
        vcf_path: Optional[Path] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Regional association plot with optional LD, recombination and gene tracks.

Parameters
----------
region : str
    Genomic region, ``CHR:START-END`` (also ``CHR:POS:FLANK`` or ``VARIANT_ID:FLANK``).
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
vcf_path : Path, optional
    Reference-panel VCF used to colour variants by LD with the lead variant.
sig_level : float
    Genome-wide significance threshold on the P scale.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
window_kb : int
    Window, in kb, used to define independent lead variants for annotation.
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
    The regional plot.
"""
        values = {"region": region, "build": build, "vcf_path": None if vcf_path is None else str(vcf_path),
                  "sig_level": sig_level, "anno": anno, "windowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_region", "plot_region", "r", style_overrides, values, out,
                                renamed={"windowsizekb": "window_kb"}, registry_mode="r")

    @op(group="viz", input="sumstats", output="figure", needs=["BETA", "EAF"])
    @viz_op_doc("plot_trumpet", replaced={"highlight_windowkb": "highlight_window_kb"})
    @suppress_display
    def plot_trumpet(
        self,
        *,
        mode: Literal["q", "b"] = "q",
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        ncase: Optional[int] = None,
        ncontrol: Optional[int] = None,
        prevalence: Optional[float] = None,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Trumpet plot: effect size against allele frequency with power curves.

Parameters
----------
mode : {"q", "b"}
    Quantitative (``q``) or binary (``b``) trait.
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Significance threshold on the P scale for plotted variants and power curves.
ncase : int, optional
    Number of cases (binary traits).
ncontrol : int, optional
    Number of controls (binary traits).
prevalence : float, optional
    Disease prevalence (binary traits); estimated from ``ncase`` and ``ncontrol`` if not
    given.
anno : str, optional
    Label variants: a column name for the label text, or ``GENENAME`` for the nearest
    gene.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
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
    The trumpet plot.
"""
        from gwaslab.viz.plots.trumpet import _plot_trumpet

        values = {"mode": mode, "build": build, "sig_level": sig_level, "ncase": ncase, "ncontrol": ncontrol,
                  "prevalence": prevalence, "anno": anno, "highlight": highlight,
                  "highlight_windowkb": highlight_window_kb, "verbose": verbose}
        params = style_params("viz.plot_trumpet", style_overrides, values,
                              renamed={"highlight_windowkb": "highlight_window_kb"}, out=out)
        params = self._fill_build(self._apply_viz_params(_plot_trumpet, params, key="plot_trumpet", mode=mode), build)
        fig = _plot_trumpet(self.data, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_phenogram", replaced={"windowsizekb": "window_kb", "anno_sig_level": "sig_level"})
    @suppress_display
    def plot_phenogram(
        self,
        *,
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        anno: Optional[str] = None,
        cytoband_path: Optional[Path] = None,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Karyotype-style phenogram of lead variants on cytobands.

Parameters
----------
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Significance threshold on the P scale for lead variants.
window_kb : int
    Window, in kb, used to define independent lead variants.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
cytoband_path : Path, optional
    Cytoband table; defaults to the bundled table for ``build``.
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
    The phenogram.
"""
        from gwaslab.viz.plots.phenogram import _plot_phenogram

        values = {"build": build, "anno_sig_level": sig_level, "windowsizekb": window_kb, "anno": anno,
                  "cytoband_path": None if cytoband_path is None else str(cytoband_path), "verbose": verbose}
        params = style_params("viz.plot_phenogram", style_overrides, values,
                              renamed={"windowsizekb": "window_kb", "anno_sig_level": "sig_level"}, out=out)
        params = self._fill_build(self._apply_viz_params(_plot_phenogram, params, key="plot_phenogram"), build)
        fig = _plot_phenogram(self.data, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS", "EA", "NEA"])
    @viz_op_doc("plot_ld_block")
    @suppress_display
    def plot_ld_block(
        self,
        *,
        region: str,
        vcf_path: Path,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """LD heatmap (rotated triangle) of the variants in a region.

Parameters
----------
region : str
    Genomic region, ``CHR:START-END``.
vcf_path : Path
    Reference-panel VCF from which LD is computed.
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
    The LD block plot.
"""
        from gwaslab.qc.normalize_args import _normalize_region
        from gwaslab.viz.plots.ld_block import plot_ld_block as _plot_ld_block

        region_tuple = _normalize_region(region, log=self.log, verbose=False)
        values = {"region": region_tuple, "vcf_path": str(vcf_path), "verbose": verbose}
        params = style_params("viz.plot_ld_block", style_overrides, values, out=out)
        params = self._apply_viz_params(_plot_ld_block, params, key="plot_ld_block")
        params["sumstats"] = self.data
        fig = _plot_ld_block(log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    def Panel(self, panel_type: str, **kwargs: Any) -> Panel:
        """Create a Panel object with this Sumstats object's data.

        Works like the Panel class constructor, but automatically passes self.data
        to the sumstats parameter for panel types that require it (e.g., "region", "ld_block").

Parameters
----------
panel_type : str
    Type of panel ("track", "arc", "ld_block", "region")
    **kwargs
    Panel-specific parameters
Returns
-------
        Panel
            Panel object that can be used with plot_panels

Examples
--------
        >>> mysumstats = gl.Sumstats("data.txt.gz")
        >>> panel1 = mysumstats.Panel("region", region=(1, 1000000, 2000000), vcf_path="ld.vcf.gz")
        >>> panel2 = mysumstats.Panel("track", track_path="genes.gtf", region=(1, 1000000, 2000000))
        >>> gl.plot_panels([panel1, panel2])
"""
        # Automatically pass self.data to sumstats for panel types that need it
        if panel_type in ["region", "ld_block"]:
            kwargs["insumstats"] = self.data
        for key in ("pipcs_raw", "sumstats", "insumstats"):  # plots take DataFrames, never Sumstats
            if isinstance(kwargs.get(key), type(self)):
                kwargs[key] = kwargs[key].data
        return Panel(panel_type, **kwargs)

    @op(group="viz", input="sumstats", output="figure", needs=["BETA", "SE"])
    @viz_op_doc("plot_effect")
    @suppress_display
    def plot_effect(
        self,
        *,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Forest-style plot of variant effect sizes, with optional EAF and SNPR2 panels.

Parameters
----------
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
    The effect-size plot.
"""
        from gwaslab.viz.plots.effect import _plot_effect

        params = style_params("viz.plot_effect", style_overrides, {"verbose": verbose}, out=out)
        fig = _plot_effect(self.data, log=self.log, **self._apply_viz_params(_plot_effect, params, key="plot_effect"))
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="files")
    def report(
        self,
        *,
        out: Path,
        basic_check_kwargs: Optional[Dict[str, Any]] = None,
        harmonize_kwargs: Optional[Dict[str, Any]] = None,
        get_lead_kwargs: Optional[Dict[str, Any]] = None,
        mqq_plot_kwargs: Optional[Dict[str, Any]] = None,
        regional_plot_kwargs: Optional[Dict[str, Any]] = None,
        output_kwargs: Optional[Dict[str, Any]] = None,
        report_title: str = "GWAS Quality Control Report",
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Run basic QC, lead extraction and plots, and write an HTML (or PDF) QC report.

Parameters
----------
out : Path
    Report file (``.html``, or ``.pdf`` when ``weasyprint`` is installed). Plots go to
    ``<stem>_plots/`` next to it.
basic_check_kwargs : dict, optional
    Keyword arguments for ``basic_check``.
harmonize_kwargs : dict, optional
    Keyword arguments for ``harmonize``; harmonization runs only when given.
get_lead_kwargs : dict, optional
    Keyword arguments for ``get_lead``.
mqq_plot_kwargs : dict, optional
    Parameters of ``plot_mqq`` (``sig_level``, ``anno``, ``style``, ``style_overrides``
    with dotted style keys, ...).
regional_plot_kwargs : dict, optional
    Keyword arguments for ``plot_region`` (one plot per lead variant); keys that are not
    op parameters go to its ``style_overrides``.
output_kwargs : dict, optional
    Keyword arguments for ``to_format`` (must include ``path``); the sumstats are written
    only when given.
report_title : str
    Title of the report.
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    ``report`` (the written report), ``plots`` (plot directory) and, when written,
    ``regional_plot_errors`` and ``sumstats``.
"""
        from gwaslab.sumstats.report import generate_qc_report

        return generate_qc_report(
            self,
            output_path=out,
            basic_check_kwargs=basic_check_kwargs,
            harmonize_kwargs=harmonize_kwargs,
            get_lead_kwargs=get_lead_kwargs,
            mqq_plot_kwargs=mqq_plot_kwargs,
            regional_plot_kwargs=regional_plot_kwargs,
            output_kwargs=output_kwargs,
            report_title=report_title,
            verbose=verbose,
        )

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_associations")
    @suppress_display
    def plot_associations(
        self,
        *,
        associations: Path,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Heatmap of GWAS Catalog associations of the lead variants across traits.

Parameters
----------
associations : Path
    Tab-separated association table (GCV2 columns) written from ``get_associations``.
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
    The association heatmap.
"""
        from gwaslab.viz.plots.associations import _plot_associations

        table = pd.read_csv(associations, sep="\t")
        params = style_params("viz.plot_associations", style_overrides, {"verbose": verbose}, out=out)
        fig = _plot_associations(table, log=self.log,
                                 **self._apply_viz_params(_plot_associations, params, key="plot_associations"))
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_sankey")
    @suppress_display
    def plot_sankey(
        self,
        *,
        columns: List[str],
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Sankey diagram of variant flows across ordered categorical stages.

Parameters
----------
columns : list of str
    Ordered stages: presets ``MAF``, ``P``, ``BETA``, ``STATUS`` or categorical column
    names.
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
    The Sankey diagram.
"""
        from gwaslab.viz.plots.sankey import plot_sankey as _plot_sankey

        params = style_params("viz.plot_sankey", style_overrides, {"columns": list(columns), "verbose": verbose},
                              out=out)
        params = self._apply_viz_params(_plot_sankey, params, key="plot_sankey")
        params["columns"] = list(columns)
        fig = _plot_sankey(self.data, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_pipcs")
    @suppress_display
    def plot_pipcs(
        self,
        *,
        pipcs: Path,
        region: Optional[str] = None,
        locus: Optional[str] = None,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Regional plot of fine-mapping PIPs coloured by credible set.

Parameters
----------
pipcs : Path
    Tab-separated PIP and credible-set table (``CHR``, ``POS``, ``PIP``,
    ``CREDIBLE_SET_INDEX``, optionally ``LOCUS``) written from ``read_pipcs``.
region : str, optional
    Genomic region, ``CHR:START-END``.
locus : str, optional
    Value of the ``LOCUS`` column to plot; its span is the region when ``region`` is not
    given.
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
    The credible-set plot.
"""
        from gwaslab.qc.normalize_args import _normalize_region
        from gwaslab.viz.plots.credible_sets import _plot_cs

        table = pd.read_csv(pipcs, sep="\t")
        region_tuple = None if region is None else _normalize_region(region, log=self.log, verbose=False)
        params = style_params("viz.plot_pipcs", style_overrides, {"verbose": verbose}, out=out)
        params = self._apply_viz_params(_plot_cs, params, key="plot_pipcs")
        fig = _plot_cs(table, region=region_tuple, locus=locus, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="table")
    def view_sumstats(self, *, expr: Optional[str] = None, out: Optional[Path] = None) -> pd.DataFrame:
        """Return the sumstats table, optionally filtered by a query expression.

Parameters
----------
expr : str, optional
    ``pandas.DataFrame.query`` expression, for example ``"P < 5e-8"``.
out : Path, optional
    Write the table to this file (``.parquet``, otherwise tab-separated; ``.gz`` compresses).

Returns
-------
pandas.DataFrame
    The rows matching ``expr`` (all rows when ``expr`` is not given).
"""
        from gwaslab.viz.report.view_sumstats import _view_sumstats

        table = _view_sumstats(self.data, expr=expr)
        if out is not None:
            if str(out).endswith(".parquet"):
                table.to_parquet(out, index=False)
            else:
                table.to_csv(out, sep="\t", index=False)
        return table
