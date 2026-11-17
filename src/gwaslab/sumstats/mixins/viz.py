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

if TYPE_CHECKING:
    pass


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
        """Shared body of the Manhattan/QQ/regional/density ops (one ``_mqqplot`` call)."""
        from gwaslab.viz.plots.mqq import _mqqplot

        params = style_params(op_name, style_overrides, {**values, "mode": mode}, renamed=renamed, out=out)
        params = self._fill_build(self._apply_viz_params(_mqqplot, params, key=key, mode=registry_mode),
                                  values.get("build"))
        params["mode"] = mode
        qc_performed = self.meta.get("gwaslab", {}).get("basic_check", {}).get("performed", False)
        fig = _mqqplot(self.data, log=self.log, qc_performed=bool(qc_performed), **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_mqq", replaced={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"})
    @suppress_display
    def plot_mqq(
        self,
        *,
        mode: Literal["mqq", "qqm", "m", "qq", "r", "b"] = "mqq",
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Combined Manhattan and QQ plot.

Parameters
----------
mode : {"mqq", "qqm", "m", "qq", "r", "b"}
    Layout: Manhattan + QQ (``mqq``, ``qqm``), Manhattan (``m``), QQ (``qq``), regional
    (``r``) or SNP density (``b``). Prefer ``plot_manhattan``, ``plot_qq``, ``plot_region``
    and ``plot_snp_density`` for single layouts.
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Genome-wide significance threshold on the P scale.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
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
    The plot.
"""
        values = {"build": build, "sig_level": sig_level, "anno": anno, "highlight": highlight,
                  "highlight_windowkb": highlight_window_kb, "windowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_mqq", "plot_mqq", mode, style_overrides, values, out,
                                renamed={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"},
                                registry_mode=mode)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_manhattan", replaced={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"}, fixed=("mode",))
    @suppress_display
    def plot_manhattan(
        self,
        *,
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Genome-wide Manhattan plot.

Parameters
----------
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Genome-wide significance threshold on the P scale.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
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
    The Manhattan plot.
"""
        values = {"build": build, "sig_level": sig_level, "anno": anno, "highlight": highlight,
                  "highlight_windowkb": highlight_window_kb, "windowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_manhattan", "plot_manhattan", "m", style_overrides, values, out,
                                renamed={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"})

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_snp_density", "b", replaced={"bwindowsizekb": "window_kb"}, fixed=("mode",))
    @suppress_display
    def plot_snp_density(
        self,
        *,
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        window_kb: int = 100,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Brisbane plot: density of significant variants along the genome.

Parameters
----------
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Significance threshold on the P scale for the variants that are counted.
window_kb : int
    Window, in kb, around each variant in which significant variants are counted.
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
    The density plot.
"""
        values = {"build": build, "sig_level": sig_level, "bwindowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_snp_density", "plot_snp_density", "b", style_overrides, values, out,
                                renamed={"bwindowsizekb": "window_kb"}, registry_mode="b")

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_qq", "qq", fixed=("mode",))
    @suppress_display
    def plot_qq(
        self,
        *,
        stratified: bool = False,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Quantile-quantile plot of the association P values.

Parameters
----------
stratified : bool
    Draw one curve per minor-allele-frequency bin (needs ``EAF``).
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
    The QQ plot.
"""
        values = {"stratified": stratified, "verbose": verbose}
        return self._mqq_figure("viz.plot_qq", "plot_qq", "qq", style_overrides, values, out,
                                registry_mode="qq")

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
    def plot_phenogram(
        self,
        *,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        extract_leads: bool = True,
        anno: Optional[str] = None,
        group: Optional[str] = None,
        include_sex_chr: bool = False,
        only_annotated_chr: bool = False,
        build: Optional[str] = None,
        cytoband_path: Optional[Path] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Karyotype-style phenogram: chromosomes from cytobands with lead variants marked.

Parameters
----------
sig_level : float
    Significance threshold on the P scale for lead variants.
window_kb : int
    Window, in kb, used to define independent lead variants.
extract_leads : bool
    Mark the lead variants (needs MLOG10P); False marks every row (a table of loci).
anno : str, optional
    Column with label text; add ``GENENAME`` first with ``ops.annotate_genes``.
group : str, optional
    Column grouping variants (e.g. trait); groups get their own colour and a legend.
include_sex_chr : bool
    Draw chromosomes X and Y.
only_annotated_chr : bool
    Draw only chromosomes carrying a marked variant.
build : str, optional
    Genome build (``19`` or ``38``) of the bundled cytobands; defaults to the build in meta.
cytoband_path : Path, optional
    UCSC ``cytoBand.txt`` table; overrides the bundled one.
style : str
    Theme (``gwaslab list styles``); sections ``ideogram`` and ``phenogram``.
style_overrides : dict, optional
    Dotted style keys, e.g. ``{"phenogram.ncols": 8, "figure.width": "double"}``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The phenogram.
"""
        from gwaslab.common.errors import InputError
        from gwaslab.common.registry import check_needs
        from gwaslab.io.formats.tracks import default_cytoband_path, read_cytobands
        from gwaslab.ops.signals import get_lead
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.phenogram import plot_phenogram as _plot_phenogram
        from gwaslab.viz.themes import resolve_style

        for col in (anno, group):
            if col is not None and col not in self.data.columns:
                hint = " (add it with ops.annotate_genes)" if col == "GENENAME" else ""
                raise InputError(f"viz.plot_phenogram: column {col!r} not found{hint}")
        st = resolve_style(style, style_overrides)
        if extract_leads:
            check_needs(self, ["MLOG10P"], op_name="viz.plot_phenogram")
            self.log.write(" -Extracting lead variants...", verbose=verbose)
            variants = get_lead(self.data, sig_level=sig_level, window_kb=window_kb, log=self.log, verbose=verbose)
        else:
            variants = self.data
        self.log.write(f" -Variants to mark: {0 if variants is None else len(variants)}", verbose=verbose)
        if cytoband_path is None:
            build = str(build or self.build)
            if build not in ("19", "38"):
                self.log.write(f" -Build {build!r} has no bundled cytobands; using hg19", verbose=verbose)
                build = "19"
        path = cytoband_path if cytoband_path is not None else default_cytoband_path(build)
        self.log.write(f" -Loading cytobands from: {path}", verbose=verbose)
        fig = _plot_phenogram(read_cytobands(path), variants, st, label_col=anno, group_col=group,
                              include_sex_chr=include_sex_chr, only_annotated_chr=only_annotated_chr)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS", "EA", "NEA"])
    def plot_ld_block(
        self,
        *,
        region: str,
        vcf_path: Path,
        highlight: Optional[List[str]] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """LD heatmap (rotated triangle) of the variants in a region, LD from a reference VCF.

Parameters
----------
region : str
    Genomic region, ``CHR:START-END``.
vcf_path : Path
    Reference-panel VCF from which LD (r2) is computed.
highlight : list of str, optional
    Variant ids (``SNPID``) whose position connectors are highlighted.
style : str
    Theme (``gwaslab list styles``); sections ``ld`` (r2 bins and colours) and ``ld_block``.
style_overrides : dict, optional
    Dotted style keys, e.g. ``{"ld_block.connector_color": "#000000"}``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The LD block plot.
"""
        import numpy as np

        from gwaslab.qc.normalize_args import _normalize_region
        from gwaslab.sumstats.viz_data import ld_block_for_region
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.ld_heatmap import plot_ld_block as _plot_ld_block
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        reg = _normalize_region(region, log=self.log, verbose=False)
        self.log.write("Start to create LD block plot...", verbose=verbose)
        block = ld_block_for_region(self.data, str(vcf_path), reg, highlight=highlight, log=self.log,
                                    verbose=verbose)
        self.log.write(f" -Variants: {block.n}, with LD: {int((~np.isnan(np.diag(block.r2))).sum())}",
                       verbose=verbose)
        fig = _plot_ld_block(block, reg, st)
        if out is not None:
            save_figure(fig, out, st)
        return fig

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
    Keyword arguments for ``plot_mqq``; keys that are not op parameters go to its
    ``style_overrides``.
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
