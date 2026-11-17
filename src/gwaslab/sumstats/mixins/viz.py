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
    def plot_daf(
        self,
        *,
        daf_threshold: float = 0.16,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Compare effect allele frequencies with reference allele frequencies (DAF plot).

The reference frequency is ``EAF - DAF`` (``DAF`` from ``harmonize.check_af``) or an
``RAF`` column.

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
    EAF against the reference frequency and the two frequency distributions.
"""
        from gwaslab.common.errors import InputError
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.compare_af import plot_af_comparison
        from gwaslab.viz.prepare.compare import daf_table
        from gwaslab.viz.themes import resolve_style

        if "DAF" not in self.data.columns and "RAF" not in self.data.columns:
            raise InputError("viz.plot_daf needs column(s) DAF", hint_op="harmonize.check_af",
                             hint_command="gwaslab harmonize check-af --in IN.gsf --out IN.gsf")
        st = resolve_style(style, style_overrides)
        fig = plot_af_comparison(daf_table(self.data), x="RAF", y="EAF", threshold=daf_threshold,
                                 xlabel="Reference allele frequency", ylabel="Effect allele frequency", style=st)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS", "MLOG10P"])
    def plot_gwheatmap(
        self,
        *,
        known: Optional[Path] = None,
        group_key: Optional[str] = None,
        window_kb: int = 500,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Genome-wide heatmap of association positions against target-gene positions.

Each variant is drawn at (its genome position, the genome position of its target gene),
coloured by ``CIS/TRANS`` and sized by MLOG10P. The gene columns (``REF_CHR``,
``REF_START``, ``CIS/TRANS``) come from ``ops.check_cis``: present in the data, or added
here from ``known`` and ``group_key``.

Parameters
----------
known : Path, optional
    Gene table for ``ops.check_cis`` (``group_key``, CHR, START, END); needed when the
    data has no ``REF_CHR``/``REF_START``/``CIS/TRANS`` columns.
group_key : str, optional
    Column linking a variant to its gene, in the data and in ``known``.
window_kb : int
    Cis window around the gene, in kb (``ops.check_cis``).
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
    The heatmap.
"""
        from gwaslab.common.errors import InputError
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.phe_heatmap import plot_gwheatmap as _plot_gwheatmap
        from gwaslab.viz.themes import resolve_style

        data = self.data
        if not {"REF_CHR", "REF_START", "CIS/TRANS"} <= set(data.columns):
            if known is None or group_key is None:
                raise InputError("viz.plot_gwheatmap needs REF_CHR, REF_START and CIS/TRANS; pass known= and "
                                 "group_key= or add them with ops.check_cis", hint_op="ops.check_cis")
            from gwaslab.ops.signals import check_cis

            data = check_cis(data, known=known, group_key=group_key, window_kb=window_kb, log=self.log,
                             verbose=verbose)
        st = resolve_style(style, style_overrides)
        fig = _plot_gwheatmap(data, style=st)
        if out is not None:
            save_figure(fig, out, st)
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

    @op(group="viz", input="sumstats", output="figure", needs=["BETA", "EAF", "MLOG10P"])
    def plot_trumpet(
        self,
        *,
        trait: Literal["quantitative", "binary"] = "quantitative",
        sig_level: float = 5e-8,
        power: Optional[List[float]] = None,
        n_samples: Optional[int] = None,
        n_case: Optional[int] = None,
        n_control: Optional[int] = None,
        prevalence: Optional[float] = None,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Trumpet plot: effect size of significant variants against MAF, with power curves.

Parameters
----------
trait : {"quantitative", "binary"}
    Trait type; power curves use ``n_samples`` (quantitative) or ``n_case``, ``n_control`` and
    ``prevalence`` (binary).
sig_level : float
    Variants with P < ``sig_level`` are drawn; also the threshold of the power curves.
power : list of float, optional
    Power levels of the curves; default ``[0.2, 0.4, 0.6, 0.8]``.
n_samples : int, optional
    Sample size (quantitative); median of ``N`` when omitted.
n_case : int, optional
    Number of cases (binary; required).
n_control : int, optional
    Number of controls (binary; required).
prevalence : float, optional
    Disease prevalence (binary); ``n_case / (n_case + n_control)`` when omitted.
anno : str, optional
    Column with label text (add ``GENENAME`` first with ``ops.annotate_genes``);
    highlighted variants are labelled, or the variants with the largest effects.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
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
    The trumpet plot.
"""
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.trumpet import plot_trumpet as _plot_trumpet
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = _plot_trumpet(self.data, binary=trait == "binary", sig_level=sig_level,
                            power=power if power is not None else [0.2, 0.4, 0.6, 0.8], n=n_samples, n_case=n_case,
                            n_control=n_control, prevalence=prevalence, anno=anno, highlight=highlight,
                            highlight_window_kb=highlight_window_kb, style=st)
        if out is not None:
            save_figure(fig, out, st)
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
    def plot_effect(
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
        """Effect sizes (95% CI) of selected variants, with EAF and SNPR2 side panels.

Parameters
----------
variant_ids : list of str, optional
    Variants to plot (SNPID or rsID); every variant when omitted (at most 100).
label : str, optional
    Column with the variant names on the y axis; ``rsID`` when present, else ``SNPID``.
side_panels : bool
    Add EAF and SNPR2 bar panels when those columns exist.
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
    The effect-size plot.
"""
        from gwaslab.ops.merge import select_variants
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.effect import plot_effect as _plot_effect
        from gwaslab.viz.themes import resolve_style

        data = self.data if variant_ids is None else select_variants(self.data, variant_ids)
        if label is None:
            label = "rsID" if "rsID" in data.columns and data["rsID"].notna().all() else "SNPID"
        st = resolve_style(style, style_overrides)
        fig = _plot_effect(data, label=label, side_panels=side_panels, style=st)
        if out is not None:
            save_figure(fig, out, st)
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
    def plot_associations(
        self,
        *,
        associations: Path,
        value: str = "BETA_GCV2",
        show_values: bool = True,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Heatmap of GWAS Catalog associations of the lead variants across traits.

Parameters
----------
associations : Path
    Tab-separated association table (GCV2 columns) written from ``get_associations``
    (a DataFrame is accepted from Python).
value : str
    Column mapped to colour.
show_values : bool
    Write the value in each cell.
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
    The association heatmap.
"""
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.associations import plot_associations as _plot_associations
        from gwaslab.viz.themes import resolve_style

        table = associations if isinstance(associations, pd.DataFrame) else pd.read_csv(associations, sep="\t")
        st = resolve_style(style, style_overrides)
        fig = _plot_associations(table, value=value, show_values=show_values, style=st)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    def plot_sankey(
        self,
        *,
        columns: List[str],
        weight: Optional[str] = None,
        color_by: Literal["first", "source", "target"] = "first",
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Sankey diagram of variant flows across ordered categorical stages.

Parameters
----------
columns : list of str
    Ordered stages: presets ``MAF`` (from EAF), ``P``, ``BETA``, ``STATUS`` or
    categorical column names.
weight : str, optional
    Column with variant weights; each variant counts 1 otherwise.
color_by : {"first", "source", "target"}
    Ribbon colour from the first stage, the source node or the target node.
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
    The Sankey diagram.
"""
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.sankey import plot_sankey as _plot_sankey
        from gwaslab.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = _plot_sankey(self.data, columns=list(columns), weight=weight, color_by=color_by, style=st)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    def plot_pipcs(
        self,
        *,
        pipcs: Path,
        region: Optional[str] = None,
        locus: Optional[str] = None,
        style: str = "academic",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Regional plot of fine-mapping PIPs coloured by credible set.

Parameters
----------
pipcs : Path
    Tab-separated PIP and credible-set table (``CHR``, ``POS``, ``PIP``,
    ``CREDIBLE_SET_INDEX``, optionally ``LOCUS`` and ``CS_CATEGORY``) written from
    ``read_pipcs`` (a DataFrame is accepted from Python).
region : str, optional
    Genomic region, ``CHR:START-END``.
locus : str, optional
    Value of the ``LOCUS`` column to plot; its span is the region when ``region`` is not
    given.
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
    The credible-set plot.
"""
        from gwaslab.qc.normalize_args import _normalize_region
        from gwaslab.viz.layout.save import save_figure
        from gwaslab.viz.plots.credible_sets import plot_pipcs as _plot_pipcs
        from gwaslab.viz.themes import resolve_style

        table = pipcs if isinstance(pipcs, pd.DataFrame) else pd.read_csv(pipcs, sep="\t")
        region_tuple = None if region is None else _normalize_region(region, log=self.log, verbose=False)
        st = resolve_style(style, style_overrides)
        fig = _plot_pipcs(table, region=region_tuple, locus=locus, style=st)
        if out is not None:
            save_figure(fig, out, st)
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
