"""VizMixin: ``viz`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from gwaslab_agent.io.formats.tabular import read_delimited
from gwaslab_agent.io.table import write_table
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab_agent.common.registry import op
from gwaslab_agent.schema.chromosomes import require_human
from gwaslab_agent.sumstats.viz_data import _gene_build, region_genes, region_recombination

if TYPE_CHECKING:
    from matplotlib.figure import Figure


class VizMixin:
    """``viz`` ops; mixed into ``Sumstats``."""

    @op(group="viz", input="sumstats", output="figure", needs=["EAF"], topic="plot_effect", see_also="harmonize")
    def plot_daf(
        self, *, daf_threshold: float = 0.16,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None, out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Compare effect allele frequencies with reference allele frequencies (DAF plot).

The reference frequency is ``EAF - DAF`` (``DAF`` from ``harmonize.check_af``) or an
``RAF`` column.

Parameters
----------
daf_threshold : float
    Absolute allele-frequency difference above which a variant is marked as an outlier.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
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
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.viz.plots.compare_af import plot_af_comparison
        from gwaslab_agent.viz.prepare.compare import daf_table
        from gwaslab_agent.viz.themes import resolve_style

        if "DAF" not in self.data.columns and "RAF" not in self.data.columns:
            raise InputError("viz.plot_daf needs column(s) DAF", hint_op="harmonize.check_af",
                             hint_command="gwaslab-agent harmonize check-af --in IN.gsf --out IN.gsf")
        st = resolve_style(style, style_overrides)
        fig = plot_af_comparison(daf_table(self.data), x="RAF", y="EAF", threshold=daf_threshold,
                                 xlabel="Reference allele frequency", ylabel="Effect allele frequency", style=st)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS", "MLOG10P"], topic="plot_genome")
    def plot_gwheatmap(
        self, *, known: Optional[Path] = None, group_key: Optional[str] = None, window_kb: int = 500,
        manhattan: bool = False,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None, out: Optional[Path] = None,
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
manhattan : bool
    Add a panel of -log10(P) against variant position above the heatmap.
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
    The heatmap.
"""
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.viz.plots.phe_heatmap import plot_gwheatmap as _plot_gwheatmap
        from gwaslab_agent.viz.themes import resolve_style

        data = self.data
        if not {"REF_CHR", "REF_START", "CIS/TRANS"} <= set(data.columns):
            if known is None or group_key is None:
                raise InputError("viz.plot_gwheatmap needs REF_CHR, REF_START and CIS/TRANS; pass known= and "
                                 "group_key= or add them with ops.check_cis", hint_op="ops.check_cis")
            from gwaslab_agent.ops.signals import check_cis

            data = check_cis(data, known=known, group_key=group_key, window_kb=window_kb, log=self.log)
        st = resolve_style(style, style_overrides)
        fig = _plot_gwheatmap(data, manhattan=manhattan, style=st, species=self.species)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    def _plot_build(self, build: Optional[str]) -> Optional[str]:
        """Call-time build, else the object's build; None when unknown (gene labels then raise)."""
        b = build if build is not None else getattr(self, "_build", None)
        return None if b in (None, "99", "Unknown") else str(b)

    @staticmethod
    def _finish_figure(fig: "Figure", style: Any, out: Optional[Path], **titles: Optional[str]) -> "Figure":
        """Set the user's ``title``/``xlabel``/``ylabel`` and write ``fig`` to ``out`` (``save.*`` keys)."""
        from gwaslab_agent.viz.layout.titles import label_figure

        label_figure(fig, style, **titles)
        if out is not None:
            from gwaslab_agent.viz.layout.save import save_figure

            save_figure(fig, out, style)
        return fig

    @op(requires=["network:optional"], group="viz", input="sumstats", output="figure", needs=["CHR", "POS"], topic="plot_genome", cite=("genomic_control",))
    def plot_mqq(
        self,
        *,
        sig_level: float = 5e-8,
        suggestive_level: Optional[float] = None,
        anno: Optional[str] = None,
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        window_kb: int = 500,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        stratified: bool = False,
        build: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    with the nearest gene, ``CHR:POS`` with the position.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
window_kb : int
    Distance in kb that separates two loci when finding the lead variants to label.
highlight : list of str, optional
    Variant IDs (SNPID or rsID) whose loci are highlighted, each locus in the next
    ``highlight.colors`` colour (in the order given).
highlight_window_kb : int
    Window around each highlighted variant, in kb.
stratified : bool
    QQ panel: one curve per minor-allele-frequency bin (needs ``EAF``).
build : str, optional
    Genome build for ``anno="GENENAME"``; defaults to the build in meta.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme: ``gwaslab`` (the default), or a theme YAML file that overrides some of its keys.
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
    Manhattan panel (a) and QQ panel (b), whose lambda GC label is as in ``plot_qq``.
"""
        from gwaslab_agent.viz.plots.manhattan_qq import plot_mqq
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_mqq(self.data, sig_level=sig_level, suggestive_level=suggestive_level, anno=anno, anno_set=anno_set, anno_alias=anno_alias,
                       window_kb=window_kb, highlight=highlight, highlight_window_kb=highlight_window_kb,
                       stratified=stratified, build=self._plot_build(build),
                       species=self.species, style=st, log=self.log)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(requires=["network:optional"], group="viz", input="sumstats", output="figure", needs=["CHR", "POS"], topic="plot_genome")
    def plot_manhattan(
        self,
        *,
        sig_level: float = 5e-8,
        suggestive_level: Optional[float] = None,
        anno: Optional[str] = None,
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        window_kb: int = 500,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        build: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    ``CHR:POS`` labels with the position.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
window_kb : int
    Distance in kb that separates two loci when finding the lead variants to label.
highlight : list of str, optional
    Variant IDs (SNPID or rsID) whose loci are highlighted, each locus in the next
    ``highlight.colors`` colour (in the order given).
highlight_window_kb : int
    Window around each highlighted variant, in kb.
build : str, optional
    Genome build for ``anno="GENENAME"``; defaults to the build in meta.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme: ``gwaslab`` (the default), or a theme YAML file that overrides some of its keys.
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
        from gwaslab_agent.viz.plots.manhattan import plot_manhattan
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_manhattan(self.data, sig_level=sig_level, suggestive_level=suggestive_level, anno=anno, anno_set=anno_set, anno_alias=anno_alias,
                             window_kb=window_kb, highlight=highlight, highlight_window_kb=highlight_window_kb,
                             build=self._plot_build(build),
                             species=self.species, style=st, log=self.log)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"], topic="plot_genome", cite=("yengo2022",))
    def plot_snp_density(
        self,
        *,
        window_kb: int = 100,
        sig_level: Optional[float] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    The density plot.
"""
        from gwaslab_agent.viz.plots.snp_density import plot_snp_density
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_snp_density(self.data, window_kb=window_kb, sig_level=sig_level,
                               species=self.species, style=st, log=self.log)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", topic="plot_genome", cite=("genomic_control",))
    def plot_qq(
        self,
        *,
        stratified: bool = False,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Quantile-quantile plot of the association P values with lambda GC.

Parameters
----------
stratified : bool
    Draw one curve per minor-allele-frequency bin (needs ``EAF``).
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
    The QQ plot; lambda GC is ``get_gc(mode="MLOG10P", include_xymt=False)`` of the drawn
    variants (duplicates once, invalid CHR/POS or P left out), expected ``-log10((i-0.5)/n)``.
"""
        from gwaslab_agent.viz.plots.qqplot import plot_qq
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        fig = plot_qq(self.data, stratified=stratified, species=self.species, style=st, log=self.log)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"], requires=["network:optional"], topic="plot_region", cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def plot_region(
        self,
        *,
        region: str,
        ld_vcf: Optional[Path] = None,
        lead: Optional[List[str]] = None,
        sig_level: float = 5e-8,
        gtf: Optional[Path] = None,
        build: Optional[str] = None,
        show_genes: bool = True,
        show_recombination: bool = True,
        anno: Optional[str] = None,
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        highlight: Optional[List[str]] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Regional association plot with LD colouring, recombination rate and a gene track.

Parameters
----------
region : str
    Genomic region, ``CHR:START-END``.
ld_vcf : Path, optional
    Reference-panel VCF/BCF (``"auto"``: the study's 1000 Genomes panel); variants are
    coloured by r² with the lead variant (needs ``EA`` and ``NEA``).
lead : list of str, optional
    Lead variant IDs (``SNPID`` or ``rsID``; ``["rs1"]``); the most significant variant in
    the region by default. With several leads, each variant takes the colour and marker of
    the lead it is in highest LD with (``ld.multi_colors``, ``ld.multi_markers``) and the
    r² key has one row per lead.
sig_level : float
    Significance threshold on the P scale, drawn as a dashed line.
gtf : Path, optional
    GTF file for the gene track; the Ensembl annotation of ``build`` by default. Only
    protein-coding genes are drawn when the GTF has ``gene_biotype``.
build : str, optional
    Genome build (``19`` or ``38``) of the default gene annotation and recombination map;
    defaults to the build in meta.
show_genes : bool
    Draw the gene track.
show_recombination : bool
    Draw the recombination rate (HapMap genetic map of ``build``) on a twin axis.
anno : str, optional
    Column with label text for the lead and highlighted variants (add ``GENENAME`` with
    ``ops.annotate_genes``).
    ``CHR:POS`` labels with the position.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
highlight : list of str, optional
    Variant IDs drawn in the highlight colour.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme: ``gwaslab`` or a theme YAML file.
style_overrides : dict, optional
    Dotted style keys of ``viz/themes/style_schema.yaml``, e.g. ``{"figure.width": "double",
    "genes.fontsize": 6}``. Sections read: figure, font, axes, scatter, highlight, ld, labels,
    thresholds, genes, recombination, save.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The regional plot.
"""
        ld_vcf = self._panel(ld_vcf)
        from gwaslab_agent.common.registry import check_needs
        from gwaslab_agent.schema.region import parse_region
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.region import plot_region as _plot_region
        from gwaslab_agent.viz.themes import resolve_style

        resolved = resolve_style(style, style_overrides)
        region_tuple = parse_region(region, self.species)
        if ld_vcf is not None:
            check_needs(self, ["EA", "NEA"], op_name="viz.plot_region (ld_vcf)")
        if anno is not None and anno != "CHR:POS":
            check_needs(self, [anno], op_name="viz.plot_region (anno)")
        build = build if build is not None else self.build
        genotypes = genes = recombination = None
        if ld_vcf is not None:
            from gwaslab_agent.io.formats.regional import read_vcf_region

            genotypes = read_vcf_region(ld_vcf, region_tuple, species=self.species, log=self.log)
        if show_genes:
            genes = self._region_genes(region_tuple, gtf, build, verbose)
        if show_recombination:
            recombination = self._region_recombination(region_tuple, build, verbose)
        fig = _plot_region(self.data, region=region_tuple, lead=lead, genotypes=genotypes, genes=genes,
                           recombination=recombination, sig_level=sig_level, anno=anno, anno_set=anno_set, anno_alias=anno_alias, highlight=highlight,
                           species=self.species, style=resolved, log=self.log)
        label_figure(fig, resolved, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            path = save_figure(fig, out, resolved)
            self.log.write(f" -Saved regional plot to {path}", verbose=verbose)
        return fig

    def _region_genes(self, region: tuple, gtf: Optional[Path], build: Optional[str], verbose: bool):
        """Gene table of ``region`` (see :func:`region_genes`)."""
        return region_genes(region, gtf, build, log=self.log, verbose=verbose, species=self.species)

    def _region_recombination(self, region: tuple, build: Optional[str], verbose: bool):
        """Recombination rate in ``region`` (see :func:`region_recombination`)."""
        return region_recombination(region, build, log=self.log, verbose=verbose)

    @op(requires=["network:optional"], group="viz", input="sumstats", output="figure", needs=["BETA", "EAF"], topic="plot_effect", cite=("corte2023",), cite_when={"skol2006": "trait=\"binary\" (case-control power curves)"})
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
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        anno_max_maf: Optional[float] = None,
        anno_min_effect: Optional[float] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        hue: Optional[str] = None,
        size: Optional[str] = None,
        xlim: Optional[List[float]] = None,
        ylim: Optional[List[float]] = None,
        build: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Trumpet plot: effect size of significant variants against MAF, with power curves.

Parameters
----------
trait : {"quantitative", "binary"}
    Trait type; power curves use ``n_samples`` (quantitative; phenotype variance 1, so ``BETA``
    in trait SD units) or ``n_case``, ``n_control`` and ``prevalence`` (binary).
sig_level : float
    Variants with P <= ``sig_level`` (``MLOG10P``, or ``P`` alone) are drawn; power threshold.
power : list of float, optional
    Power levels of the curves; default ``[0.2, 0.4, 0.6, 0.8]``.
n_samples : int, optional
    Sample size (quantitative); median of ``N`` when omitted.
n_case : int, optional
    Number of cases (binary; required).
n_control : int, optional
    Number of controls (binary; required).
prevalence : float, optional
    Population disease prevalence, required for binary traits.
anno : str, optional
    Column with label text (e.g. ``rsID``); highlighted variants are labelled, or the
    variants with the largest effects. ``CHR:POS`` labels with the position,
    ``GENENAME`` with the nearest gene. Labels sit in a row above (positive effects) or
    below (negative effects) the plot, with leader lines.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
anno_max_maf : float, optional
    Label only variants with MAF below this (with ``anno_min_effect``: rare variants of
    large effect).
anno_min_effect : float, optional
    Label only variants with |effect| above this.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
hue : str, optional
    Categorical column colouring the points (palette colours, with a legend).
size : str, optional
    Numeric column setting the point area (e.g. ``MLOG10P``), with a legend.
xlim : list of float, optional
    MAF axis range ``[low, high]``; default from the smallest MAF to 0.5.
ylim : list of float, optional
    Effect axis range ``[low, high]``; default +/- 1.25 x the largest |effect|.
build : str, optional
    Genome build for ``anno="GENENAME"`` (default: the object's build).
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
    The trumpet plot.
"""
        from gwaslab_agent.viz.plots.trumpet import trumpet_figure

        return trumpet_figure(
            self.data, binary=trait == "binary", sig_level=sig_level, power=power or [0.2, 0.4, 0.6, 0.8],
            n=n_samples, n_case=n_case, n_control=n_control, prevalence=prevalence, anno=anno, anno_set=anno_set,
            anno_alias=anno_alias, anno_max_maf=anno_max_maf, anno_min_effect=anno_min_effect, highlight=highlight,
            highlight_window_kb=highlight_window_kb, hue=hue, size=size, xlim=xlim, ylim=ylim,
            build=self._plot_build(build), style=style, style_overrides=style_overrides, out=out, title=title,
            xlabel=xlabel, ylabel=ylabel)

    @op(requires=["network:optional"], group="viz", input="sumstats", output="figure", needs=["CHR", "POS"], topic="plot_genome")
    def plot_phenogram(
        self,
        *,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        extract_leads: bool = True,
        anno: Optional[str] = None,
        group: Optional[str] = None,
        shape: Optional[str] = None,
        color: Optional[str] = None,
        include_sex_chr: bool = False,
        only_annotated_chr: bool = False,
        build: Optional[str] = None,
        cytoband_path: Optional[Path] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    Mark the lead variants (needs MLOG10P or P); False marks every row (a table of loci).
anno : str, optional
    Column with label text; add ``GENENAME`` first with ``ops.annotate_genes``.
group : str, optional
    Column grouping variants (e.g. trait); groups get their own marker shape and colour and a legend.
shape : str, optional
    Column encoded by marker shape (e.g. trait), instead of ``group``; the legend gets a Shape row.
color : str, optional
    Column encoded by marker colour (e.g. study), instead of ``group``; the legend gets a Color row.
include_sex_chr : bool
    Draw the sex chromosomes (X and Y; Z and W for chicken).
only_annotated_chr : bool
    Draw only chromosomes carrying a marked variant.
build : str, optional
    Genome build (``19`` or ``38``) of the bundled cytobands; defaults to the build in meta.
cytoband_path : Path, optional
    UCSC ``cytoBand.txt`` table; overrides the bundled one (human, builds 19 and 38; required for
    other species, whose chromosomes are drawn).
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file); sections ``ideogram`` and ``phenogram``.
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
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.common.registry import check_needs
        from gwaslab_agent.io.formats.tracks import default_cytoband_path, read_cytobands
        from gwaslab_agent.ops.signals import get_lead
        from gwaslab_agent.viz.plots.phenogram import plot_phenogram as _plot_phenogram
        from gwaslab_agent.viz.themes import resolve_style

        for col in (anno, group, shape, color):
            if col is not None and col not in self.data.columns:
                hint = " (add it with ops.annotate_genes)" if col == "GENENAME" else ""
                raise InputError(f"viz.plot_phenogram: column {col!r} not found{hint}")
        st, variants = resolve_style(style, style_overrides), self.data
        if extract_leads:
            check_needs(self, ["MLOG10P|P"], op_name="viz.plot_phenogram")
            self.log.write(" -Extracting lead variants...", verbose=verbose)
            variants = get_lead(self.data, sig_level=sig_level, window_kb=window_kb, log=self.log)
        self.log.write(f" -Variants to mark: {0 if variants is None else len(variants)}", verbose=verbose)
        if cytoband_path is None:
            require_human(self.species, "viz.plot_phenogram without cytoband_path (bundled cytobands)")
            build = _gene_build(self._plot_build(build))
            if build is None:
                raise InputError("viz.plot_phenogram has cytobands for builds 19 and 38 only; set_build() or pass build= or cytoband_path=")
        path = cytoband_path if cytoband_path is not None else default_cytoband_path(build)
        self.log.write(f" -Loading cytobands from: {path}", verbose=verbose)
        fig = _plot_phenogram(read_cytobands(path), variants, st, label_col=anno, group_col=group, shape_col=shape,
                              color_col=color, include_sex_chr=include_sex_chr, only_annotated_chr=only_annotated_chr, species=self.species)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS", "EA", "NEA"], topic="plot_region", see_also="finemap", cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def plot_ld_block(
        self,
        *,
        region: str,
        vcf_path: Path,
        highlight: Optional[List[str]] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    Reference-panel VCF for LD (r2); ``"auto"``: the study's 1000 Genomes panel.
highlight : list of str, optional
    Variant ids (``SNPID``) whose position connectors are highlighted.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file); sections ``ld`` (r2 bins and colours) and ``ld_block``.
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
        vcf_path = self._panel(vcf_path)
        import numpy as np

        from gwaslab_agent.qc.normalize_args import _normalize_region
        from gwaslab_agent.sumstats.viz_data import ld_block_for_region
        from gwaslab_agent.viz.plots.ld_heatmap import plot_ld_block as _plot_ld_block
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style(style, style_overrides)
        with self.log.muted():
            reg = _normalize_region(region, species=self.species, log=self.log)
        self.log.write(" -Creating LD block plot...", verbose=verbose)
        block = ld_block_for_region(self.data, str(vcf_path), reg, highlight=highlight, species=self.species,
                                    log=self.log, verbose=verbose)
        self.log.write(f" -Variants: {block.n}, with LD: {int((~np.isnan(np.diag(block.r2))).sum())}",
                       verbose=verbose)
        fig = _plot_ld_block(block, reg, st)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", needs=["BETA", "SE"], topic="plot_effect")
    def plot_effect(
        self, *, variant_ids: Optional[List[str]] = None, label: Optional[str] = None, side_panels: bool = True,
        order: Literal["position", "given", "effect", "p"] = "position", group: Optional[str] = None,
        hue: Optional[str] = None, size: Optional[str] = None, shape: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab", style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None, verbose: bool = True,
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
order : {"position", "given", "effect", "p"}
    Rows from the top: genome position, ``variant_ids`` order, largest |BETA|, smallest P.
group : str, optional
    Column (e.g. ``GENENAME``) splitting the rows into blocks under bold headings.
hue : str, optional
    Column mapped to marker colour, with a key.
shape : str, optional
    Column mapped to marker shape (style key ``errorbar.markers``), with a key.
size : str, optional
    Numeric column (e.g. ``N``) mapped to marker area, with a key.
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
    The effect-size plot.
"""
        from gwaslab_agent.ops.merge import select_variants
        from gwaslab_agent.viz.plots.effect import plot_effect as _plot_effect
        from gwaslab_agent.viz.themes import resolve_style

        data = self.data if variant_ids is None else select_variants(self.data, variant_ids)
        if label is None:
            label = "rsID" if "rsID" in data.columns and data["rsID"].notna().all() else "SNPID"
        st = resolve_style(style, style_overrides)
        fig = _plot_effect(data, label=label, side_panels=side_panels, order=order, ids=variant_ids, group=group,
                           hue=hue, size=size, shape=shape, style=st)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="files", topic="plot_other", see_also="qc", cite=("gwaslab",))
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
    Keyword arguments for ``plot_region`` (one plot per lead variant; ``region`` is set per
    lead), e.g. ``{"ld_vcf": "panel.vcf.gz", "build": "19"}``; dotted style keys go to its
    ``style_overrides``.
output_kwargs : dict, optional
    Keyword arguments for ``save`` (must include ``out``; ``fmt`` defaults to ``"gwaslab"``).
    The sumstats are written only when given.
report_title : str
    Title of the report.
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    ``report``, ``report_json`` (its pass/warn/fail checks as JSON), ``plots`` (plot directory)
    and, when written, ``regional_plot_errors`` and ``sumstats``.
"""
        from gwaslab_agent.sumstats.report import generate_qc_report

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

    @op(group="viz", input="sumstats", output="figure", topic="plot_other", see_also="annotation", cite=("gwas_catalog",))
    def plot_associations(
        self,
        *,
        associations: Path,
        value: str = "BETA_GCV2",
        show_values: bool = True,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    The association heatmap.
"""
        from gwaslab_agent.viz.plots.associations import plot_associations as _plot_associations
        from gwaslab_agent.viz.themes import resolve_style

        table = associations if isinstance(associations, pd.DataFrame) else read_delimited(associations, sep="\t")
        st = resolve_style(style, style_overrides)
        fig = _plot_associations(table, value=value, show_values=show_values, style=st)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", topic="plot_other")
    def plot_sankey(
        self,
        *,
        columns: List[str],
        weight: Optional[str] = None,
        color_by: Literal["first", "source", "target"] = "first",
        stage_labels: Optional[List[str]] = None,
        colors: Optional[Dict[str, str]] = None,
        beta_bins: Optional[List[float]] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
stage_labels : list of str, optional
    Titles under the stages (default: the stage names).
colors : dict, optional
    Category -> colour (``{"P<5e-8": "#000000"}``), overriding the preset scales
    (``sankey.*_colors``) and the palette.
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
    Dotted style keys (``{"sankey.link_alpha": 0.3}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The Sankey diagram.
"""
        from gwaslab_agent.viz.plots.sankey import sankey_figure

        return sankey_figure(self.data, columns=list(columns), weight=weight, color_by=color_by,
                             stage_labels=stage_labels, colors=colors, beta_bins=beta_bins or (0.3, 0.1, 0.05),
                             style=style, style_overrides=style_overrides, out=out, title=title, xlabel=xlabel,
                             ylabel=ylabel)

    @op(group="viz", input="sumstats", output="figure", topic="plot_region", see_also="finemap")
    def plot_pipcs(
        self,
        *,
        pipcs: Path,
        region: Optional[str] = None,
        locus: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    The credible-set plot.
"""
        from gwaslab_agent.qc.normalize_args import _normalize_region
        from gwaslab_agent.viz.plots.credible_sets import plot_pipcs as _plot_pipcs
        from gwaslab_agent.viz.themes import resolve_style

        table = pipcs if isinstance(pipcs, pd.DataFrame) else read_delimited(pipcs, sep="\t")
        region_tuple = None if region is None else _normalize_region(region, species=self.species, log=self.log)
        st = resolve_style(style, style_overrides)
        fig = _plot_pipcs(table, region=region_tuple, locus=locus, style=st)
        return self._finish_figure(fig, st, out, title=title, xlabel=xlabel, ylabel=ylabel)

    @op(group="viz", input="sumstats", output="table", topic="load_save")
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
        from gwaslab_agent.viz.report.view_sumstats import _view_sumstats

        table = _view_sumstats(self.data, expr=expr)
        if out is not None:
            write_table(table, out, format="parquet" if str(out).endswith(".parquet") else "tsv")
        return table
