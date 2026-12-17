"""MultiVizMixin: ``viz`` ops of ``SumstatsMulti`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from gwaslab_agent.io.formats.tabular import read_delimited

from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Literal, Optional

import pandas as pd

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from matplotlib.figure import Figure


class MultiVizMixin:
    """``viz`` ops; mixed into ``SumstatsMulti``."""

    def _plot_build(self, build: Optional[str]) -> Optional[str]:
        """Call-time build, else the studies' shared build; None when unknown."""
        b = build if build is not None else self.build
        return None if b in (None, "99", "Unknown") else str(b)

    # ------------------------------------------------------------------ pairwise
    @op(requires=["network:optional"], group="viz", input="multi", n_inputs=2, output="figure", needs=["CHR", "POS"], topic="plot_genome")
    def plot_miami(
        self,
        *,
        sig_level: float = 5e-8,
        suggestive_level: Optional[float] = None,
        anno: Optional[str] = None,
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        window_kb: int = 500,
        highlight: Optional[List[str]] = None,
        per_study: Optional[Dict[str, Dict[str, Any]]] = None,
        highlight_window_kb: int = 500,
        build: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
    ``CHR:POS`` labels with the position.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
window_kb : int
    Distance in kb that separates two loci when finding the lead variants to label.
highlight : list of str, optional
    Variant IDs (SNPID or rsID) whose loci are highlighted in both panels.
per_study : dict, optional
    Study name -> values for that study's panel only, overriding the ones above; keys
    ``anno``, ``anno_set``, ``anno_alias``, ``highlight``, ``sig_level``,
    ``suggestive_level``, ``window_kb`` (e.g. ``{"BMI": {"highlight": ["rs1"]}}``).
highlight_window_kb : int
    Window around each highlighted variant, in kb.
build : str, optional
    Genome build for ``anno="GENENAME"``; the studies' build when omitted.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file); one theme for both panels.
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
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.miami import plot_miami
        from gwaslab_agent.viz.themes import resolve_style

        self._require_n(2, "viz.plot_miami")
        st = resolve_style(style, style_overrides)
        fig = plot_miami([s.data for s in self.studies], names=list(self.names), sig_level=sig_level,
                         suggestive_level=suggestive_level, anno=anno, anno_set=anno_set, anno_alias=anno_alias,
                         window_kb=window_kb, highlight=highlight, per_study=per_study,
                         highlight_window_kb=highlight_window_kb,
                         build=self._plot_build(build), species=self.species, style=st, log=self.log)
        label_figure(fig, st, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="multi", n_inputs=2, output="figure", topic="plot_effect")
    def plot_compare_af(
        self,
        *,
        daf_threshold: float = 0.16,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Scatter plot of the effect allele frequencies of the two studies (EAF_2 against EAF_1).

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
    EAF scatter and the two frequency distributions.
"""
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.compare_af import plot_af_comparison
        from gwaslab_agent.viz.themes import resolve_style

        self._require_n(2, "viz.plot_compare_af")
        missing = [c for c in ("EAF_1", "EAF_2") if c not in self.data.columns]
        if missing:
            from gwaslab_agent.common.errors import InputError

            raise InputError(f"viz.plot_compare_af needs column(s) {', '.join(missing)} (EAF in both studies)")
        st = resolve_style(style, style_overrides)
        fig = plot_af_comparison(self.data, x="EAF_1", y="EAF_2", threshold=daf_threshold,
                                 xlabel=f"Effect allele frequency in {self.names[0]}",
                                 ylabel=f"Effect allele frequency in {self.names[1]}", style=st)
        label_figure(fig, st, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(requires=["network:optional"], group="viz", input="multi", n_inputs=2, output="figure", topic="plot_effect", cite_when={"zhong_prentice2008": "wc_correction=True"})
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
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        build: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
``gwaslab_agent.viz.prepare.compare.compare_effect_table``.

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
    ``CHR:POS`` labels with the position.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
build : str, optional
    Genome build; the studies' build when omitted (``19`` if unknown).
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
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
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.compare_effect import plot_compare_effect as _plot_compare_effect
        from gwaslab_agent.viz.prepare.compare import compare_effect_table
        from gwaslab_agent.viz.themes import resolve_style

        self._require_n(2, "viz.plot_compare_effect")
        st = resolve_style(style, style_overrides)
        d1, d2 = self.studies[0].data, self.studies[1].data
        if wc_correction:
            from gwaslab_agent.common.registry import record_citation

            record_citation("zhong_prentice2008")
        table = compare_effect_table(d1, d2, sig_level=sig_level, variants=variant_ids, window_kb=window_kb,
                                     build=self._plot_build(build), het_test=het_test,
                                     wc_correction=wc_correction, log=self.log)
        if anno is not None and anno not in table.columns and any(anno in d.columns for d in (d1, d2)):
            labels = pd.concat([d.loc[:, ["SNPID", anno]] for d in (d1, d2) if anno in d.columns])
            table = table.merge(labels.drop_duplicates("SNPID").astype({"SNPID": str}), on="SNPID", how="left")
        fig = _plot_compare_effect(table, names=self.names[:2], sig_level=sig_level, het_test=het_test,
                                   het_level=het_level, anno=anno, anno_set=anno_set, anno_alias=anno_alias, style=st)
        label_figure(fig, st, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    # ------------------------------------------------------------------ N-way
    @op(requires=["network:optional"], group="viz", input="multi", n_inputs=">=2", output="figure", needs=["CHR", "POS"], topic="plot_genome", cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def plot_stacked(
        self,
        *,
        region: Optional[str] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        anno_set: Optional[List[str]] = None,
        anno_alias: Optional[Dict[str, str]] = None,
        highlight: Optional[List[str]] = None,
        per_study: Optional[Dict[str, Dict[str, Any]]] = None,
        lead: Optional[List[str]] = None,
        ld_vcf: Optional[Path] = None,
        ld_vcfs: Optional[Dict[str, Path]] = None,
        gtf: Optional[Path] = None,
        build: Optional[str] = None,
        show_genes: bool = True,
        show_recombination: bool = True,
        pipcs: Optional[Path] = None,
        pip_title: str | None = None,
        qq: bool = False,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Stack one panel per study on a shared x axis: genome-wide Manhattan panels, or regional panels.

With ``region``, each study gets a panel coloured by r² with its lead variants,
followed by an optional PIP panel and gene track. Otherwise, studies share a
genome-wide axis with offsets computed across all studies.

Parameters
----------
region : str, optional
    ``CHR:START-END`` selects regional panels. The default is genome-wide panels.
sig_level : float
    Significance level (P scale) for the threshold line and genome-wide lead labels.
anno : str, optional
    Label column for lead variants and, regionally, highlighted variants. Use
    ``GENENAME`` for nearest genes genome-wide or ``CHR:POS`` for positions.
anno_set : list of str, optional
    Label these variants (SNPID or rsID) instead of the default ones.
anno_alias : dict, optional
    Variant ID -> label text, replacing the ``anno`` text of those variants.
highlight : list of str, optional
    Variant IDs (SNPID or rsID) highlighted in every panel.
per_study : dict, optional
    Study name -> overrides for ``anno``, ``anno_set``, ``anno_alias``, ``highlight``,
    ``sig_level``, genome-wide ``suggestive_level``, ``window_kb``, ``qq``, or regional ``lead``.
lead : list of str, optional
    Regional: lead variant IDs used as the r² references in every panel (``["rs1"]``);
    each study's most significant variant by default. With several leads, each variant
    takes the colour of the lead it is in highest LD with (colours follow lead order).
    Panels with LD share one r² key if their leads match in the same order. Different
    lead orders or variants get separate keys. Each key has one row per lead.
ld_vcf : Path, optional
    Regional: panel VCF/BCF for every study (needs ``EA``, ``NEA``; ``"auto"``: by study ancestry).
ld_vcfs : dict of str to Path, optional
    Regional: study name -> reference-panel VCF/BCF, overriding ``ld_vcf`` for that study.
gtf : Path, optional
    Regional: GTF file for the gene track; the Ensembl annotation of ``build`` by default.
build : str, optional
    Build for gene annotations (``19`` or ``38``). The default is the studies' build.
show_genes : bool
    Regional: draw the gene track.
show_recombination : bool
    Regional: draw the recombination rate (HapMap genetic map of ``build``) on a twin
    axis of every study panel.
pipcs : Path, optional
    Regional: tab-separated PIP and credible-set table (``CHR``, ``POS``, ``PIP``,
    ``CREDIBLE_SET_INDEX``), e.g. from ``run_mesusie``; drawn as a panel under the studies.
pip_title : str, optional
    Regional: y-axis label of the PIP panel, for example the study and fine-mapping
    method. Requires ``pipcs``. The default label is ``PIP``.
qq : bool
    Genome-wide: each study's QQ plot beside its panel, same y range (``per_study`` for some).
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file); one theme for every panel.
style_overrides : dict, optional
    Dotted style keys (``{"figure.width": "double"}``); see ``docs/reference/viz.md``.
    Sections read: figure, font, axes, palette, chromosome, scatter, thinning, thresholds,
    labels, highlight, ld, genes, recombination, save.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The stacked panels.
"""
        from gwaslab_agent.common.errors import UsageError
        from gwaslab_agent.common.registry import check_needs
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.stacked import plot_stacked as _plot_stacked
        from gwaslab_agent.viz.themes import resolve_style

        if pip_title is not None and pipcs is None:
            raise UsageError("viz.plot_stacked: pip_title needs pipcs=")
        names = list(self.names)
        ld_vcfs = dict(ld_vcfs or {})
        unknown = sorted(set(ld_vcfs) - set(names))
        if unknown:
            raise UsageError(f"viz.plot_stacked: ld_vcfs has unknown studies {unknown}; studies: {', '.join(names)}")
        st = resolve_style(style, style_overrides)
        build = self._plot_build(build)
        kwargs: Dict[str, Any] = {}
        if region is None:
            given = [k for k, v in (("lead", lead), ("ld_vcf", ld_vcf), ("ld_vcfs", ld_vcfs or None), ("gtf", gtf),
                                    ("pipcs", pipcs)) if v is not None]
            if given:
                raise UsageError(f"viz.plot_stacked: {', '.join(given)} need region=")
        else:
            kwargs = self._stacked_region_inputs(region, lead, ld_vcf, ld_vcfs, gtf, build, show_genes,
                                                 show_recombination, pipcs, verbose)
        for study, name in zip(self.studies, names):
            col = ((per_study or {}).get(name) or {}).get("anno", anno)
            if col is not None and not (region is None and col == "GENENAME") and col != "CHR:POS":
                check_needs(study, [col], op_name=f"viz.plot_stacked (anno, study {name})")
        fig = _plot_stacked([s.data for s in self.studies], names=names, sig_level=sig_level, anno=anno,
                            anno_set=anno_set, anno_alias=anno_alias,
                            highlight=highlight, per_study=per_study, qq=qq, build=build, species=self.species,
                            pip_title=pip_title, style=st, log=self.log, **kwargs)
        label_figure(fig, st, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    def _stacked_region_inputs(self, region: str, lead, ld_vcf, ld_vcfs: Dict[str, Any], gtf, build,
                               show_genes: bool, show_recombination: bool, pipcs, verbose: bool) -> Dict[str, Any]:
        """Regional ``plot_stacked`` inputs: region, leads, LD genotypes per study, genes, recombination, PIPs."""
        from gwaslab_agent.common.registry import check_needs
        from gwaslab_agent.schema.region import parse_region

        region_tuple = parse_region(region, self.species)
        kwargs: Dict[str, Any] = {"region": region_tuple, "lead": lead}
        vcfs = [s._panel(ld_vcfs.get(n, ld_vcf)) for s, n in zip(self.studies, self.names)]
        if any(v is not None for v in vcfs):
            from gwaslab_agent.io.formats.regional import read_vcf_region

            cache: Dict[str, Any] = {}
            genotypes = []
            for study, name, vcf in zip(self.studies, self.names, vcfs):
                if vcf is None:
                    genotypes.append(None)
                    continue
                check_needs(study, ["EA", "NEA"], op_name=f"viz.plot_stacked (ld_vcf of {name})")
                if str(vcf) not in cache:
                    cache[str(vcf)] = read_vcf_region(vcf, region_tuple, species=self.species, log=self.log)
                genotypes.append(cache[str(vcf)])
            kwargs["genotypes"] = genotypes
        if show_genes:
            from gwaslab_agent.sumstats.viz_data import region_genes

            kwargs["genes"] = region_genes(region_tuple, gtf, build, log=self.log, verbose=verbose, species=self.species)
        if show_recombination:
            kwargs["recombination"] = self.studies[0]._region_recombination(region_tuple, build, verbose)
        if pipcs is not None:
            kwargs["pipcs"] = pipcs if isinstance(pipcs, pd.DataFrame) else read_delimited(pipcs, sep="\t")
        return kwargs

    @op(group="viz", input="multi", n_inputs=">=2", output="figure", needs=["CHR", "POS"], topic="plot_effect",
        see_also="plot_genome")
    def plot_lead_overlap(
        self,
        *,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
        style_overrides: Optional[Dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> "Figure":
        """UpSet plot of the lead loci shared by the studies.

Each study's lead variants are found as by ``get_lead`` (most significant variant of each
cluster of variants with P < ``sig_level``). Leads of all studies are then merged into
loci by position: on one chromosome, a lead more than ``window_kb`` from the previous lead
(of any study) starts a new locus. Each locus is counted once, in the column of the
studies with a lead in it; the bars give the number of loci per column, largest first,
and each study's total number of loci follows its name.

Parameters
----------
sig_level : float
    Genome-wide significance level (P scale) for the lead variants.
window_kb : int
    Distance in kb that separates two loci, for the leads of each study and for merging
    the leads of different studies.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title under the membership matrix (none by default).
ylabel : str, optional
    y-axis title of the intersection-size panel.
style : str
    Theme (``gwaslab`` or a theme YAML file).
style_overrides : dict, optional
    Dotted style keys (``{"upset.color": "#597FBD"}``); see ``docs/reference/viz.md``.
out : Path, optional
    Write the figure to this file (format from the extension).
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The UpSet plot.
"""
        from gwaslab_agent.common.registry import check_needs
        from gwaslab_agent.ops.signals import get_lead
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.lead_overlap import plot_lead_overlap as _plot_lead_overlap
        from gwaslab_agent.viz.themes import resolve_style

        leads = {}
        for name, study in zip(self.names, self.studies):
            check_needs(study, ["CHR", "POS"], op_name=f"viz.plot_lead_overlap (study {name})")
            leads[name] = get_lead(study.data, sig_level=sig_level, window_kb=window_kb, log=self.log)
            self.log.write(f" -{name}: {len(leads[name])} lead variants", verbose=verbose)
        st = resolve_style(style, style_overrides)
        fig = _plot_lead_overlap(leads, window_kb=window_kb, studies=list(self.names), style=st)
        label_figure(fig, st, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            save_figure(fig, out, st)
        return fig

    @op(group="viz", input="multi", n_inputs=">=2", output="figure", needs=["SNPID"], topic="plot_effect")
    def plot_effect_multi(
        self,
        *,
        variant_ids: Optional[List[str]] = None,
        label: Optional[str] = None,
        side_panels: bool = True,
        order: Literal["position", "given", "effect", "p"] = "position",
        group: Optional[str] = None,
        size: Optional[str] = None,
        shape: Optional[str] = None,
        title: Optional[str] = None, xlabel: Optional[str] = None, ylabel: Optional[str] = None,
        style: str = "gwaslab",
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
order : {"position", "given", "effect", "p"}
    Variant order from the top: genome position; the order of ``variant_ids``; largest
    |BETA| first; smallest P first (over the studies of a variant).
group : str, optional
    Column grouping the variants (e.g. ``GENENAME`` or a locus column); each group gets
    a bold heading, groups in the order of their first variant.
size : str, optional
    Per-study numeric column without the study suffix (e.g. ``N``) mapped to marker area.
shape : str, optional
    Column (per study, or shared such as ``GENENAME``) mapped to marker shape.
title : str, optional
    Figure title, above the plot at the left.
xlabel : str, optional
    x-axis title, replacing the plot's own.
ylabel : str, optional
    y-axis title of the main panels (the last line of a study-name title).
style : str
    Theme (``gwaslab`` or a theme YAML file).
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
        from gwaslab_agent.ops.merge import select_variants, to_long
        from gwaslab_agent.viz.layout.save import save_figure
        from gwaslab_agent.viz.layout.titles import label_figure
        from gwaslab_agent.viz.plots.effect import plot_effect as _plot_effect
        from gwaslab_agent.viz.themes import resolve_style

        long = to_long(self.data, names=self.names)
        for col in {group, size, shape} - {None} - set(long.columns):  # columns added after merging
            if col in self.data.columns:
                long[col] = long["SNPID"].map(self.data.drop_duplicates("SNPID").set_index("SNPID")[col])
        if variant_ids is not None:
            long = select_variants(long, variant_ids)
        st = resolve_style(style, style_overrides)
        fig = _plot_effect(long, label=label or "SNPID", hue="STUDY", side_panels=side_panels, order=order,
                           ids=variant_ids, group=group, size=size, shape=shape, style=st)
        label_figure(fig, st, title=title, xlabel=xlabel, ylabel=ylabel)
        if out is not None:
            save_figure(fig, out, st)
        return fig
