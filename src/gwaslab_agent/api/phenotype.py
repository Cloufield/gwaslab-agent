"""File-oriented entry points for individual-level phenotype processing."""

from pathlib import Path
from typing import Any, Literal

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.registry import op, record_citation
from gwaslab_agent.io.samples import write_sample_tables
from gwaslab_agent.phenotype import Phenotype, PhenotypeStudy


def _with_external_pcs(ph, pcs, pc_fields):
    if pcs is None and pc_fields is None:
        return ph
    if pcs is None or not pc_fields or len(set(pc_fields)) != len(pc_fields):
        raise UsageError("Supply both pcs and distinct pc_fields for external genetic PCs")
    return ph.add_covariates(pcs, fields=dict.fromkeys(pc_fields, "quantitative"))


@op(group="phenotype", name="qc", input="none", output="table", topic="phenotype")
def summarize_phenotypes(
    data: Path,
    *,
    traits: dict[str, str],
    covariates: dict[str, str] | None = None,
    missing: dict[str, list] | None = None,
    binary_labels: dict[str, list] | None = None,
):
    """Summarize observed values, missingness and distributions by phenotype field.

    Parameters
    ----------
    data : Path
        Keyed sample table with IID and optional FID.
    traits : dict
        Trait names mapped to quantitative or binary.
    covariates : dict, optional
        Covariate names mapped to quantitative or categorical.
    missing : dict, optional
        Additional missing codes by field.
    binary_labels : dict, optional
        Control and case labels in that order for each binary trait.

    Returns
    -------
    DataFrame
        Field summaries on the input cohort.
    """
    if not traits and not covariates:
        raise UsageError("Declare at least one field to summarize")
    return Phenotype(
        data, traits=traits, covariates=covariates, missing=missing, binary_labels=binary_labels
    ).qc()


@op(group="phenotype", input="none", output="files", topic="phenotype", cite_when={"beasley2009": "transform=\"int\" (rank-based inverse normal transformation)", "tobin2005": "a medication adjustment rule"})
def prepare_gwas(
    data: Path,
    *,
    trait: str,
    out: Path,
    kind: Literal["quantitative", "binary"] = "quantitative",
    covariates: dict[str, str] | None = None,
    adjust: list[str] | None = None,
    pcs: Path | None = None,
    pc_fields: list[str] | None = None,
    samples: Path | None = None,
    medication: dict[str, object] | None = None,
    residualize: bool = False,
    transform: Literal["zscore", "int"] | None = None,
    group: str | None = None,
    missing: dict[str, list] | None = None,
    binary_labels: dict[str, list] | None = None,
):
    """Prepare one GWAS outcome and export aligned PLINK 2 sample files.

    Parameters
    ----------
    data : Path
        Keyed cohort table with the outcome and declared covariates.
    trait : str
        Outcome column in the cohort table.
    out : Path
        Directory for phenotype.tsv, covariates.tsv, keep.tsv and report.tsv.
    kind : str
        Quantitative or binary outcome.
    covariates : dict, optional
        Available columns mapped to quantitative or categorical, including treatment status.
    adjust : list of str, optional
        Adjustment columns to require and export. Also used for residualization.
    pcs : Path, optional
        Separate keyed genetic PC table or PLINK eigenvec file.
    pc_fields : list of str, optional
        Columns to import from pcs. Name them in adjust to export them.
    samples : Path, optional
        Genotype sample table to intersect with the cohort before fitting.
    medication : dict, optional
        Treatment rule with field and method, optional labels [untreated, treated],
        and value for add or divide. Applied before sample selection.
    residualize : bool
        Regress the selected outcome on the adjustment columns with an intercept.
    transform : str, optional
        Apply zscore or int on the final sample, after any residualization.
    group : str, optional
        Categorical covariate defining separate fits and transforms. Include its
        name in adjust to export it as a downstream covariate.
    missing : dict, optional
        Additional missing codes by field.
    binary_labels : dict, optional
        Control and case labels in that order for the outcome.

    Returns
    -------
    dict
        Named output paths. The report includes the ordered processing history.
    """
    adjust = list(adjust or [])
    if len(adjust) != len(set(adjust)):
        raise UsageError("adjust requires distinct covariate names")
    if group is not None and not (residualize or transform):
        raise UsageError("group requires residualize or transform")
    if group is not None and (covariates or {}).get(group) != "categorical":
        raise UsageError("Declare the grouping field as a categorical covariate")
    ph = Phenotype(
        data, traits={trait: kind}, covariates=covariates, missing=missing, binary_labels=binary_labels
    )
    ph = _with_external_pcs(ph, pcs, pc_fields)
    current = trait
    if medication is not None:
        if (
            not isinstance(medication, dict)
            or not {"field", "method"} <= medication.keys()
            or (medication.keys() - {"field", "method", "value", "labels"})
        ):
            raise UsageError("medication requires field and method and accepts value and labels")
        options = medication.copy()
        flag = options.pop("field")
        if not isinstance(flag, str):
            raise UsageError("medication.field must name a treatment-status column")
        derived = current + "_adj"
        record_citation("tobin2005")
        ph = ph.adjust_medication(current, medication=flag, out=derived, **options)
        current = derived
    required = [*adjust, group] if group is not None and group not in adjust else adjust
    ph = ph.select_samples(trait=current, covariates=required, samples=samples)
    if residualize:
        derived = current + "_resid"
        ph = ph.residualize(current, covariates=[c for c in adjust if c != group], group=group, out=derived)
        current = derived
    if transform == "int":
        record_citation("beasley2009")
    if transform:
        derived = current + "_" + transform
        ph = ph.transform(current, method=transform, group=group, out=derived)
        current = derived
    return ph.export_gwas(out, trait=current, covariates=adjust, include_history=True)


@op(group="phenotype", name="pca", input="none", output="files", topic="phenotype", cite=("jolliffe2016",))
def phenotype_pca(
    data: Path,
    *,
    fields: list[str],
    out: Path,
    components: int | None = None,
    missing: dict[str, list] | None = None,
):
    """Compute PCs of quantitative phenotypes on their joint complete sample.

    Parameters
    ----------
    data : Path
        Keyed cohort table.
    fields : list of str
        Distinct quantitative traits in matrix column order.
    out : Path
        Directory for scores.tsv, loadings.tsv, variance.tsv and scaling.tsv.
    components : int, optional
        Number of PCs, up to the numerical rank.
    missing : dict, optional
        Additional missing codes by trait.

    Returns
    -------
    dict
        Named paths, with sample keys in scores and trait names in loadings.
    """
    ph = Phenotype(data, traits=dict.fromkeys(fields, "quantitative"), missing=missing)
    result = ph.pca(fields, components=components)
    tables = result._asdict()
    tables["loadings"] = result.loadings.reset_index()
    return write_sample_tables(tables, out)


@op(
    group="phenotype",
    name="plot_pcs",
    input="none",
    output="figure",
    topic="phenotype",
    see_also="plot_other",
)
def plot_phenotype_pcs(
    data: Path,
    *,
    pca: Path,
    x: str = "PC1",
    y: str = "PC2",
    group: str | None = None,
    style: str = "gwaslab",
    style_overrides: dict[str, Any] | None = None,
    title: str | None = None,
    xlabel: str | None = None,
    ylabel: str | None = None,
    out: Path | None = None,
):
    """Plot fitted phenotype PC scores with explained variance on each axis.

    Parameters
    ----------
    data : Path
        Keyed cohort table containing any grouping annotation.
    pca : Path
        Output directory from phenotype pca containing scores.tsv and variance.tsv.
    x : str
        Horizontal fitted phenotype PC.
    y : str
        Vertical fitted phenotype PC.
    group : str, optional
        Cohort annotation used to color the samples.
    style : str
        GWASLab figure style.
    style_overrides : dict, optional
        Dotted theme keys overriding the selected style.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis label.
    ylabel : str, optional
        Vertical axis label.
    out : Path, optional
        Save the figure using the resolved theme.

    Returns
    -------
    Figure
        Sample scores colored by group on the chosen axes.
    """
    from gwaslab_agent.api.viz import _finish
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    covariates = {group: "categorical"} if group not in (None, "FID", "IID") else {}
    fig = Phenotype(data, covariates=covariates).plot_pcs(pca, x=x, y=y, group=group, style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="phenotype", input="none", output="figure", topic="phenotype", see_also="plot_other")
def plot_ancestry_pcs(
    data: Path,
    *,
    pcs: Path | None = None,
    x: str = "PC1",
    y: str = "PC2",
    group: str | None = None,
    samples: Path | None = None,
    style: str = "gwaslab",
    style_overrides: dict[str, Any] | None = None,
    title: str | None = None,
    xlabel: str | None = None,
    ylabel: str | None = None,
    out: Path | None = None,
):
    """Plot genetic PC coordinates for the cohort and an optional keyed analysis sample.

    Parameters
    ----------
    data : Path
        Keyed cohort table with the group labels and optionally the PC coordinates.
    pcs : Path, optional
        Separate keyed genetic PC table or PLINK eigenvec file.
    x : str
        Horizontal genetic PC.
    y : str
        Vertical genetic PC.
    group : str, optional
        Cohort annotation used for coloring.
    samples : Path, optional
        Analysis sample keys, for example keep.tsv from prepare-gwas.
    style : str
        GWASLab figure style.
    style_overrides : dict, optional
        Dotted theme keys overriding the selected style.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis label.
    ylabel : str, optional
        Vertical axis label.
    out : Path, optional
        Save the figure using the resolved theme.

    Returns
    -------
    Figure
        Cohort and optional analysis panel on shared axes.
    """
    from gwaslab_agent.api.viz import _finish
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    covariates = {group: "categorical"} if group is not None else {}
    if pcs is None:
        covariates.update(dict.fromkeys((x, y), "quantitative"))
    ph = Phenotype(data, covariates=covariates)
    if pcs is not None:
        ph = _with_external_pcs(ph, pcs, [x, y])
    fig = ph.plot_ancestry_pcs(x=x, y=y, group=group, analysis=samples, style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="phenotype", input="none", output="figure", topic="phenotype", see_also="plot_other")
def plot_covariates(
    data: Path,
    *,
    covariates: dict[str, str],
    fields: list[str],
    group: str | None = None,
    proportions: bool = False,
    missing: dict[str, list] | None = None,
    style: str = "gwaslab",
    style_overrides: dict[str, Any] | None = None,
    title: str | None = None,
    xlabel: str | None = None,
    ylabel: str | None = None,
    out: Path | None = None,
):
    """Plot quantitative covariate distributions and categorical counts or proportions.

    Parameters
    ----------
    data : Path
        Keyed cohort or exported GWAS covariate table.
    covariates : dict
        Columns mapped to quantitative or categorical.
    fields : list of str
        Declared covariates in plot order.
    group : str, optional
        Column used to group the displayed distributions.
    proportions : bool
        Scale categorical counts to fractions within each group.
    missing : dict, optional
        Additional missing codes for declared fields.
    style : str
        GWASLab figure style.
    style_overrides : dict, optional
        Dotted theme keys overriding the selected style.
    title : str, optional
        Figure title.
    xlabel : str, optional
        Horizontal axis label.
    ylabel : str, optional
        Vertical axis label.
    out : Path, optional
        Save the figure using the resolved theme.

    Returns
    -------
    Figure
        One distribution per selected field on the supplied sample.
    """
    from gwaslab_agent.api.viz import _finish
    from gwaslab_agent.viz.themes import resolve_style

    st = resolve_style(style, style_overrides)
    ph = Phenotype(data, covariates=covariates, missing=missing)
    fig = ph.plot_covariates(fields, group=group, proportions=proportions, style=st)
    return _finish(fig, out, st, title=title, xlabel=xlabel, ylabel=ylabel)


@op(group="phenotype", name="assemble", input="none", output="files", topic="phenotype")
def assemble_phenotype(config: Path, *, out: Path):
    """Assemble participant and visit records and export configured GWAS phenotypes.

    Parameters
    ----------
    config : Path
        Study YAML with a roster, measurement table and additional keyed sources.
    out : Path
        Directory for participants, visits, match counts and derived tables.

    Returns
    -------
    dict
        Paths to the assembled tables and their reports.
    """
    return PhenotypeStudy.from_config(config).export(out)
