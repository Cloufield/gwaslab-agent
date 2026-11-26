"""Public sample-level phenotype object for GWAS and PRS preparation."""

import json
from copy import copy
from pathlib import Path

import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.samples import (
    eigenvector_table,
    sample_table,
    write_sample_tables,
)
from gwaslab_agent.io.table import read_table
from gwaslab_agent.ops.phenotype import (
    apply_by_stratum,
    median_center_frame,
    medication_values,
    residualize_frame,
    transform_values,
)
from gwaslab_agent.ops.samples import join_samples
from gwaslab_agent.qc.phenotype import field_qc, key_issues, range_outliers
from gwaslab_agent.schema.phenotype import prepare_fields
from gwaslab_agent.schema.samples import canonical_ids, sample_keys


class Phenotype:
    """One row per sample with declared quantitative/binary traits and covariates."""

    def __init__(self, source, *, traits=None, covariates=None, missing=None, binary_labels=None):
        frame = canonical_ids(sample_table(source)).reset_index(drop=True)
        self.traits = dict(traits or {})
        self.covariates = dict(covariates or {})
        self.data = prepare_fields(frame, self.traits, self.covariates, binary_labels or {}, missing or {})
        self.history = [
            {
                "operation": "load",
                "n": len(frame),
                "binary_labels": dict(binary_labels or {}),
                "missing": dict(missing or {}),
            }
        ]

    @staticmethod
    def check_ids(source):
        """Inspect missing/duplicate keys before constructing an analysis object."""
        return key_issues(sample_table(source))

    def _derive(self, frame, record):
        derived = copy(self)
        derived.data = frame.reset_index(drop=True)
        derived.history = [*self.history, record]
        derived.traits = self.traits.copy()
        derived.covariates = self.covariates.copy()
        return derived

    def qc(self):
        """Return counts, missingness and distribution summaries per field."""
        return field_qc(self.data, {**self.traits, **self.covariates})

    def outliers(self, bounds):
        """Flag observed values outside user-supplied inclusive quantitative ranges."""
        fields = {**self.traits, **self.covariates}
        if any(fields.get(name) != "quantitative" for name in bounds):
            raise InputError("Range checks require quantitative fields")
        return range_outliers(self.data, sample_keys(self.data), bounds)

    def add_covariates(self, source, *, fields, missing=None):
        """Left-align declared covariates or PLINK eigenvectors to this cohort."""
        right = canonical_ids(eigenvector_table(source))
        right = prepare_fields(right, {}, fields, {}, missing or {})
        # Retain the cohort's key even if the external table supplies extra FIDs.
        if "FID" not in self.data and "FID" in right:
            right = right.drop(columns="FID")
        frame = join_samples(self.data, right, list(fields), how="left")
        derived = self._derive(frame, {"operation": "add_covariates", "fields": list(fields)})
        derived.covariates.update(fields)
        return derived

    def select_samples(self, *, trait, covariates=(), samples=None):
        """Align to a genotype sample list and retain complete rows for one outcome."""
        covariates = self._check_selection(trait, covariates)
        frame = self.data
        if samples is not None:
            right = canonical_ids(sample_table(samples))
            frame = join_samples(frame, right, [])
        record = {
            "operation": "select_samples",
            "trait": trait,
            "covariates": covariates,
            "n_input": len(self.data),
            "n_matched": len(frame),
        }
        complete = frame.dropna(subset=[trait, *covariates])
        return self._derive(complete, dict(record, n_complete=len(complete)))

    def _check_selection(self, trait, covariates):
        covariates = list(covariates)
        if (
            trait not in self.traits
            or set(covariates) - self.covariates.keys()
            or len(set(covariates)) != len(covariates)
        ):
            raise InputError("Select a declared trait and distinct declared covariates")
        return covariates

    def _check_derivation(self, field, out):
        if self.traits.get(field, self.covariates.get(field)) != "quantitative":
            raise InputError(f"{field} must be a declared quantitative field")
        if (
            not isinstance(out, str)
            or not out.strip()
            or out in self.data
            or out in {"FID", "#FID", "IID", "#IID"}
        ):
            raise InputError("Specify a new non-ID column name for the derived field")

    def _with_field(self, field, out, values, record):
        derived = self._derive(self.data.assign(**{out: values}), {**record, "source": field, "out": out})
        roles = derived.traits if field in self.traits else derived.covariates
        roles[out] = "quantitative"
        return derived

    def _check_stratum(self, group):
        if (
            group is not None
            and self.covariates.get(group) != "categorical"
            and self.traits.get(group) != "binary"
        ):
            raise InputError("Select a declared categorical covariate or binary trait for the stratum")

    def transform(self, field, *, method="zscore", out, group=None):
        """Derive Z-scores or inverse normal ranks, optionally within each observed stratum."""
        self._check_derivation(field, out)
        self._check_stratum(group)
        values, record = apply_by_stratum(
            self.data, group, lambda part: transform_values(part[field], method)
        )
        return self._with_field(field, out, values, {**record, "operation": "transform", "method": method})

    def median_center(self, fields, *, group, suffix="_centered"):
        """Subtract each trait's within-batch median and append the results to a new Phenotype.

        Parameters
        ----------
        fields : sequence of str
            Distinct declared quantitative traits. Each median uses that trait's observed values.
        group : str
            Categorical covariate identifying the batch. Rows missing a batch retain missing outputs.
        suffix : str, optional
            Suffix for the new quantitative trait names. Source values and sample order are preserved.

        Notes
        -----
        The history records counts and medians per batch and trait. A batch with no
        observations for a trait has a missing median and missing centered values for that trait.
        """
        if isinstance(fields, str) or not pd.api.types.is_list_like(fields):
            raise InputError("Specify a list of quantitative traits to center")
        fields = list(fields)
        if not fields or any(not isinstance(f, str) or self.traits.get(f) != "quantitative" for f in fields):
            raise InputError("Median centering requires declared quantitative traits")
        if len(set(fields)) != len(fields):
            raise InputError("Select distinct traits to center")
        if not isinstance(group, str) or self.covariates.get(group) != "categorical":
            raise InputError("Select a categorical batch covariate")
        if not isinstance(suffix, str) or not suffix.strip():
            raise InputError("Specify a nonempty suffix for centered traits")
        outputs = {field: field + suffix for field in fields}
        for field, out in outputs.items():
            self._check_derivation(field, out)

        centered, record = median_center_frame(self.data, fields, group)
        frame = pd.concat([self.data, centered.rename(columns=outputs)], axis=1)
        derived = self._derive(frame, {**record, "operation": "median_center", "outputs": outputs})
        derived.traits.update(dict.fromkeys(outputs.values(), "quantitative"))
        return derived

    def adjust_medication(self, field, *, medication, method, out, value=None, labels=(0, 1)):
        """Derive a treatment-adjusted quantitative measurement.

        Parameters
        ----------
        field : str
            Measured quantitative phenotype.
        medication : str
            Declared treatment-status column measured at the phenotype visit.
        method : str
            Add a signed offset, divide by a positive factor, or exclude treated
            values using ``add``, ``divide`` or ``exclude``.
        out : str
            New quantitative field.
        value : float, optional
            Study-specific offset or divisor, supplied for add and divide.
        labels : pair
            Untreated and treated labels in the loaded table, in that order.
            Unknown status produces a missing derived value.
        """
        self._check_derivation(field, out)
        if medication == field or medication not in (self.traits.keys() | self.covariates.keys()):
            raise InputError("Select a separate declared medication field")
        values, record = medication_values(self.data[field], self.data[medication], method, value, labels)
        return self._with_field(field, out, values, {**record, "operation": "adjust_medication"})

    def residualize(self, field, *, covariates, out, group=None):
        """Derive raw OLS residuals on complete records, preserving sample keys.

        Parameters
        ----------
        field : str
            Quantitative trait to regress on the adjustment covariates.
        covariates : list of str
            Declared continuous or categorical predictors. The fit includes an
            intercept. Categorical predictors use the first sorted observed level
            as reference. An empty list fits an intercept alone.
        out : str
            New quantitative trait for observed minus fitted values.
        group : str, optional
            Categorical covariate or binary trait defining separate fits.
        """
        self._check_derivation(field, out)
        self._check_stratum(group)
        covariates = self._check_selection(field, covariates)
        if group in covariates:
            raise InputError("Remove the stratifying field from the regression predictors")
        kinds = {name: self.covariates[name] for name in covariates}
        values, record = apply_by_stratum(
            self.data, group, lambda part: residualize_frame(part, field, kinds)
        )
        return self._with_field(
            field, out, values, {**record, "operation": "residualize", "covariates": covariates}
        )

    def pca(self, fields, *, components=None):
        """Fit phenotype PCA on the common complete sample for selected quantitative traits."""
        fields = list(fields)
        if len(set(fields)) != len(fields) or any(self.traits.get(f) != "quantitative" for f in fields):
            raise InputError("PCA requires distinct declared quantitative traits")
        from gwaslab_agent.analysis.phenotype_pca import phenotype_pca

        return phenotype_pca(self.data, fields, components)

    def export_gwas(self, out, *, trait, covariates=(), include_history=False):
        """Export PLINK 2 inputs with 1/2 binary coding and optional JSON history in report.tsv.

        Quantitative covariates are written as stored. Each categorical covariate
        becomes 0/1 indicator columns ``<field>_<level>``, one per non-reference
        level, with the first sorted observed level as reference (the coding used
        by :meth:`residualize`), so PLINK 2, REGENIE and SAIGE fit the same
        covariate model. A missing category is missing in every indicator.
        """
        covariates = self._check_selection(trait, covariates)
        frame = self.data
        if frame.empty or frame[[trait, *covariates]].isna().any().any():
            raise InputError("GWAS export requires a nonempty complete sample; use select_samples first")
        keys = sample_keys(frame)
        header = {keys[0]: "#" + keys[0]}
        keep = frame[keys].rename(columns=header)
        pheno = keep.assign(**{trait: frame[trait]})
        report = {"TRAIT": trait, "N": len(frame)}
        if include_history:
            report["HISTORY"] = json.dumps(self.history, default=str, ensure_ascii=False)
        selections = [r for r in self.history if r["operation"] == "select_samples"]
        if selections:
            last = selections[-1]
            report.update(N_INPUT=last["n_input"], N_MATCHED=last["n_matched"], N_COMPLETE=last["n_complete"])
        if self.traits[trait] == "binary":
            report.update(N_CASE=int(frame[trait].sum()), N_CONTROL=int((frame[trait] == 0).sum()))
            pheno[trait] = frame[trait] + 1
        tables = {
            "phenotype": pheno,
            "covariates": _covariate_design(frame, keys, covariates, self.covariates).rename(columns=header),
            "keep": keep,
            "report": pd.DataFrame([report]),
        }
        return write_sample_tables(tables, out)

    def plot_ancestry_pcs(self, *, x="PC1", y="PC2", group=None, analysis=None, style="gwaslab",
                          style_overrides=None, out=None, title=None, xlabel=None, ylabel=None):
        """Compare keyed ancestry PC coordinates in the cohort and an optional analysis sample.

        ``style`` / ``style_overrides`` set the theme; ``title``, ``xlabel`` and ``ylabel``
        replace the figure and axis titles; ``out`` saves the figure with the theme's
        ``save.*`` settings. Returns the figure.
        """
        from gwaslab_agent.viz.plots.phenotype import finish_figure, pc_scatter
        from gwaslab_agent.viz.themes import resolve_style

        style = resolve_style(style, style_overrides)

        for name in (x, y):
            if self.covariates.get(name) != "quantitative":
                raise InputError(f"Declare {name} as a quantitative covariate")
        panels = [("Cohort", self.data)]
        if analysis is not None:
            right = (
                analysis.data if isinstance(analysis, Phenotype) else canonical_ids(sample_table(analysis))
            )
            subset = join_samples(self.data, right, [])
            if len(subset) != len(right):
                raise InputError("Analysis sample includes keys outside the cohort")
            panels.append(("Analysis", subset))
        fig = pc_scatter(panels, x, y, group, style)
        return finish_figure(fig, style, out=out, title=title, xlabel=xlabel, ylabel=ylabel)

    def plot_pcs(self, pca, *, x="PC1", y="PC2", group=None, style="gwaslab", style_overrides=None, out=None,
                 title=None, xlabel=None, ylabel=None):
        """Plot phenotype scores from a pca() result or exported PCA directory.

        Color points by a cohort annotation matched on sample keys. Axis labels
        report the fraction of total standardized trait variance explained.
        ``style`` / ``style_overrides`` set the theme; ``title``, ``xlabel`` and ``ylabel``
        replace the figure and axis titles; ``out`` saves the figure with the theme's
        ``save.*`` settings. Returns the figure.
        """
        from gwaslab_agent.analysis.phenotype_pca import PhenotypePCA
        from gwaslab_agent.viz.plots.phenotype import finish_figure, pc_scatter
        from gwaslab_agent.viz.themes import resolve_style

        style = resolve_style(style, style_overrides)

        if isinstance(pca, PhenotypePCA):
            scores, variance = pca.scores, pca.variance
        else:
            scores = canonical_ids(sample_table(Path(pca) / "scores.tsv"))
            variance = read_table(Path(pca) / "variance.tsv")
        if not {"PC", "FRACTION"} <= set(variance) or variance.PC.duplicated().any():
            raise InputError("PCA variance requires one FRACTION per PC")
        fractions = variance.set_index("PC")["FRACTION"]
        if x == y or any(pc not in scores or pc not in fractions.index for pc in (x, y)):
            raise InputError("Select two different fitted phenotype PCs")
        explained = pd.to_numeric(fractions.loc[[x, y]], errors="coerce")
        if not explained.between(0, 1).all():
            raise InputError("PCA variance fractions must be between zero and one")
        keys = sample_keys(self.data)
        if group is not None and (group not in self.data or group in (x, y)):
            raise InputError("Select a cohort grouping field distinct from the PC axes")
        if group is not None and group not in keys:
            keys.append(group)
        annotations = self.data[keys]
        axes = {x: "quantitative", y: "quantitative"}
        coords = prepare_fields(scores[[*sample_keys(scores), x, y]].copy(), axes, {}, {}, {})
        if coords[[x, y]].isna().any().any():
            raise InputError("Fitted phenotype PC scores must be complete")
        frame = join_samples(annotations, coords, [x, y], how="left")
        if frame[x].count() != len(coords):
            raise InputError("PCA scores include sample keys outside the cohort")
        labels = [f"{pc} ({explained[pc]:.2%})" for pc in (x, y)]
        fig = pc_scatter([("Phenotype PCA", frame)], x, y, group, style, axis_labels=labels)
        return finish_figure(fig, style, out=out, title=title, xlabel=xlabel, ylabel=ylabel)

    def plot_covariates(self, fields, *, group=None, proportions=False, style="gwaslab", style_overrides=None,
                        out=None, title=None, xlabel=None, ylabel=None):
        """Draw continuous distributions and categorical counts for the current sample.

        ``style`` / ``style_overrides`` set the theme; ``title``, ``xlabel`` and ``ylabel``
        replace the figure and axis titles; ``out`` saves the figure with the theme's
        ``save.*`` settings. Returns the figure.
        """
        from gwaslab_agent.viz.plots.phenotype import (
            covariate_distributions,
            finish_figure,
        )
        from gwaslab_agent.viz.themes import resolve_style

        fields = list(fields)
        if not fields or set(fields) - self.covariates.keys():
            raise InputError("Select declared covariates to plot")
        style = resolve_style(style, style_overrides)
        fig = covariate_distributions(self.data, {f: self.covariates[f] for f in fields}, group, style, proportions)
        return finish_figure(fig, style, out=out, title=title, xlabel=xlabel, ylabel=ylabel)

    def plot_missingness(self, fields, *, group=None, style="gwaslab", style_overrides=None, out=None, title=None,
                         xlabel=None, ylabel=None):
        """Plot missing fractions with missing and total counts in each group.

        ``style`` / ``style_overrides`` set the theme; ``title``, ``xlabel`` and ``ylabel``
        replace the figure and axis titles; ``out`` saves the figure with the theme's
        ``save.*`` settings. Returns the figure.
        """
        from gwaslab_agent.qc.phenotype import missing_by_group
        from gwaslab_agent.viz.plots.phenotype import covariate_heatmap, finish_figure
        from gwaslab_agent.viz.themes import resolve_style

        fields = list(fields)
        if not fields or set(fields) - (self.traits.keys() | self.covariates.keys()):
            raise InputError("Select declared fields for missingness")
        if group is not None and group not in self.data:
            raise InputError(f"Unknown grouping field {group}")
        missing, totals = missing_by_group(self.data, fields, group)
        annotations = missing.astype(str).add("/").add(totals.astype(str), axis=0)
        style = resolve_style(style, style_overrides)
        fig = covariate_heatmap(
            missing.div(totals, axis=0), annotations, scale=(0, 1), label="Missing fraction", style=style
        )
        return finish_figure(fig, style, out=out, title=title, xlabel=xlabel, ylabel=ylabel)

    def plot_correlation(self, fields, *, style="gwaslab", style_overrides=None, out=None, title=None, xlabel=None,
                         ylabel=None):
        """Plot Pearson correlation and the pairwise complete count for quantitative fields.

        ``style`` / ``style_overrides`` set the theme; ``title``, ``xlabel`` and ``ylabel``
        replace the figure and axis titles; ``out`` saves the figure with the theme's
        ``save.*`` settings. Returns the figure.
        """
        from gwaslab_agent.qc.phenotype import pairwise_correlation
        from gwaslab_agent.viz.plots.phenotype import covariate_heatmap, finish_figure
        from gwaslab_agent.viz.themes import resolve_style

        fields = list(fields)
        declared = {**self.traits, **self.covariates}
        if len(set(fields)) < 2 or any(declared.get(f) != "quantitative" for f in fields):
            raise InputError("Select at least two quantitative fields for correlation")
        correlations, counts = pairwise_correlation(self.data, fields)
        annotations = correlations.map(lambda r: "NA" if pd.isna(r) else f"{r:.2f}")
        annotations = annotations + "\nN=" + counts.astype(str)
        style = resolve_style(style, style_overrides)
        fig = covariate_heatmap(correlations, annotations, scale=(-1, 1), label="Pearson r", style=style)
        return finish_figure(fig, style, out=out, title=title, xlabel=xlabel, ylabel=ylabel)


def _covariate_design(frame, keys, covariates, kinds):
    """Sample keys plus covariates, with categorical fields as reference-coded 0/1 indicators."""
    columns = {key: frame[key] for key in keys}
    for name in covariates:
        if kinds.get(name) != "categorical":
            columns[name] = frame[name]
            continue
        values = frame[name]
        for level in sorted(values.dropna().unique())[1:]:
            label = f"{name}_{level}"
            if label in columns or label in covariates:
                raise InputError(f"Indicator column {label} clashes with an existing field")
            columns[label] = values.eq(level).astype("Int64").mask(values.isna())
    return pd.DataFrame(columns, index=frame.index)
