"""Build STROBE-MR evidence tables from study metadata and staged MR results."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import scipy

from gwaslab_agent.common.version import gwaslab_info
from gwaslab_agent.io.formats.tabular import read_delimited

if TYPE_CHECKING:
    from gwaslab_agent.analysis.two_sample_mr import MRTrait


# Leaf items in Table 2 of Skrivankova et al. (2021), doi:10.1001/jama.2021.18236.
_ITEMS = (
    ("1", "Title and abstract"),
    ("2", "Background"),
    ("3", "Objectives"),
    ("4a", "Design, setting and data sources"),
    ("4b", "Eligibility and study size"),
    ("4c", "Variant measurement, quality control and selection"),
    ("4d", "Phenotype measurement and definitions"),
    ("4e", "Ethics and consent"),
    ("5", "Instrumental variable assumptions"),
    ("6a", "Phenotype scales, units and models"),
    ("6b", "Variant handling and weights"),
    ("6c", "MR estimators and covariate adjustment"),
    ("6d", "Missing data"),
    ("6e", "Multiple testing"),
    ("7", "Methods for assessing assumptions"),
    ("8", "Sensitivity and additional analysis methods"),
    ("9a", "Software and run settings"),
    ("9b", "Preregistration"),
    ("10a", "Participant flow and exclusions"),
    ("10b", "Phenotype summary statistics"),
    ("10c", "Heterogeneity in source GWAS meta-analyses"),
    ("10d.i", "Transferability of variant–exposure associations"),
    ("10d.ii", "Participant overlap"),
    ("11a", "Variant associations with exposure and outcome"),
    ("11b", "MR estimates and uncertainty"),
    ("11c", "Absolute risk"),
    ("11d", "Main results figures"),
    ("12a", "Validity of the assumptions"),
    ("12b", "Additional diagnostics"),
    ("13a", "Sensitivity to assumption violations"),
    ("13b", "Other sensitivity results"),
    ("13c", "Directionality"),
    ("13d", "Comparison with non-MR estimates"),
    ("13e", "Sensitivity analysis figures"),
    ("14", "Key findings in relation to objectives"),
    ("15", "Limitations, bias and precision"),
    ("16a", "Interpretation in context"),
    ("16b", "Mechanisms"),
    ("16c", "Clinical or policy relevance"),
    ("17", "Generalizability"),
    ("18", "Funding"),
    ("19", "Access to data and code"),
    ("20", "Conflicts of interest"),
)
_COLUMNS = ("item_id", "topic", "status", "evidence", "source", "manuscript_page", "manuscript_excerpt")
_INSTRUMENT_COLUMNS = (
    "SNPID", "EA", "NEA", "BETA_1", "SE_1", "EAF_1", "N_1", "P_1",
    "BETA_2", "SE_2", "EAF_2", "N_2", "P_2", "F",
)


def _known(*values: object) -> str:
    for value in values:
        if isinstance(value, str) and value.strip().lower() not in ("", "unknown", "unchecked", "na", "n/a", "nan"):
            return value.strip()
        if isinstance(value, (int, float, np.number)) and np.isfinite(value):
            return str(value)
    return ""


def _study_evidence(traits: tuple[MRTrait, MRTrait], metadata: tuple[dict, dict], retained: pd.DataFrame):
    design, phenotype, sizes, scales = [], [], [], []
    for i, (role, trait, meta) in enumerate(zip(("Exposure", "Outcome"), traits, metadata, strict=True), 1):
        gl = meta.get("gwaslab") or {}
        ssf_samples = meta.get("samples") or {}
        samples = gl.get("samples") or {}
        ancestry = _known(ssf_samples.get("sample_ancestry"), gl.get("ancestry"))
        inferred = _known(gl.get("inferred_ancestry"))
        gwas_id = _known(meta.get("gwas_id"))
        label = f"{role} study label={trait.name}"
        facts = [label]
        study_name = _known(gl.get("study_name"))
        if study_name and study_name not in (trait.name, "Sumstats1", "Study_1"):
            facts.append(f"recorded GWAS name={study_name}")
        if gwas_id:
            facts.append(f"GWAS ID={gwas_id}")
        if ancestry:
            facts.append(f"reported ancestry={ancestry}")
        if inferred:
            facts.append(f"recorded inferred ancestry={inferred}")
        design.append(", ".join(facts))
        trait_label = _known(meta.get("trait_description"), gl.get("trait"))
        if trait_label:
            phenotype.append(f"{role} recorded phenotype={trait_label}")

        total = _known(ssf_samples.get("sample_size"), samples.get("sample_size"))
        sizes_for_study = []
        if total:
            sizes_for_study.append(f"metadata GWAS N={total}")
        if trait.n is not None:
            sizes_for_study.append(f"per-SNP N override={trait.n}")
        if trait.binary and trait.cases is not None and trait.controls is not None:
            sizes_for_study.append(f"supplied cases={trait.cases}, controls={trait.controls}")
        n = retained[f"N_{i}"].dropna()
        if len(n):
            sizes_for_study.append(f"effective per-SNP N range={n.min():g}–{n.max():g} ({len(n)}/{len(retained)} available)")
        if sizes_for_study:
            sizes.append(f"{role} " + ", ".join(sizes_for_study))

        rsq = "liability R² requested" if trait.binary else "quantitative R² requested"
        if trait.binary and trait.prevalence is not None:
            rsq += f", supplied population prevalence={trait.prevalence:g}"
        scales.append(f"{role} {rsq}")
    return design, phenotype, sizes, scales


def _statistics(table: pd.DataFrame, fields: tuple[str, ...], *, required: tuple[str, ...]) -> list[str]:
    """Format finite estimates without mistaking placeholder rows for results."""
    if table.empty:
        return []
    numeric = table[list(required)].apply(pd.to_numeric, errors="coerce")
    return [
        ", ".join(f"{field}={value or 'NA'}" for field, value in zip(fields, row, strict=True))
        for row in table.loc[np.isfinite(numeric).all(axis=1), list(fields)].itertuples(index=False, name=None)
    ]


def _result_evidence(tables: dict[str, pd.DataFrame], retained: pd.DataFrame, prepared_count: int):
    evidence = {}
    estimates = _statistics(tables["mr"], ("method", "nsnp", "b", "se", "pval"), required=("b",))
    if estimates:
        evidence["11b"] = ("partial", "Stored GWAS effect scale. " + " | ".join(estimates), "mr")
    q = _statistics(tables["heterogeneity"], ("method", "Q", "Q_df", "Q_pval"), required=("Q",))
    if q:
        evidence["12b"] = ("recorded", " | ".join(q), "heterogeneity")
    egger = _statistics(tables["pleiotropy"], ("egger_intercept", "se", "pval"),
                       required=("egger_intercept", "pval"))
    loo = tables["leaveoneout"]
    loo = loo.loc[loo["SNP"].isin(retained["SNPID"])]
    loo_n = int(np.isfinite(pd.to_numeric(loo["b"], errors="coerce")).sum())
    diagnostics = []
    diagnostic_sources = []
    if q:
        diagnostics.append("Cochran Q")
        diagnostic_sources.append("heterogeneity")
    if egger:
        diagnostics.append("MR-Egger intercept")
        diagnostic_sources.append("pleiotropy")
        evidence["13a"] = ("partial", "MR-Egger intercept. " + " | ".join(egger), "pleiotropy")
    if diagnostics:
        source = ", ".join(diagnostic_sources)
        evidence["7"] = ("partial", " and ".join(diagnostics), source)
        evidence["12a"] = ("partial", "Available diagnostics include " + " and ".join(diagnostics),
                           source)
    sensitivity = []
    if len(estimates) > 1:
        sensitivity.append(f"{len(estimates)} estimator results")
    if loo_n:
        sensitivity.append(f"{loo_n} leave-one-out estimates (one omitted SNP per row)")
        evidence["13b"] = ("partial", sensitivity[-1], "leaveoneout")
    if sensitivity:
        evidence["8"] = ("partial", ", ".join(sensitivity), "mr, leaveoneout")

    direction = tables["directionality"].iloc[0]
    details = ", ".join(f"{col}={direction[col] or 'NA'}" for col in (
        "snp_r2.exposure", "snp_r2.outcome", "correct_causal_direction", "steiger_pval",
    ))
    evidence["13c"] = ("recorded" if _known(direction["steiger_pval"]) else "partial",
                       f"Steiger test on {prepared_count} prepared SNPs. {details}", "directionality")
    return evidence


def strobe_mr_tables(
    pair: pd.DataFrame, staging: dict[str, Path], *, traits: tuple[MRTrait, MRTrait], metadata: tuple[dict, dict],
    counts: dict[str, int], instruments: Path | pd.DataFrame | None, f_check: float, methods: list[str],
    backend: str, r_versions: dict[str, str | None], seed: int | None = None,
) -> dict[str, pd.DataFrame]:
    tables = {key: read_delimited(staging[key], sep=",", dtype=str, keep_default_na=False)
              for key in ("mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality")}
    retained = pair
    if backend == "R":
        retained = pair.loc[pair["SNPID"].isin(tables["singlesnp"]["SNP"])]
    retained = retained[list(_INSTRUMENT_COLUMNS)]

    evidence = _result_evidence(tables, retained, len(pair))
    if instruments is None:
        selection = "all merged rows"
    elif isinstance(instruments, pd.DataFrame):
        selection = "IDs in the supplied DataFrame"
    else:
        selection = f"IDs in {Path(instruments).name}"
    filtering = (
        f"{counts['input']} merged rows and {counts['candidates']} candidate rows ({selection}). "
        f"Excluded {counts['invalid']} unpaired/invalid rows, {counts['weak_or_unavailable']} rows failing "
        f"F > {f_check:g} or with unavailable strength, and {counts['duplicate']} eligible duplicate rows. "
        f"Prepared {len(pair)} SNPs. The {backend} single-SNP results represent {len(retained)} SNPs."
    )
    design, phenotype, sizes, scales = _study_evidence(traits, metadata, retained)
    study_source = "MR run arguments, input study metadata, strobe_mr_instruments"
    evidence["4a"] = ("partial", "Two-sample MR. " + " | ".join(design), "MR input labels and study metadata")
    if sizes:
        evidence["4b"] = ("partial", " | ".join(sizes), study_source)
    evidence["4c"] = ("partial", filtering, "MR instrument preparation, singlesnp")
    if phenotype:
        evidence["4d"] = ("partial", " | ".join(phenotype), "Input study metadata")
    strength_model = "logit liability-scale R²" if traits[0].binary else "unit-variance quantitative phenotype"
    evidence["6a"] = ("partial", " | ".join(scales) + f". Exposure F assumes {strength_model}.", "MR run arguments")
    evidence["6b"] = ("partial", f"Exposure F > {f_check:g}. The instrument table gives F for {len(retained)} SNPs.",
                       "MR instrument preparation, strobe_mr_instruments")
    evidence["6c"] = ("partial", "Estimator IDs passed to the backend include " + ", ".join(methods),
                       "MR run arguments, mr")
    evidence["6d"] = ("partial", "MR excludes rows with missing or invalid paired effects, SEs, alleles or "
                       "unavailable exposure strength.", "MR instrument preparation")
    versions = {"GWASLab": gwaslab_info()["version"], "NumPy": np.__version__, "SciPy": scipy.__version__, **r_versions}
    software = ", ".join(f"{name} {version or '(version unavailable)'}" for name, version in versions.items())
    seed_info = f" Bootstrap seed={seed}." if seed is not None else ""
    evidence["9a"] = ("recorded" if all(versions.values()) else "partial",
                       f"{software}. Backend={backend}, F > {f_check:g}, methods={', '.join(methods)}.{seed_info}",
                       "Runtime versions and MR run arguments")
    if len(retained):
        evidence["11a"] = ("partial", f"{len(retained)} retained SNPs with aligned alleles and paired "
                            "association statistics on the stored GWAS scales.", "strobe_mr_instruments")
    checklist = pd.DataFrame(
        [(key, topic, *evidence.get(key, ("needs_input", "", "")), "", "") for key, topic in _ITEMS],
        columns=_COLUMNS,
    )
    return {"strobe_mr": checklist, "strobe_mr_instruments": retained}
