# Docs rewrite list

Every page is written fresh from the current ops (`gwaslab-agent describe`, docstrings, running
the code), not migrated. Old pages are deleted once all pages that replace them are done;
inbound links move to the new page at the same time.

## Principles

1. **Explain every step.** Each guide says how the op works, step by step: which rows it
   changes, removes or flags, which STATUS digit it sets, the formula and its reference,
   and the log line each step prints. Audit the op first (contract, logic, maths, edge
   cases, parameters); the audit result becomes the page. Errors found go to `LOG.md`.
2. **Two readers: people and agents.** The docs are for people; the agent skill
   (`plugins/gwaslab-agent/skills/gwaslab/`) is for agents. Facts have one source (manifest +
   guide) so the two cannot drift; how each is rendered is decided per reader.
   Open: how the skill is built from the guides (see below).

Order: what a new user meets first. Status: ✅ done · ⬜ to do.

## Get started

| | Page | Content | Replaces |
|---|---|---|---|
| ✅ | `get-started/install.md` | pip/uv/conda, extras, check | `index.md` (install part) |
| ✅ | `get-started/agents.md` | skill install, CLI contract | — |
| ⬜ | `get-started/quickstart.md` | load → check → harmonize → leads → plot, CLI and Python side by side, sample data | `tutorial_v4.md` |
| ⬜ | `get-started/cli.md` | ops, GSF between steps, JSON result, exit codes, `--dry-run`, `describe` | `CLI.md`, `CLIWorkflowExamples.md` |

## Concepts (`docs_build/templates/concept.md`)

| | Page | Content | Replaces |
|---|---|---|---|
| ⬜ | `concepts/sumstats.md` | `Sumstats`, `data`, `meta`, ops modify in place, `copy()` | `SumstatsObject.md` |
| ⬜ | `concepts/reserved-headers.md` | standard columns and their meaning | `reserved_header.md` |
| ⬜ | `concepts/status-codes.md` | the hex-field code (ARCHITECTURE §3 `schema/status`), `decode`, `filter_status`, presets, legacy and hm_code conversion; write after §8 step 18 | `StatusCode.md` (rewritten for the field code 2026-11-18; its generated tables move with it) |
| ⬜ | `concepts/gsf.md` | parquet + meta + history | `GSF_Format.md` |
| ⬜ | `concepts/ops-and-pipelines.md` | op = CLI = Python; pipelines, checkpoints, `io.history --as-pipeline` | — |
| ⬜ | `concepts/study-metadata.md` | species, build, ancestry, trait from meta (design goal 12) | `ChromosomeHandling.md` |
| ⬜ | `concepts/logging.md` | log, `verbose`, `--log` | `Logging.md` |

## Guides (`docs_build/templates/guide.md`)

The ops each page explains are in its front matter once written, before that in
`docs_build/op_owners.yaml`; `gwaslab-agent dev docs --check` fails unless every op has one page.

| | Stage | Page | Replaces |
|---|---|---|---|
| ✅ | load-save | `load.md` | `Format.md` (load part) |
| ✅ | load-save | `save.md` | `Format.md` (save part), `Pickle.md`, `Conversion.md` |
| ✅ | load-save | `multiple-studies.md` | — |
| ⬜ | load-save | `annotation-files.md` | `GTF.md` |
| ✅ | qc | `basic-check.md` | `Standardization.md` (summary) |
| ⬜ | qc | `fix-columns.md` | `Standardization.md` |
| ⬜ | qc | `sanity-and-duplicates.md` | `QC&Filtering.md` (QC part) |
| ⬜ | qc | `fill-data.md` | `Conversion.md` (stats part) |
| ⬜ | qc | `qc-report.md` | `QC_Report.md` |
| ⬜ | harmonize | `harmonize.md` | `Harmonization.md`, `HarmoniserComparison.md` |
| ⬜ | harmonize | `rsid-and-position.md` | `AssignrsID.md`, `AssignCHRPOS.md` |
| ⬜ | harmonize | `liftover.md` | `LiftOver.md` |
| ⬜ | harmonize | `genome-build.md` | `InferBuild.md` |
| ⬜ | harmonize | `allele-frequency.md` | `InferAF.md`, `AlleleFrequency.md` |
| ⬜ | harmonize | `ancestry.md` | `InferAncestry.md` |
| ⬜ | harmonize | `align-to-template.md` | — |
| ⬜ | loci | `filter.md` | `QC&Filtering.md` (filter part), `HLA.md`, `Hapmap3.md` |
| ✅ | loci | `lead-variants.md` | `ExtractLead.md` |
| ⬜ | loci | `novel-loci.md` | `ExtractNovel.md`, `GWASCatalogAPI.md` |
| ⬜ | loci | `clumping.md` | `Clumping.md` |
| ⬜ | loci | `ld-proxies.md` | `LDProxy.md` |
| ⬜ | loci | `nearest-genes.md` | — |
| ⬜ | analysis | `ldsc.md` | `LDSCinGWASLab.md`, `LoadLDSC.md` |
| ⬜ | analysis | `heritability-and-power.md` | `HeritabilityConversion.md`, `PerSNPh2.md` |
| ⬜ | analysis | `meta-analysis.md` | `MetaAnalysis.md` |
| ⬜ | analysis | `fine-mapping.md` | — |
| ⬜ | analysis | `colocalization.md` | — |
| ⬜ | analysis | `mendelian-randomization.md` | — |
| ⬜ | analysis | `cross-trait.md` | — |
| ⬜ | analysis | `gene-and-cell-type.md` | — |
| ⬜ | analysis | `prs.md` | — |
| ⬜ | analysis | `simulation.md` | `SimulateSumstats.md`, `utility_simulate_sumstats.md` |
| ⬜ | plot | `manhattan-qq.md` | `Visualization.md` |
| ✅ | plot | `regional-plot.md` | `RegionalPlot.md` |
| ⬜ | plot | `miami-and-stacked.md` | `MiamiPlot.md` |
| ⬜ | plot | `snp-density.md` | `BrisbanePlot.md` |
| ⬜ | plot | `phenogram.md` | `PhenogramPlot.md` |
| ⬜ | plot | `effect-sizes.md` | `EffectSize.md` |
| ⬜ | plot | `forest.md` | `ForestPlot.md` |
| ⬜ | plot | `trumpet-and-power.md` | `TrumpetPlot.md` |
| ⬜ | plot | `genetic-correlation.md` | `GeneticCorrelation.md` |
| ⬜ | plot | `sankey.md` | `SankeyPlot.md` |
| ⬜ | plot | `panels-and-tracks.md` | `PanelSystem.md` |
| ⬜ | plot | `catalog-heatmaps.md` | — |
| ⬜ | plot | `styles.md` | `Styles.md` |
| ⬜ | reference-data | `download.md` | `Download.md`, `Reference.md` |
| ⬜ | reference-data | `local-data.md` | `CommonData.md` |
| ⬜ | reference-data | `formats.md` | — |
| ⬜ | reference-data | `sample-data.md` | — |

## Other

| | Page | Content | Replaces |
|---|---|---|---|
| ⬜ | `pipelines.md` | built-in pipelines, writing your own, `--resume` | — |
| ⬜ | `gallery.md` | regenerate from guides | `Gallery.md` |
| ⬜ | `about/migration.md` | v4 → v5 (collected from each guide's "Changes from v4") | — |
| keep | `UpdateLogs.md`, `KnownIssues.md`, `PaperReference.md`, `LICENSE.md` | review once | — |
| drop | `FASTA.md`, `VCF.md`, `utility_*` | content goes into the guides that use them | — |
