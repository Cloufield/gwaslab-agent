# Docs rewrite list

Every page is written fresh from the current ops (`gwaslab describe`, docstrings, running
the code), not migrated. Old pages are deleted once all pages that replace them are done;
inbound links move to the new page at the same time.

## Principles

1. **Explain every step.** Each guide says how the op works, step by step: which rows it
   changes, removes or flags, which STATUS digit it sets, the formula and its reference,
   and the log line each step prints. Audit the op first (contract, logic, maths, edge
   cases, parameters); the audit result becomes the page. Errors found go to `LOG.md`.
2. **Two readers: people and agents.** The docs are for people; the agent skill
   (`plugins/gwaslab/skills/gwaslab/`) is for agents. Facts have one source (manifest +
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
| ⬜ | `concepts/status-codes.md` | the 7 digits, `lookup_status` | `StatusCode.md` |
| ⬜ | `concepts/gsf.md` | parquet + meta + history | `GSF_Format.md` |
| ⬜ | `concepts/ops-and-pipelines.md` | op = CLI = Python; pipelines, checkpoints, `io.history --as-pipeline` | — |
| ⬜ | `concepts/study-metadata.md` | species, build, ancestry, trait from meta (design goal 12) | `ChromosomeHandling.md` |
| ⬜ | `concepts/logging.md` | log, `verbose`, `--log` | `Logging.md` |

## Guides (`docs_build/templates/guide.md`)

| | Stage | Page | Ops | Replaces |
|---|---|---|---|---|
| ✅ | load-save | `load.md` | `io.load` | `Format.md` (load part) |
| ✅ | load-save | `save.md` | `io.save` | `Format.md` (save part), `Pickle.md`, `Conversion.md` |
| ✅ | load-save | `multiple-studies.md` | `io.load_multi`, `multi.merge`, `multi.to_long` | — |
| ⬜ | load-save | `annotation-files.md` | `io.read_gtf`, `io.read_bed`, `io.read_bedpe` | `GTF.md` |
| ✅ | qc | `basic-check.md` | `qc.basic_check` | `Standardization.md` (summary) |
| ⬜ | qc | `fix-columns.md` | `qc.fix_id/chr/pos/allele`, `normalize_allele`, `sort_*`, `strip_snpid`, `flip_*` | `Standardization.md` |
| ⬜ | qc | `sanity-and-duplicates.md` | `qc.check_sanity`, `check_data_consistency`, `remove_dup` | `QC&Filtering.md` (QC part) |
| ⬜ | qc | `fill-data.md` | `qc.fill_data` | `Conversion.md` (stats part) |
| ⬜ | qc | `qc-report.md` | `viz.report` | `QC_Report.md` |
| ⬜ | harmonize | `harmonize.md` | `harmonize.harmonize`, `check_ref`, `infer_strand` | `Harmonization.md`, `HarmoniserComparison.md` |
| ⬜ | harmonize | `rsid-and-position.md` | `harmonize.assign_rsid`, `rsid_to_chrpos` | `AssignrsID.md`, `AssignCHRPOS.md` |
| ⬜ | harmonize | `liftover.md` | `harmonize.liftover` | `LiftOver.md` |
| ⬜ | harmonize | `genome-build.md` | `ops.infer_build`, `qc.set_build` | `InferBuild.md` |
| ⬜ | harmonize | `allele-frequency.md` | `harmonize.check_af`, `infer_af`, `viz.plot_daf` | `InferAF.md`, `AlleleFrequency.md` |
| ⬜ | harmonize | `ancestry.md` | `analysis.infer_ancestry` | `InferAncestry.md` |
| ⬜ | harmonize | `align-to-template.md` | `harmonize.align_to_template` | — |
| ⬜ | loci | `filter.md` | `ops.filter_value/region/flanking/variants`, `random_variants`, `search` | `QC&Filtering.md` (filter part), `HLA.md`, `Hapmap3.md` |
| ✅ | loci | `lead-variants.md` | `ops.get_lead` (+ `get_top`, `get_lead_multi` to add) | `ExtractLead.md` |
| ⬜ | loci | `novel-loci.md` | `analysis.get_novel`, `ops.check_novel_set`, `analysis.get_associations`, `gwascatalog_trait` | `ExtractNovel.md`, `GWASCatalogAPI.md` |
| ⬜ | loci | `clumping.md` | `analysis.clump`, `clump_multi` | `Clumping.md` |
| ⬜ | loci | `ld-proxies.md` | `analysis.get_proxy`, `extract_with_ld_proxy` | `LDProxy.md` |
| ⬜ | loci | `nearest-genes.md` | `ops.annotate_genes`, `check_cis` | — |
| ⬜ | analysis | `ldsc.md` | `analysis.estimate_*_by_ldsc`, `io.read_ldsc` | `LDSCinGWASLab.md`, `LoadLDSC.md` |
| ⬜ | analysis | `heritability-and-power.md` | `ops.h2_obs_to_liab`, `h2_se_to_p`, `get_per_snp_r2`, `get_ess`, `get_gc`, `get_power` | `HeritabilityConversion.md`, `PerSNPh2.md` |
| ⬜ | analysis | `meta-analysis.md` | `ops.run_meta_analysis`, `analysis.run_meta_regression` | `MetaAnalysis.md` |
| ⬜ | analysis | `fine-mapping.md` | finemap topic (`run_susie_rss`, `run_abf_finemapping`, LD matrices, credible sets) | — |
| ⬜ | analysis | `colocalization.md` | `analysis.run_coloc_susie`, `run_hyprcoloc` | — |
| ⬜ | analysis | `mendelian-randomization.md` | `analysis.run_two_sample_mr` | — |
| ⬜ | analysis | `cross-trait.md` | `analysis.run_mtag`, `run_ccgwas` | — |
| ⬜ | analysis | `gene-and-cell-type.md` | `analysis.run_magma`, `run_scdrs` | — |
| ⬜ | analysis | `prs.md` | `analysis.run_prscs`, `calculate_prs` | — |
| ⬜ | analysis | `simulation.md` | `ops.simulate_sumstats_*` | `SimulateSumstats.md`, `utility_simulate_sumstats.md` |
| ⬜ | plot | `manhattan-qq.md` | `viz.plot_manhattan`, `plot_qq`, `plot_mqq` | `Visualization.md` |
| ✅ | plot | `regional-plot.md` | `viz.plot_region` | `RegionalPlot.md` |
| ⬜ | plot | `miami-and-stacked.md` | `viz.plot_miami`, `plot_stacked` | `MiamiPlot.md` |
| ⬜ | plot | `snp-density.md` | `viz.plot_snp_density` | `BrisbanePlot.md` |
| ⬜ | plot | `phenogram.md` | `viz.plot_phenogram` | `PhenogramPlot.md` |
| ⬜ | plot | `effect-sizes.md` | `viz.plot_effect`, `plot_effect_multi`, `plot_compare_effect`, `plot_compare_af` | `EffectSize.md` |
| ⬜ | plot | `forest.md` | `viz.plot_forest` | `ForestPlot.md` |
| ⬜ | plot | `trumpet-and-power.md` | `viz.plot_trumpet`, `plot_power`, `plot_power_x` | `TrumpetPlot.md` |
| ⬜ | plot | `genetic-correlation.md` | `viz.plot_rg` | `GeneticCorrelation.md` |
| ⬜ | plot | `sankey.md` | `viz.plot_sankey` | `SankeyPlot.md` |
| ⬜ | plot | `panels-and-tracks.md` | `viz.plot_panels`, `plot_track`, `plot_arc`, `plot_ld_block`, `plot_pipcs` | `PanelSystem.md` |
| ⬜ | plot | `catalog-heatmaps.md` | `viz.plot_associations`, `plot_gwheatmap` | — |
| ⬜ | plot | `styles.md` | `style`, `style_overrides` (all plots) | `Styles.md` |
| ⬜ | reference-data | `download.md` | `reference.download_ref`, `check_*`, `config.*_default_directory` | `Download.md`, `Reference.md` |
| ⬜ | reference-data | `local-data.md` | `reference.add_local_data`, `remove_local_record`, `scan_downloaded_files`, `get_path` | `CommonData.md` |
| ⬜ | reference-data | `formats.md` | `reference.list_formats`, `check_format`, `update_formatbook` | — |
| ⬜ | reference-data | `sample-data.md` | `reference.download_sumstats` | — |

## Other

| | Page | Content | Replaces |
|---|---|---|---|
| ⬜ | `pipelines.md` | built-in pipelines, writing your own, `--resume` | — |
| ⬜ | `gallery.md` | regenerate from guides | `Gallery.md` |
| ⬜ | `about/migration.md` | v4 → v5 (collected from each guide's "Changes from v4") | — |
| keep | `UpdateLogs.md`, `KnownIssues.md`, `PaperReference.md`, `LICENSE.md` | review once | — |
| drop | `FASTA.md`, `VCF.md`, `utility_*` | content goes into the guides that use them | — |
