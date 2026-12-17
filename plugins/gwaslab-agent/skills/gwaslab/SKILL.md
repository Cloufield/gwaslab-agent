---
name: gwaslab
description: Process and analyze GWAS summary statistics with GWASLab v5. Use for loading, quality control, allele harmonization, lead variants and loci, LD and fine-mapping, LDSC heritability and genetic correlation, Mendelian randomization and STROBE-MR reporting, SMR, polygenic scores, genomic SEM, regional and genome-wide plots, and exporting summary statistics.
---

# GWASLab v5

<!-- --8<-- [start:docs-preview] -->

## Procedure

1. Run `gwaslab-agent list topics` in the environment where commands will run. A successful JSON
   result listing the op topics confirms that the v5 CLI is available, including in a
   development checkout. If the check fails, help the user install it
   (`pip install gwaslab-agent`; the `gwaslab` package is GWASLab 4.x) or select the v5
   environment before running analysis. Confirm the requested steps, input format and files,
   and expected outputs. Use new output paths by default.
2. Find an operation by task, for example with `gwaslab-agent search "lead variants" --input sumstats`.
   Use `gwaslab-agent describe ops.get_lead` to inspect the matching operation's parameters,
   inputs, outputs, requirements, Python call, and CLI command. Read the linked guide for
   choices that affect the analysis. In Python, `gl.catalog.search(...)` and
   `gl.catalog.describe(...)` return the same records. Inspect
   a built-in pipeline's steps before choosing it, including filtering, writes, plots,
   and network access. In `requires`, `network` means the op always uses the internet and
   `network:optional` means it does for some options or for files not yet cached.
3. For CLI execution, use `--dry-run` to check the resolved invocation and the input
   paths it checks. Separately verify actual columns, dependencies, reference files,
   and analysis assumptions. Use named outputs to preserve the input between steps.
4. Read the exit code and stdout JSON. Check any suggested fix against the user's task
   before retrying. Report key parameters, inputs and references used, row counts before
   and after where applicable, warnings or exclusions, and the files actually produced.
   The result's `citations` list (also in the log as "Please cite") names the published
   methods, tools and resources the step used with the options given; `describe` lists
   them too, with the references that apply only to some options under `citations_when`. Give the user these
   references with the results, together with the GWASLab citation
   (He et al. 2023, doi:10.51094/jxiv.370).

## Checks that affect results

- Determine the genome build before combining coordinates or choosing a build-specific
  reference. Resolve conflicting or uncertain build information before that step.
- Check the meaning of the effect allele, effect size, and frequency columns before
  changing orientation or comparing studies. For ancestry-sensitive steps, use a panel
  suitable for the study and resolve any population mismatch before using it.
- Reuse matching local references. Confirm a large download when it is needed and the
  user has not already authorized it, including downloads triggered by an op.

## Read by task

| Task | Guide |
|---|---|
| Read or map headers, convert raw input to GSF | [Load summary statistics][task-load] |
| Normalize, validate, or filter rows | [Basic check][task-qc] |
| Write GSF or a tool-specific format | [Save and export][task-save] |
| Align or combine multiple studies | [Multiple studies][task-multi] |
| Find the top variant in each significant locus | [Lead variants][task-leads] |
| Map rsIDs or coordinates, change build, or harmonize alleles | [Build and alleles][guide-build] |
| Find, check, register, or download reference data | [Reference data][guide-references] |
| Make a regional association plot | [Regional plot][task-region], plus [LD][guide-ld] if using a panel |
| Clump, find proxies, or calculate an LD matrix | [LD][guide-ld] |
| Prepare LDSC input, compute LD scores, or estimate h² or rg | [LDSC][guide-ldsc] |
| Run two-sample MR, assess the results, or fill the STROBE-MR checklist | [Mendelian randomization][task-mr] |
| Test a molecular trait against a GWAS trait with SMR and HEIDI | [SMR and HEIDI][task-smr] |
| Estimate PRS-CS weights, score genotypes, or evaluate polygenic scores | [Polygenic scores][task-prs] |
| Fit a genomic SEM model or run a factor GWAS | [Genomic SEM][task-genomic-sem] |
| Make genome-wide or multi-study plots | [Plotting][guide-plotting] |
| Choose CLI or Python, diagnose errors, or resume a run | [CLI and Python][guide-runtime] |
| A command fails, or a result looks wrong (build, alleles, ancestry, λGC) | [Troubleshooting][guide-troubleshoot] |

Use `gwaslab-agent list ops` for the full inventory and the [task guide index][task-index] for every
task guide. For targeted lookups use the [column definitions][ref-columns],
[built-in pipelines][ref-pipelines], or the relevant entry in the [op catalog][ref-ops].

<!-- --8<-- [end:docs-preview] -->

[task-load]: references/tasks/load.md
[task-qc]: references/tasks/basic-check.md
[task-save]: references/tasks/save.md
[task-multi]: references/tasks/multiple-studies.md
[task-leads]: references/tasks/lead-variants.md
[task-region]: references/tasks/regional-plot.md
[task-mr]: references/tasks/mendelian-randomization.md
[task-smr]: references/tasks/smr.md
[task-prs]: references/tasks/prs.md
[task-genomic-sem]: references/tasks/genomic-sem.md
[task-index]: references/tasks/index.md
[guide-build]: references/workflows/build-and-alleles.md
[guide-references]: references/workflows/reference-data.md
[guide-ld]: references/workflows/ld.md
[guide-ldsc]: references/workflows/ldsc.md
[guide-plotting]: references/workflows/plotting.md
[guide-runtime]: references/workflows/cli-and-python.md
[guide-troubleshoot]: references/workflows/troubleshooting.md
[ref-columns]: references/columns.md
[ref-pipelines]: references/pipelines.md
[ref-ops]: references/ops.md
