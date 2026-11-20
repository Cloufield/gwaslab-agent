---
name: gwaslab
description: Process and analyze GWAS summary statistics with GWASLab v5. Use for GWASLab workflows such as loading, quality control, allele harmonization, locus analysis, plotting, and exporting summary statistics.
---

# GWASLab v5

<!-- --8<-- [start:docs-preview] -->

## Procedure

1. Run `gwaslab list ops` in the environment where commands will run. A successful JSON
   result with an operation list confirms that the v5 CLI is available, including in a
   development checkout. If the check fails, help the user install or select the v5
   environment before running analysis. Confirm the requested steps, input format and files,
   and expected outputs. Use new output paths by default.
2. Read the guides for the requested task below. Use `gwaslab describe <group>.<op>` to
   check the installed version's parameters, inputs, outputs, and requirements. Inspect
   a built-in pipeline's steps before choosing it, including filtering, writes, plots,
   and network access.
3. For CLI execution, use `--dry-run` to check the resolved invocation and the input
   paths it checks. Separately verify actual columns, dependencies, reference files,
   and analysis assumptions. Use named outputs to preserve the input between steps.
4. Read the exit code and stdout JSON. Check any suggested fix against the user's task
   before retrying. Report key parameters, inputs and references used, row counts before
   and after where applicable, warnings or exclusions, and the files actually produced.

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
| Prepare LDSC input or estimate h² or rg | [LDSC][guide-ldsc] |
| Make genome-wide or multi-study plots | [Plotting][guide-plotting] |
| Choose CLI or Python, diagnose errors, or resume a run | [CLI and Python][guide-runtime] |

For tasks without a guide, find the op with `gwaslab list ops` and inspect it with
`gwaslab describe <group>.<op>`. For targeted lookups use the [column definitions][ref-columns],
[built-in pipelines][ref-pipelines], or the relevant entry in the [op catalog][ref-ops].

<!-- --8<-- [end:docs-preview] -->

[task-load]: references/tasks/load.md
[task-qc]: references/tasks/basic-check.md
[task-save]: references/tasks/save.md
[task-multi]: references/tasks/multiple-studies.md
[task-leads]: references/tasks/lead-variants.md
[task-region]: references/tasks/regional-plot.md
[guide-build]: references/workflows/build-and-alleles.md
[guide-references]: references/workflows/reference-data.md
[guide-ld]: references/workflows/ld.md
[guide-ldsc]: references/workflows/ldsc.md
[guide-plotting]: references/workflows/plotting.md
[guide-runtime]: references/workflows/cli-and-python.md
[ref-columns]: references/columns.md
[ref-pipelines]: references/pipelines.md
[ref-ops]: references/ops.md
