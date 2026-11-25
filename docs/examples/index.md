# Workflows

Run a complete GWASLab v5 analysis in Python or from the command line. Each
workflow shows the input files, the order of operations and how to read the
output.

| Workflow | What you produce |
|---|---|
| [End-to-end GWASLab v5](end-to-end.md) | Real BioBank Japan analysis through regional PRS, plus a five-source summary statistics audit |
| [Non-human GWAS](non-human.md) | Chicken chromosome Z associations with a gene track and Arabidopsis Manhattan and QQ plots |
| [Prepare blood pressure for GWAS](../phenotype/worked-example.md) | 504 participants, repeated blood pressure and medication records, PLINK 2 inputs and PC plots |
| [Quality control](quality-control.md) | Checked summary statistics and a STATUS summary |
| [Harmonization and Liftover](harmonization-liftover.md) | Reference-aligned GRCh37 and lifted GRCh38 checkpoints |
| [Lead variants and plots](lead-variants-plots.md) | A lead-variant table, a Manhattan and QQ plot, and a regional plot |
| [LDSC](ldsc.md) | An SNP heritability estimate and an optional genetic correlation |
| [Meta-analysis](meta-analysis.md) | Combined effects and heterogeneity across two cohorts |

Run the commands from the root of the repository checkout, which contains the
scripts and sample data. Install it with `python -m pip install -e .`. The
harmonization and plotting pages list their extras.
[GWASLab repository](https://github.com/Cloufield/gwaslab)

Each script writes to its own directory under `examples/workflows/output/` by
default. Pass `--out-dir` to a Python script or set `OUT` before running the CLI
commands to write elsewhere.

See the [command line scripts](../CLIWorkflowExamples.md) for more CLI recipes and
the [Gallery](../Gallery.md) for more plots.
