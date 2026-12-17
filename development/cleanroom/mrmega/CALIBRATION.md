# Black-box reference output of MR-MEGA v0.2

`test/golden/mrmega_v02.tsv` holds the output of the unmodified MR-MEGA v0.2 executable
(University of Tartu release archive, SHA-256
`e91eb5bdba0a398619e6cd98c351ea72d94e09d6f5a1d25bb7da8a66da938ffe`) run as a black box.
Reading this output file is allowed for a clean-room implementer; it contains results only.

## Inputs

`aligned_data(size)` in `test/_support/mrmega_case.py` (inputs only) builds a wide table of
18 variants on chromosome 1 and 6 studies (`BETA_i`, `SE_i`, `EAF_i`, `N_i`, alleles
`EA = G`, `NEA = A`); `size` keeps the first 17 or all 18 variants.

For the official run, each study was written to its own file with the columns
`MarkerName` (= `SNPID`), `Chromosome` (= `CHR`), `Position` (= `POS`), `EA`, `NEA`, `BETA`,
`SE`, `EAF`, `N`, dropping rows with any missing value. The study files were listed in
`studies.txt` in study order, and the command was

```text
MR-MEGA -i studies.txt -o output --qt --pc 2 [--gc] [--gco]
```

for each combination of `--gc` and `--gco`, and for `size` 17 and 18. No other option was
given, so MR-MEGA's own defaults applied to everything else.

## File format

Tab-separated. The first three columns, `variants` (17 or 18), `gc` and `gco` (`True` /
`False`), identify the run; the remaining columns are MR-MEGA's `output.result` columns with
`MarkerName` renamed to `SNPID`: `Nsample`, `Ncohort`, `EAF`, `Effects`, `beta_0`, `se_0`,
`beta_1`, `se_1`, `beta_2`, `se_2`, `chisq_association`, `ndf_association`,
`P-value_association`, `chisq_ancestry_het`, `ndf_ancestry_het`, `P-value_ancestry_het`,
`chisq_residual_het`, `ndf_residual_het`, `P-value_residual_het`, `lnBF`, `Comments`.
Numbers are printed to about six significant digits; `NA` marks missing values. The program
documents that its P values are unreliable below about 1e-14, so compare P values only above
1e-10 and otherwise check that P equals the chi-square upper tail of the reported statistic.

## What may be learned from it

When the specification allows more than one reading (for example how the between-study
distance enters the MDS, whether coefficient SEs are scaled, how genomic control is applied,
which marker of a 1 Mb bin is used, the minimum MAF default), the implementer may compare each
documented reading with this output and adopt the one that reproduces it. Record each such
decision and the evidence in `SPEC.md` §6 ("Black-box calibration"). The axis signs are
arbitrary: compare `beta_1`, `beta_2` up to sign.
