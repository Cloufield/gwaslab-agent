# GWASLab statistics audit

First round, 2026-11-19. See the [published calculation topics](../docs/calculations/index.md),
the [op audit ledger](AUDIT.md) and the [findings log](LOG.md).
Evidence below reflects the version5 working tree based on `9ac57bcb`.

## Reproduce

From the repository root, in a Python environment with the normal GWASLab
dependencies plus the visualization and scikit-allel extras:

```bash
PYTHONPATH=src python scripts/audit_statistics.py
PYTHONPATH=src python scripts/audit_statistics.py --fixtures /tmp/gwaslab-statistics
```

The first command uses a temporary directory. The second retains the six-sample
VCF, LD summary GSF, and HWE input and GSF at the named location for optional external
comparisons. All inputs are synthetic. The script compares ordinary results
at relative tolerance `1e-12`, scikit-allel float32 LD results at `1e-6`,
and extreme normal tails on the `−log₁₀(P)` scale. NaN, signed values and
matrix order are evaluated separately. Calculation failures listed below are
observations from those inputs.

Audit environment: Python 3.12, NumPy 1.26.4, SciPy 1.17.1, pandas 2.3.3,
scikit-allel 1.3.13, pysam 0.22.1, pyarrow 24.0.0 and polars 1.41.2.

## Z, P and chi-square

**Reproduced differences.** [Core conversions](../src/gwaslab_agent/algorithm/core/conversions.py),
[fill_data](../src/gwaslab_agent/qc/fill.py) and
[check_data_consistency](../src/gwaslab_agent/qc/sanity_check.py).

| Check | Independent expectation and observed behavior |
| --- | --- |
| Two-sided normal test | `BETA=-0.2, SE=0.1` gives `Z=-2`, `CHISQ=4` and `P=erfc(√2)=0.0455002638963584`. Core and public fill match. Flipping allele orientation reverses Z and preserves the tail and χ². BETA/P inversion gives SE 0.1. |
| Extreme Z | For Z=40, an independent normal-tail asymptotic series gives MLOG10P 349.135976463682. The core and public fill agree. Float64 P is zero, and the consistency checker reports mismatches for the zero pairs in both P comparisons. |
| Chi-square DOF and tail | For `P=exp(-2), DOF=2` the χ² inverse is 4, but the P-to-CHISQ route gives 2.23021193186 using DOF=1. In the other direction `CHISQ=4, DOF=2` gives the expected MLOG10P 0.868588963807. `CHISQ=1600` gives infinite MLOG10P with either default DOF or DOF=2, though the corresponding values are approximately 349.13598 and 347.43559. |
| Invalid and boundary inputs | Missing effect inputs propagate. `BETA=0.2` with SE 0 or −0.1 yields Z=+∞ or −2. Core P-to-χ² maps P=1 to 0 and P=0 to infinity. |

**Impact and follow-up.** P and CHISQ are not reciprocal for non-unit DOF.
Extreme chi-square tests can become tied at infinity, and zero P values can
produce misleading consistency diagnostics. Specify the DOF contract for
inverse conversion, use a stable chi-square log tail, and distinguish valid
underflow from invalid or missing inputs. Decide where finite positive SE
validation belongs before changing low-level behavior.

**Resolved (2026-11-26, maintainer decision): SE.** `betase_to_z`, and so the P and
MLOG10P routes and `fill_data`, give a missing value where SE is zero, negative or
nonfinite: `BETA=0.2` with SE 0 or −0.1 now gives a missing Z instead of +∞ or −2.
`check_sanity` still flags such rows. Test:
`test/algorithm/core/test_conversions.py::test_non_positive_se_gives_missing_z`.

## Genomic inflation

**Reproduced differences.** [Core λGC helpers](../src/gwaslab_agent/algorithm/core/genomic_control.py),
[get_gc](../src/gwaslab_agent/ops/gc.py) and
[QQ preparation](../src/gwaslab_agent/viz/prepare/qq.py).

For Z=[1,3], median χ²=5 and the null median is
`NormalDist().inv_cdf(0.75)**2`, giving expected λGC=10.9905466916.
Z and CHISQ modes match. P and MLOG10P modes return 4.33945777479 by
transforming the arithmetic mean of the two P values. The QQ label is
10.445, matching the independently transformed geometric mean
(unrounded 10.4448048629). With `level=0.9` Z mode returns 1.84805754734
from an unchanged observed median. The automatic route selects P first,
and an autosome-only call excludes human X/Y/MT. A finite MLOG10P of 400
returns infinity after back-transformation to zero.

**Impact and follow-up.** Two equivalent inputs can produce different
diagnostic values. Decide on a common statistic scale and what a
non-default quantile controls. Preserve information in the log tail
and align documentation and logs with the chosen column priority,
quantile and chromosome selection.

**Resolved (2026-11-26, maintainer decision).** Every route now converts its input
to one-degree-of-freedom χ² and divides the `level` quantile of the observed χ²
by the null χ² quantile at `level`. P and MLOG10P give 10.9905466916 for Z=[1,3],
the QQ label calls the same function (10.991), `level=0.9` changes both quantiles,
and MLOG10P=400 gives the finite χ² 1834.10109 from the log tail (λ 4031.555).
Tests: `test/algorithm/core/test_genomic_control.py`.

## Hardy-Weinberg equilibrium

**Implementation gap and verified input behavior.** [Column schema](../src/gwaslab_agent/data/headers/core.json),
[load](../src/gwaslab_agent/api/io.py), [GSF](../src/gwaslab_agent/io/sumstats/gsf.py) and
[check_sanity](../src/gwaslab_agent/qc/sanity_check.py). The registry provides
`HWE_P` as a supplied column. Source search found no HWE computation
op in the library.

The script enumerates the conditional distribution with exact integer
weights. Genotype counts (3,0,3) give exact P=5/231 and mid-p=5/462.
Swapping homozygote labels preserves both probabilities. One monomorphic
conditional table gives exact P=1 and the stated half-observed mid-p=0.5.
Importing a tabular file with `other=["HWE_P"]` and round-tripping GSF
retains `[0.0216450216450216, NaN, 1.1]` as float64. The same plain
tabular load without `other` omits the field. Default `check_sanity` keeps
1.1, and the explicit filter `HWE_P < 0.05` selects only the valid low-P row
in the fixture.

**Impact and follow-up.** Upstream exact and mid-p values have identical
schema representation. Consider recording provenance and applying
the declared range to HWE_P in sanity checking. Native HWE testing is a
separate capability.

## LD correlation and matrix

**Reproduced differences.** [Regional calculation](../src/gwaslab_agent/viz/prepare/region.py),
[proxy](../src/gwaslab_agent/analysis/ld_proxy.py),
[VCF matrix](../src/gwaslab_agent/ops/ld.py) and
[PLINK wrapper](../src/gwaslab_agent/analysis/ld_matrix.py).

| Input and expected behavior | Observed |
| --- | --- |
| Dosages `[0,0,1,1,2,2]` and `[2,2,1,1,0,0]` have signed r=−1 and r²=1. A monomorphic comparator is undefined. | VCF matrix and region compute r²=1 for the reversed pair. Region and VCF matrix return NaN for the monomorphic comparison. |
| Pair the first variant with `[0,NA,1,2,NA,1]`. Pairwise deletion gives r²=0.25. | Plot preparation with the actual VCF gives 0.25. Proxy and matrix give about 0.075, matching zero-filling of both missing genotypes by scikit-allel's default `to_n_alt()`. |
| Matrix input order is 1300, 1100, 1400, 1200. | Returned table stays in that order. The matrix is symmetric and row 1100 is approximately `[0.075,1,NaN,1]`. |
| Region matching only position 1100 should produce a 1×1 matrix for the variable genotype. | VCF matrix raises `IndexError: invalid index to scalar variable`. |
| EA/NEA A/G supplied at position 1200, with only C/T in the VCF. | VCF matrix includes the mismatched variant by position alone. |
| Proxy at position 1100 with default 500 kb half-window. | VCF reader sees `1:-498900-501100` and raises `ValueError` in this environment. A positive-start 1 kb window succeeds. |

**v5.0.0 follow-up (E40).** The matrix and proxy now give 0.25 for the missing-call pair,
return a 1×1 matrix for one matched variable site, exclude incompatible alleles and clip the
proxy window to position 1. The regression also checks a match to the second ALT at a
multiallelic site. Calls containing a different ALT are excluded from that pairwise comparison.
The original observations above describe the pre-fix implementation.

## Per-SNP R-squared and F

**Reproduced differences.** [R² and allele-frequency formulas](../src/gwaslab_agent/algorithm/core/h2.py)
and [public-op implementation](../src/gwaslab_agent/ops/h2.py).

- For `X=[0,0,1,1,1,1,2,2]` and `Y=X+[-1,1,-1,1,-1,1,-1,1]`, the
  independently fitted slope is 1, phenotype variance 1.5 and sample R²=1/3.
  GWASLab agrees with supplied variance. Adjusted R²=2/9. Ordinary F=3,
  and GWASLab returns 12/7 with `adjusted=True` because it substitutes
  adjusted R² into the F formula.
- For BETA 0.2, SE 0.05, N 100 and EAF 0.25, the implemented SE-based
  estimate and independent algebra give 0.137931034483. The approximation
  uses N, where the corresponding exact simple-OLS expression uses N−2.
- Case/control EAF of 0.4/0.2, equal study counts and population prevalence
  0.1 give population EAF 0.22 and logit R² 0.047781756514. The binary
  entry point agrees. At BETA=0, the population-frequency quadratic
  divides by OR−1 and public SNPR2 is NaN, while zero genetic variance is expected.
- At R²=1 and valid N, F is infinite. At N=k+1 the adjusted outputs
  can be NaN. For raw R²=0, N=100, k=1, adjusted R² is −0.01020408
  and adjusted-route F is −0.98989899.

**Impact and follow-up.** A null binary effect can be indistinguishable
from missing input. The adjusted F is not the regression F and can
be negative. Define the null-effect frequency limit and domain rules.
Clarify the interpretation of or remove the adjusted F substitution in a
separately reviewed change.

## Meta-analysis

**Reproduced differences.** [Study merge](../src/gwaslab_agent/ops/merge.py),
[wide-table calculation](../src/gwaslab_agent/ops/meta.py),
[fixed-effect and two-study helpers](../src/gwaslab_agent/algorithm/heterogeneity/meta.py)
and [public entry point](../src/gwaslab_agent/sumstats/multi_mixins/ops.py).

| Check | Independent expectation and observed behavior |
| --- | --- |
| Alignment and conventional two-study fit | Inputs have opposite EA/NEA, effects 0.1/−0.3, SE 0.05/0.05, N 1000/2000 and EAF 0.2/0.6. After alignment, the expected and public results agree: BETA=0.2, SE=0.03535533906, Z=5.6568542495, P=1.54172579e−8, Q=8, DOF=1, P_HET=0.004677735, I2_HET=0.875, N=3000, EAF=1/3, DIRECTION=`++`. DL τ²=0.0175 gives random BETA=0.2 and SE=0.1. Both standalone helpers match. |
| Equal effects and duplicate variant | With both BETA=0.1, random output reuses the fixed estimate and SE because τ²=0. An additional duplicate wide row with a modified BETA is dropped, and the first row determines the result. |
| Missing N in a third study | Add BETA=1, SE=0.05, N missing and EAF=0.3 to the first example. Fixed BETA remains 0.2 with DOF=1 and DIRECTION=`++?`. Random BETA is 0.4666667 because it uses the third study with τ² fitted to the first two. A consistent two-study fit would give 0.2. |
| Zero or one contributing study | One gives BETA=0.1, SE=0.05, DOF=0 and missing P_HET. Zero gives fixed SE=∞, BETA/P missing, N=0 and DOF=−1. With nullable study columns, random effects raises `TypeError: boolean value of NA is ambiguous`. |
| High precision with nearly identical effects | For aligned BETA=1 and `1+1e-12`, both SE=1e−8, centered two-study Q is approximately `5.000889e−9`. Wide-table Q is 4.0 in this environment due to cancellation. |

**v5.0.0 follow-up (E42).** Both effect estimates use the original fixed-effect eligibility
rule. The third study missing N is excluded, so the random effect in the example is 0.2 with
SE 0.1. Zero eligible studies produce missing estimates. Computing Q from centered effects
recovers the expected value of approximately 5.000889e−9 for the precision fixture.

## External cross-checks pending

PLINK 1/2, METAL and Rscript were absent from the audit runtime. Their
versions are therefore pending. The offline checks above ran independently
with enumerated probabilities, hand formulas and synthetic data. Record
actual tool/package versions and any option differences before accepting
external results.

| Tool | Command and acceptance target |
| --- | --- |
| PLINK 2 | `plink2 --vcf /tmp/gwaslab-statistics/audit.vcf --hardy --out /tmp/gwaslab-statistics/exact`, and repeat with `--hardy midp` and a separate output prefix. Variant `v500` should match 5/231 and 5/462 within printed precision. [PLINK HWE](https://www.cog-genomics.org/plink/2.0/basic_stats#hardy) |
| PLINK 2 | `plink2 --vcf /tmp/gwaslab-statistics/audit.vcf --bad-ld --r-unphased square ref-based --out /tmp/gwaslab-statistics/r`, and repeat with `--r2-unphased`. Check the variant-order file, signs by REF orientation, and r² 1 and 0.25 for the two pairs above. `--bad-ld` is for this six-founder fixture. [PLINK LD](https://www.cog-genomics.org/plink/2.0/ld) |
| PLINK 1 | Convert the fixture with `plink --vcf /tmp/gwaslab-statistics/audit.vcf --make-bed --out /tmp/gwaslab-statistics/panel`. Then run `gwaslab-agent analysis calculate-ld-matrix --in /tmp/gwaslab-statistics/ld.gsf --bfile /tmp/gwaslab-statistics/panel --loci v100 --window-kb 1 --mode r --out /tmp/gwaslab-statistics/plink-r` and repeat with `--mode r2` and a separate output directory. Check the emitted SNP order and signed versus squared entries against PLINK with the same allele coding. Existing wrapper tests exercise command construction with mocks. |
| METAL | Put `metal` on PATH and run `python -m pytest test/test_meta_analyze_metal.py`. The existing METAL comparisons cover fixed effects and heterogeneity. Match reported precision and compare aligned effect alleles. [METAL](https://csg.sph.umich.edu/abecasis/publications/pdf/Bioinformatics.vol.26-pp.2190.pdf) |
| R metafor | `Rscript -e 'print(metafor::rma.uni(yi=c(.1,.3), sei=c(.05,.05), method="DL", test="z"))'`. Compare τ²=0.0175, effect 0.2, SE 0.1, Q=8, and convert its I² percentage to a fraction. [metafor](https://wviechtb.github.io/metafor/reference/rma.uni.html) |
| TwoSampleMR | `Rscript -e 'print(TwoSampleMR::get_r_from_lor(log(8/3), .3, 50, 50, .1)^2)'`. Compare to 0.047781756514. [TwoSampleMR](https://cambridge-ceu.github.io/TwoSampleMR/reference/get_r_from_lor.html) |

## Additional calculation topics

The additional [Calculations pages](../docs/calculations/index.md) cover
the formulas, GWASLab entry points and interpretation for the methods below.
Run the independent numerical examples from the repository root:

```bash
PYTHONPATH=src python scripts/audit_additional_calculations.py
```

The script creates a synthetic indexed VCF, aligned study tables and
PLINK-shaped scoring files in a temporary directory. Ordinary numeric
checks use relative tolerance `1e-11` and absolute tolerance `1e-12`.
The winner’s-curse root comparison uses `1e-9` relative tolerance and
the power-contour check allows absolute power error below 0.003.

### Native calculations

| Topic | Expected and observed behavior |
| --- | --- |
| Winner’s curse | Independent normal tails and bisection give about ±0.228283701886 for `BETA=±0.30`, `SE=0.05` and `alpha=5e-8`. The core and public `get_lead` agree within tolerance. The effect-comparison path uses the same estimator for selected points. At `alpha=1e-20`, `1-alpha` rounds to one and the solver reports a NaN at the lower bracket. A direct inverse survival function would avoid the initial loss of precision. [Implementation](../src/gwaslab_agent/algorithm/finemapping/winners_curse.py) |
| Allele frequency | The public MAF fill maps EAFs `[0.8,0.2,NaN]` to `[0.2,0.2,NaN]`. An indexed VCF with ALT frequency 0.25 and study MAF 0.2 gives EAF 0.8 for EA=REF and 0.2 for EA=ALT. The unmatched position stays missing. The reference-only `check_af` and `infer_af` routes were reviewed for ALT/REF orientation and are pending an execution with bcftools. [Frequency operators](../src/gwaslab_agent/harmonize/check_af.py) |
| Effective sample size | Public `get_ess` reproduces 9600, 3600 and 10000 for the three positive count pairs in the script. A zero case count gives zero via a reciprocal division. [Implementation](../src/gwaslab_agent/algorithm/core/ess.py) |
| Heritability | At sample and population prevalence one half, the conversion factor is π/2. The public API returns about `(0.314159265,0.078539816)` for observed `(0.20,0.05)`. The normal-tail operation returns `3.16712418e-5` for either sign of a standardized estimate of magnitude four. It uses the absolute statistic and half the two-sided probability. [Implementation](../src/gwaslab_agent/algorithm/core/h2.py) |
| Statistical power | Independent normal tails give 0.292988936 for the quantitative example and 0.809319906 for the case-control example. The public API agrees. The independent power of the tested 500-point `get_beta` contour stays within 0.003 of its target of 0.8. [Implementation](../src/gwaslab_agent/algorithm/core/power.py) |
| ABF and credible sets | Effects `[0.2,0]`, SE `[0.1,0.1]` and prior SD 0.2 give PIPs `[0.8320183851,0.1679816149]`, and the public 0.8 set keeps only the first variant. With exact PIPs 0.75 and 0.25 and requested coverage 0.75, the strict crossing rule includes the second row. [Implementation](../src/gwaslab_agent/ops/abf_finemapping.py) |
| FST and ancestry | Same-allele frequencies 0.2 and 0.8 yield FST 0.36. Identical fixed frequencies give NaN. The two-variant reference fixture gives EUR for correctly oriented frequencies. Incompatible study allele pairs at both positions still yield EUR, since the current join primarily matches coordinates and complements only when EA is ALT. Validate both alleles before comparing frequencies. [Ancestry implementation](../src/gwaslab_agent/analysis/infer_ancestry.py) |
| Lead variants and density | Positions 1000, 2000 and 3000 form a single locus with a 1 kb gap. The smallest P selects position 3000, and public density returns `[1,2,1]`. [Clustering](../src/gwaslab_agent/algorithm/leads/window.py) · [Density](../src/gwaslab_agent/algorithm/density/signal.py) |
| Summary-statistics simulation | With r=0.5, one effect 0.1 and effective N=100, the noiseless two-variant mean is `[1,0.5]`. Fixed-seed runs with noise amplitudes 1 and 2 double the centered noise, implying four times the variance. The earlier covariance description used a linear term and has been corrected. The public regional fixture satisfies `BETA / SE = Z`. [Panel model](../src/gwaslab_agent/ops/simulate_ld.py) |

### Analysis models

| Model | Verification and remaining comparison |
| --- | --- |
| LDSC | Reviewed Z derivation, allele/ID mappings, the weighted-slope model and the bundled LDSC calls. The offline public univariate integration fixture in `test/test_ldsc.py` passed. Cross-trait, partitioned and cell-type-specific fits were reviewed at the entry points. [Wrapper](../src/gwaslab_agent/analysis/ldsc.py) |
| MR-MEGA | An analytical example checks the fitted intercept and coefficient SE. The native regression also matches official v0.2 reference output for aligned synthetic studies covering the four input/output GC settings, odd and even observation counts and partially missing study rows. [Tests and reference generator](../test/extension/test_mrmega.py) |
| SuSiE / MultiSuSiE / MESuSiE | Reviewed the locus-table and signed-LD contracts, sample-size inputs and PIP/credible-set outputs. The file-list smoke fixture runs when the Python MultiSuSiE dependencies are present. This environment is missing numba; R-based SuSiE and MESuSiE fits remain pending. [R SuSiE](../src/gwaslab_agent/analysis/r/susie.py) · [Python MultiSuSiE](../src/gwaslab_agent/analysis/multisusie.py) |
| Colocalization | Reviewed how the aligned BETA/SE tables and LD are passed to R, and where the outputs distinguish coloc ABF, coloc with SuSiE, and HyPrColoc. The hypothesis-score example is an illustrative posterior normalization. Full R runs remain pending. [coloc](../src/gwaslab_agent/analysis/r/coloc.py) · [HyPrColoc](../src/gwaslab_agent/analysis/r/hyprcoloc.py) |
| Polygenic scores | Synthetic per-chromosome PLINK score rows with sums 0.40 and −0.10 and denominators two each give a combined sum 0.30 and average 0.075. Reviewed allele matching and the PLINK score command. End-to-end PLINK scoring and fitting PRS-CS weights against a suitable LD panel remain pending. [Scoring](../src/gwaslab_agent/analysis/prs.py) · [PRS-CS](../src/gwaslab_agent/analysis/prscs.py) |

The regional synthetic simulation and the existing global simulation
integration fixtures passed. The latter exercised both the core operation
and the public API with the local reference fixture.

## v5.0.0 ancestry follow-up

E46 now requires both study alleles to match the panel in either order. The PAN columns count
REF. On 62 allele-matched chr7 sites in the bundled GRCh37 core and EAS VCF, the mean absolute
difference from the VCF REF frequencies was 0.00030. The regression tests both study
orientations, excludes incompatible pairs and covers the input error for zero overlap.

## Calculations coverage audit, 2026-11-25

The starting checkout was `main` at `08f0f736`. The worktree already contained
changes to the calculation index, PRS evaluation, several analysis topics
and their generated pages, and the audit and guide files. This audit traced
the registered entry points to their implementations and test assertions.
The calculation reference now has 31 topics. The ten additions cover
two-sample MR, SMR and HEIDI, Genomic SEM, COJO, LD clumping, quantitative
phenotype preparation, MTAG, CC-GWAS, MAGMA and scDRS.

### Current behavior of existing topics

Run the two offline scripts from the repository root with GWASLab installed
or with `PYTHONPATH=src` and its runtime dependencies available.

```sh
python scripts/audit_statistics.py
python scripts/audit_additional_calculations.py
```

| Case | Independent expectation and public observation |
| --- | --- |
| LD | The complete-pair dosages `[0,1,1,2]` and `[0,1,2,1]` give r² 0.25. The VCF matrix, proxy fixture and regional plot agree. The matrix preserves its matched row order, handles a single variant and excludes incompatible alleles. The proxy clips a window extending below position 1. |
| Meta-analysis | For aligned effects 0.10 and 0.30 with SE 0.05, the fixed and random effects are both 0.20. Adding a third study that lacks N still gives random effect 0.20. When effects are 1 and `1+1e-12` with SE `1e-8`, centered Q is `5.000889045339978e-9` and the public result agrees. The zero-study fixture returns missing estimates. |
| Ancestry | Frequencies 0.20 and 0.80 give FST 0.36. The public example returns EUR for two compatible loci and raises `InputError` when both allele pairs are incompatible. |
| Binary per-SNP R² | `BETA=0` gives a population frequency equal to the input study frequency and a public `SNPR2=0` on the valid case-control fixture. The adjusted F remains about −0.989899 for raw R² zero with N=100 and k=1. |
| PRS aggregation | `read_prs` combines synthetic chromosome score sums 0.40 and −0.10, each with denominator two. Both expected and observed totals are 0.30 and the average is 0.075. |

The scripts retain their original floating-point tolerances. The main
script uses relative `1e-12` for ordinary calculations and `1e-6` for
float32 LD. The additional script uses relative `1e-11` and absolute `1e-12`
for ordinary comparisons.

### Native method evidence

| Topic | Reproduction, reference and comparison |
| --- | --- |
| Two-sample MR | Run `pytest test/algorithm/core/test_two_sample_mr_core.py test/analysis/test_two_sample_mr.py`. The native public tables match the frozen TwoSampleMR 0.7.14 results at relative `1e-9` and absolute `1e-12` for deterministic values, with a relative-only check on the small Steiger P. Bootstrap SEs agree to absolute `1e-12` on identical supplied draws. Python/CLI outputs and seed reproducibility are checked separately. |
| SMR and HEIDI | Run `pytest test/algorithm/core/test_smr_statistics.py test/analysis/test_smr.py`. QTL (BETA 0.50, SE 0.08) and GWAS (BETA −0.20, SE 0.04) give expected and observed effect −0.40, SE 0.1024499878 and P 0.00009448129391. For the public BED/BESD fixture, the frozen official SMR 1.4.3 results agree on probe IDs, leads, HEIDI counts and missing statuses. SMR fields agree at relative `5e-6`, and finite HEIDI P agrees at seven significant digits. The signed bundle and CLI fixtures check allele direction and variant order. |
| Genomic SEM | Run `pytest test/algorithm/test_sem_ldsc_multi.py test/algorithm/test_sem_fit.py test/algorithm/test_sem_gwas.py test/sumstats/test_multi_mixins_analysis_sem.py`. On the frozen GenomicSEM 0.0.5 fixture, the public estimate of `S[T1,T2]` agrees with 0.206772374931115 at relative `1e-10` and absolute `1e-14`. The `V` and intercept checks use relative `1e-9`. The lavaan 0.6-19 and GenomicSEM fixtures also check the model coefficients, SEs and per-SNP Q. |
| COJO | Run `pytest test/algorithm/test_conditional_cojo.py test/analysis/test_cojo.py`. Independent covariance solves check joint and conditional effects. The two-SNP worked example gives expected and observed joint effects 0.234782608696 and −0.139130434783 at relative `1e-12`. GCTA 1.95.3 Mac agrees on selected SNPs and EA exactly, with effects and SEs matched at relative `1e-5` and absolute `1e-10` and separate checks for printed P precision. Tests cover fixed and stepwise fits, BED/PGEN and the CLI. |
| LD clumping | Build and install a wheel containing the native extension, then run `pytest test/algorithm/test_population_clumping.py test/analysis/test_clumping_native.py`. All 20 tests passed with PLINK `v2.0.0-b.1.4 M1`. Report comparisons cover BED, PGEN, VCF, phase, dosage and log P. The exact-threshold fixture keeps both variants at r² cutoff 0.1 and one at 0.09999. The native CLI and MR handoff preserve the selected IDs. |
| Phenotype preparation | Run `pytest test/algorithm/core/test_phenotype_math.py test/phenotype/test_phenotype_adjustments.py test/phenotype/test_median_center.py test/analysis/test_phenotype_pca.py test/api/test_phenotype_cli.py`. Average-rank normal quantiles and PCA eigenvalues agree with independent normal quantiles and the correlation eigendecomposition. The standardized matrix reconstructs from the returned scores and loadings at absolute `1e-14`. Public fixtures also check complete samples, strata, medication rules and export alignment. |

### External model handoffs

`external_handoffs` in `scripts/audit_additional_calculations.py` calls all
four public operations on local data with process execution intercepted.
It checks the exported files, command arguments and returned paths.
Full statistical runs remain pending for these four tools in this environment.

| Wrapper | Observed handoff |
| --- | --- |
| MTAG | The second study starts with EA A and Z −6. The exported A1 is G, Z is 6 and frequency is 0.4. Variant ID, coordinates and N match exactly. The invocation includes `--n_min 100` and `--no_overlap`. |
| CC-GWAS | The same reversed allele becomes EA G and OR `exp(0.3)`. The exported `Neff` is 960, matching `4/(1/400+1/600)`. The R invocation forwards the specified genetic correlation and 50 overlapping controls. `FRQ` is exactly the aligned `EAF` supplied to the wrapper. The [upstream schema](https://github.com/wouterpeyrot/CCGWAS) requires control-only frequency. A pooled input EAF would therefore be on the wrong scale for this field (E49). |
| MAGMA | The variant exports to the supplied coordinate and P/N files. The command uses `window=35,10`, `ncol=N` and the supplied gene-set annotation. |
| scDRS | The command uses gene Z weights, caps the set at 1,000 genes, asks for 1,000 control sets and forwards the group column. The downstream score path stays relative to the working directory while compute-score writes to the requested output folder (E50). |

The additional script skips the MultiSuSiE integration when numba is
unavailable. The scientific discrepancies recorded here are pending
maintainer review for any change to public calculation behavior.

### Check results

- Both audit scripts completed. The public Wald example gave BETA −0.4,
  SE 0.08 and P `5.73303143758e-7`, matching the hand result at relative
  `1e-11`. The phenotype example matched the hand-computed ranks, median
  offsets and population-SD z-scores at the same tolerance.
- The targeted algorithm and public-route run passed 374 tests, with
  four conversion cases skipped for noninteger inputs and one expected
  failure for nonpositive SE. The fill-data Python and CLI and the
  forest-plot run passed 77 tests. The wheel-based native clumping run
  passed 20 tests.
- `gwaslab-agent dev manifest`, `gwaslab-agent dev docs`, `gwaslab-agent dev skill-ref` and
  `gwaslab-agent dev check` passed. `pytest test/test_calculations_docs.py`
  passed all four tests. `zensical build --clean` rendered the overview
  and all 31 topics with formulas. An HTML check resolved 116 local links
  and anchors in the topic articles.
- `lint-imports` kept all eight contracts. `ruff check src` and
  `gwaslab-agent dev structure --check` reported findings also present at the
  start of the audit. The broader guide tests reproduced three failures
  on the starting source snapshot covering the check mock, CLI error
  wording and regional-plot skill image markup.
- The broader `python -m pytest test -n 8 -m 'not slow and not network and not reference' -q -ra`
  run was stopped after reporting 2,314 passed, 28 failed, 60 skipped
  and six expected failures. Its failures included five existing missing
  Parameters sections in calculation modules covered by this audit.
  Those modules received complete parameter documentation and the
  rerun of the docstring contract and calculation documentation tests
  passed all 98 cases.
- Live METAL comparisons passed all three cases in `test/ops/test_meta_metal.py`.
  The official SMR 1.4.3 macOS binary aborted after printing its options
  on the small fixture. The native comparison with its stored reference
  completed. MTAG, CCGWAS, MAGMA and scDRS were unavailable for live
  runs. Their handoff checks completed with the runner intercepted.
