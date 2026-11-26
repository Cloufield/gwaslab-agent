---
title: Conditional and joint association
summary: Condition on specified SNPs or select independent association signals using a PLINK LD reference.
ops:
  - analysis.run_cojo
stage: loci
skill: false
---

# Conditional and joint association

COJO estimates conditional and joint effects from marginal GWAS statistics and
linkage disequilibrium (LD) in a reference panel.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab-agent loci run-cojo</code><code>ss.run_cojo()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · table</span><span class="gl-pill">needs · EA, NEA, EAF, BETA, SE, N</span><span class="gl-pill gl-pill--req">pgenlib</span></div>

[All parameters →](../../reference/analysis.md#analysisrun_cojo){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

Use fixed conditioning to check which associations remain after accounting for
known SNPs. Use stepwise selection to identify a set of jointly significant
signals.

## Quick start

```bash
gwaslab-agent loci run-cojo --in study.ma --input-format cojo \
  --bfile reference --cojo-slct --out stepwise.tsv
```

```python
import gwaslab_agent as gl

study = gl.load("study.ma", fmt="cojo")
joint = study.run_cojo(bfile="reference", cojo_slct=True)
```

## Before you start

Install `gwaslab-agent[plink]`. Use an ancestry-matched BED or PGEN reference on the
same genome build. COJO uses biallelic autosomal hardcalls. Match GWAS and
reference SNP IDs and allele pairs before analysis.

Supply the full GWAS summary table with effect-allele frequencies and per-SNP
sample sizes. For binary traits, provide log odds ratios and their standard
errors.

## How it works

COJO estimates phenotypic variance from eligible GWAS rows before it matches
the reference. `log: -COJO:` It mean-imputes missing reference calls when
calculating signed LD. Stepwise selection checks conditional significance
when adding a SNP and joint significance when retaining each selected SNP.

The fixed-conditioning result contains `BETA_COND`, `SE_COND`, and `P_COND`.
The stepwise result contains `BETA_JOINT`, `SE_JOINT`, and `P_JOINT`.
Both tables include marginal statistics, reference effect-allele frequency
(`EAF_REF`) and the reconstructed sample size (`N_COJO`).

### Results compared with GCTA

The comparison used GCTA 1.95.3 with the same GWAS summary statistics, BED
panel and COJO settings. On the synthetic benchmark, both programs returned
99,980 conditional rows with the same effect alleles and missing estimates,
and selected the same eight SNPs in stepwise mode. The BBJ type 2 diabetes
example with a 1000 Genomes EAS reference on chromosome 7 agreed on 7,326
conditional results and four selected SNPs after SNP IDs were deduplicated.

GCTA prints β, SE and P to six significant digits. For example, the joint β
for `rs75010` is `0.11459149310769765` in GWASLab and `0.114591` in GCTA.
Rounding the GWASLab output to six significant digits reproduced every
reported β, SE and P in the three synthetic repetitions and the BBJ example.
This comparison measures agreement at the precision of GCTA's output files.

The plots use the first repetition of the 100,000-SNP synthetic benchmark.
The conditional panels show 99,960 finite pairs and omit the same 20
missing estimates in both tools. The joint panels show all eight selected
SNPs. Every nonmissing P value was positive and is shown as −log₁₀(P).

![GWASLab versus GCTA 1.95.3 for conditional and joint effects, standard errors and negative log P in the synthetic benchmark.](../../images/guides/cojo/gcta-cojo-agreement.png)

To regenerate the figure, install `gwaslab-agent[plink,viz]` and run the COJO
benchmark with `--scale medium`. Pass its `medium` output subdirectory to
`python scripts/plot_port_agreement.py cojo --results-dir /path/to/cojo-benchmark/medium`.
[COJO benchmark](https://github.com/Cloufield/gwaslab-agent/tree/main/benchmarks/cojo)

Small simulations with **11, 23 and 61 reference samples** and **60–150 GWAS
participants per SNP** compare both modes with GCTA. They exercise missing
hardcalls, signed LD, allele swaps, unequal sample sizes and several
significance thresholds. Separate small fixtures cover exact LD-window,
frequency and multiple-R² cutoffs, cross-chromosome independence, tied
signals, all-missing and monomorphic SNPs, invalid summary rows and
references with one or two samples. A larger fixture also verifies that
stepwise selection can drop its initial SNP and retain a SNP that becomes
significant after conditioning.

#### GCTA release example

The GCTA 1.95.3 release includes `test.bed`, `test.bim`, `test.fam`, and the
quantitative phenotype `test.phen` for **3,925 individuals and 1,000 SNPs**.
We generated one COJO `.ma` file by regressing the phenotype on each SNP's
allele count, omitting missing calls for that SNP. Both programs used that
file and the same BED reference, with a 10 Mb LD window, a collinearity
cutoff of 0.9, and a maximum effect-allele frequency difference of 0.2.
[GCTA release downloads](https://yanglab.westlake.edu.cn/software/gcta/#download)

| Analysis | GCTA | GWASLab |
| --- | ---: | ---: |
| Stepwise selection at the default $P < 5 \times 10^{-8}$ | 0 SNPs | 0 SNPs |
| Stepwise selection at $P < 0.01$ | 8 SNPs | The same 8 SNPs |
| Fixed conditioning on `rs7555293` | 999 SNPs | The same 999 SNPs |

The smallest marginal P value was about $2 \times 10^{-5}$. The relaxed
threshold exercised joint estimation for multiple selected SNPs. For all
eight stepwise results and all 999 fixed-conditioning results, β, SE, and P
agreed after rounding the GWASLab estimates to GCTA's six significant digits.

### Runtime and peak memory

The benchmark used **100,000 SNPs and 10,000 reference samples** on an Apple
M5 MacBook Air. Both programs ran with one thread for three repetitions.
Time is the median end-to-end runtime. Peak RSS is the maximum resident
memory recorded across the three repetitions. Fixed conditioning used
20 SNPs.

| Mode | GCTA time | GWASLab time | Speedup | GCTA peak RSS | GWASLab peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed conditioning | 15.94 s | 3.85 s | 4.1× | 355 MB | 214 MB |
| Stepwise selection | 39.13 s | 3.98 s | 9.8× | 354 MB | 212 MB |

### Why GWASLab uses less time and memory

- **Read the reference in batches.** GWASLab matches variants first and uses
  PLINK hardcall counts for allele frequencies and variances. It decodes
  genotypes in batches only when calculating LD. GCTA's BED path loads the
  retained reference genotypes into memory before matching the GWAS.
  [GCTA input path](https://github.com/JianYang-Lab/GCTA/blob/main/main/option.cpp#L1355-L1388)
- **Compute fixed-condition LD in small blocks.** GWASLab computes
  candidate-by-condition covariances with NumPy matrix products and skips
  batches without an in-window conditioning SNP. For a batch of $b$
  candidates and $k$ conditioning SNPs, the LD blocks and conditioning
  matrix use $O(bk+k^2)$ space. This count covers the matrices. Genotype
  buffers, input and output tables also contribute to peak RSS.
- **Reuse LD during stepwise selection.** GWASLab computes and caches only
  the windowed LD column for each newly selected SNP. It reuses earlier
  columns for the conditional scan and refits the small joint matrix when
  the selected set changes. The GCTA implementation copies and rebuilds its
  candidate covariance matrices when a SNP enters or leaves the model.
  [GCTA matrix updates](https://github.com/JianYang-Lab/GCTA/blob/main/main/joint_meta.cpp#L639-L803)

## Recipes

Condition on two known SNPs.

```bash
gwaslab-agent loci run-cojo --in study.ma --input-format cojo \
  --bfile reference --condition-on rs123 rs456 \
  --out conditional.tsv
```

```python
conditional = study.run_cojo(
    bfile="reference",
    condition_on=["rs123", "rs456"],
)
```

## Key options

| Option | Meaning |
| --- | --- |
| `--bfile`, `--pfile` | PLINK BED or PGEN prefix. |
| `--sig-level` | Entry and retention threshold for stepwise selection, default `5e-8`. |
| `--window-kb` | LD window, default 10,000 kb. |
| `--collinear` | Maximum multiple R² for conditioning, default 0.9. |
| `--diff-freq` | Remove SNPs with large reference and study frequency differences, default 0.2. |
| `--batch-size` | Maximum number of reference variants decoded per batch, default 256. |

## Troubleshooting

A missing conditioning SNP may be absent from the reference or may have failed
the allele or frequency checks. Use the reference IDs and check the matched and
excluded counts in the log. Missing conditional estimates for individual
variants indicate that the association could not be estimated at the
configured collinearity threshold or the SNP is monomorphic in the reference.

## See also

- [Conditional and joint association formulas](../../calculations/cojo.md)
- [All COJO parameters](../../reference/analysis.md#analysisrun_cojo)
- [Benchmark script and measurements](https://github.com/Cloufield/gwaslab-agent/tree/main/benchmarks/cojo)
- [Small-sample test fixtures](https://github.com/Cloufield/gwaslab-agent/blob/main/test/analysis/test_cojo.py)
- [Yang et al. (2012)](https://doi.org/10.1038/ng.2213)
- [GCTA-COJO documentation](https://yanglab.westlake.edu.cn/software/gcta/#COJO)
