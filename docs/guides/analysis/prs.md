---
title: PRS-CS
summary: Estimate polygenic score weights from summary statistics and an LD reference with PRS-CS continuous shrinkage priors.
ops:
  - analysis.run_prscs
stage: analysis
skill: true
---

# PRS-CS

PRS-CS (Ge et al. 2019) turns GWAS summary statistics into polygenic score weights: a
Bayesian regression with a continuous shrinkage prior, using LD from a reference panel.
`run_prscs` writes one file of posterior effect sizes per chromosome, in the format of
the original PRS-CS, ready for scoring target genotypes. The sampler is built in (a numpy
rewrite of PRS-CS); it gives the same posterior as the original, about four times faster.

<!-- gl:summary -->
<div class="gl-opcard" markdown>
<div class="gl-opcard__calls"><code>gwaslab analysis run-prscs</code><code>Sumstats.run_prscs()</code></div>
<div class="gl-opcard__pills"><span class="gl-pill gl-pill--in">in · sumstats</span><span class="gl-pill gl-pill--out">out · files</span><span class="gl-pill">needs · CHR, POS, EA, NEA, BETA, SE</span><span class="gl-pill gl-pill--req">h5py</span></div>

[All parameters →](../../reference/analysis.md#analysisrun_prscs){ .gl-opcard__link }
</div>
<!-- /gl -->

## When to use

- You have GWAS summary statistics and want weights for a polygenic score in a target
  sample, without individual-level training data.
- You have a PRS-CS LD reference that matches the ancestry of the GWAS (not of the target).
- To score target genotypes from a GWASLab sumstats table, use `calculate_prs`.
- To apply a downloaded model, see [Read and apply a PGS Catalog score](../../GenomicIO.md#read-and-apply-a-pgs-catalog-score).

## Quick start

=== "Python"

    ```python
    --8<-- "examples/guides/prs.py:quick"
    ```

=== "CLI"

    ```bash
    gwaslab analysis run-prscs --in bmi.gsf \
      --ref-dir ldblk_1kg_eas --bim-prefix target \
      --n-gwas 160000 --chromosomes 22 --out bmi
    ```

Each file has CHR, rsID, POS, A1, A2 and the posterior effect of A1 per allele, without a
header (`bmi_pst_eff_a1_b0.5_phiauto_chr22.txt`):

```text
22	rs5747999	17075353	A	C	-4.108064e-05
22	rs1807512	17221495	C	T	-5.859110e-05
22	rs4819535	17278762	C	T	-2.892920e-05
```

## Before you start

<!-- gl:requirements analysis.run_prscs -->
- Sumstats loaded and checked: `basic_check` (CLI `gwaslab qc basic-check`).
- Columns `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE`.
- Python package `h5py` (`pip install "gwaslab[ref]"`).
<!-- /gl -->

- Download the PRS-CS LD reference of the GWAS ancestry, from 1000 Genomes (`ldblk_1kg_afr`,
  `amr`, `eas`, `eur`, `sas`) or UK Biobank (`ldblk_ukbb_*`); links are in the
  [PRS-CS README](https://github.com/getian107/PRScs#getting-started). Unpack it and keep the
  folder name: GWASLab reads `snpinfo_1kg_hm3` or `snpinfo_ukbb_hm3` and the `ldblk_*_chr<N>.hdf5`
  files, and tells the two panels apart by the name.
- The target genotypes as a PLINK `.bim` (`bim_prefix` without `.bim`): only variants in
  the target are kept.
- `n_gwas`: the GWAS sample size; the median of N when omitted.
- The variants are matched to HapMap3 first (by rsID, or by CHR:POS in `build`), which adds
  rsIDs when the sumstats have none.

## Recipes

### Choose phi on a validation sample

For a GWAS of limited size, PRS-CS recommends fixing the global shrinkage `phi` and picking
the value that predicts best in a validation sample. Each value writes its own files.

```python
--8<-- "examples/guides/prs.py:phi"
```

`phi` is learned from the data when omitted (PRS-CS-auto), which works for large GWAS of
polygenic traits.

### All chromosomes in parallel

```python
--8<-- "examples/guides/prs.py:genome"
```

`threads` runs that many chromosomes at once, one process each. Every chromosome draws from
its own random stream of `seed`, so a chromosome gives the same result alone, with others,
or in parallel.

## Key options

<!-- gl:options analysis.run_prscs n_gwas phi n_iter n_burnin thin chromosomes threads seed out beta_std write_pst -->
| Python | CLI | Default | Meaning |
|---|---|---|---|
| `n_gwas` | `--n-gwas` | `null` | GWAS sample size; median N when omitted. |
| `phi` | `--phi` | `null` | Global shrinkage; learned from the data when omitted. |
| `n_iter` | `--n-iter` | `1000` | MCMC iterations. |
| `n_burnin` | `--n-burnin` | `500` | MCMC burn-in iterations. |
| `thin` | `--thin` | `5` | MCMC thinning factor. |
| `chromosomes` | `--chromosomes` | `null` | Chromosomes to process (1-22 when omitted). |
| `threads` | `--threads` | `1` | Chromosomes run in parallel, one worker process each. |
| `seed` | `--seed` | `null` | Random seed. |
| `out` | `--out` | `null` | Prefix of the output files, e.g. `results/bmi` writes `results/bmi_pst_eff_a1_b0.5_phiauto_chr1.txt`; `prscs` in the current directory when omitted. |
| `beta_std` | `--beta-std` | `false` | Return standardized effect sizes. |
| `write_pst` | `--write-pst` | `false` | Write the posterior samples. |
<!-- /gl -->

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `PRS-CS reference directory name must contain '1kg' or 'ukbb'` | The reference folder was renamed | Keep the name of the unpacked folder (`ldblk_1kg_eas`, ...) |
| `PRS-CS needs n_gwas= or an N column` | No sample size | Give `n_gwas` |
| `Chromosome N: no variant in the reference, target and sumstats; skipped` | No overlap on that chromosome | Check the build and the rsIDs of the target `.bim` |
| Results change between runs | Different `seed` | Fix `seed`; with phi learned and a small GWAS, the posterior itself is wide (see below) |

## Comparison with the original PRS-CS

The original `PRScs.py` ([getian107/PRScs](https://github.com/getian107/PRScs), commit
fbc9ec0) and `run_prscs` were run on the same input: BBJ BMI (Sakaue et al. 2021) with the
1000 Genomes EAS reference, chromosome 22, the first 3,000 SNPs of the reference as the
target, `n_gwas` 160,000 and the default 1,000 iterations (500 burn-in, thinning 5). The script is
`examples/guides/prs_vs_prscs.py`.

Both keep the same 2,729 variants, with the same alleles and the same flips, and the same LD
blocks (within 10⁻¹³). The posterior effects are MCMC estimates, so two runs of the same
program differ; the test is whether the two programs differ by more than that.

| phi | Seeds | r, original vs original | r, GWASLab vs GWASLab | r, original vs GWASLab | Time, original | Time, GWASLab |
|---|---|---|---|---|---|---|
| 10⁻² | 2 | 0.83 | 0.84 | 0.83 | 19.0–19.5 s | 4.6 s |
| learned | 3 | 0.43 | 0.48 | 0.48 | 20.0–20.8 s | 4.6–5.2 s |

r is the correlation of the posterior effects of two runs (original vs GWASLab: the mean over
all pairs of seeds). The original agrees with GWASLab as closely as with itself. With phi
learned, the estimates are 1.3–1.5 × 10⁻⁴ (original) and 0.9–1.4 × 10⁻⁴ (GWASLab) over the
three seeds: a sparse fit whose chains differ a lot between seeds, in either program. On simulated LD, with chains of 30,000 iterations,
the posterior means of the two agree within the original's own seed-to-seed spread.

![Original PRS-CS against GWASLab, posterior effects](../../images/guides/prs/vs_prscs.png)

Results are not identical number for number, by design: the original draws the local
shrinkage of each SNP in turn, GWASLab draws all of them at once, so the random draws come
in a different order. Matching the original draw for draw would mean going back to the
per-SNP loop, the main cost.

The original stops on numpy 2.4 or later (`TypeError: only 0-dimensional arrays can be
converted to Python scalars`); it was run with numpy 2.3. The times include reading the
reference and the sumstats, on an Apple M5 with numpy using Accelerate. Both slow down with
a numpy whose BLAS is slow on the machine, the original more: 160–330 s against 9–28 s here
with numpy 1.26 and its bundled OpenBLAS, which does not know the M5.

## What changed in the rewrite

GWASLab used to ship a copy of the PRS-CS code (`gwaslab.extension.prscs`). It is replaced
by `gwaslab.algorithm.prs.prscs` (the sampler) and `gwaslab.analysis.prscs` (reference,
matching, files). The model, priors, defaults, matching rules and output files are those of
PRS-CS.

Steps, per chromosome:

1. **Match.** Keep variants in the reference, the target `.bim` and the sumstats whose
   alleles agree up to a swap or a strand flip; take the target A1 as the effect allele and
   standardize the effect, `BETA / SE / sqrt(n_gwas)`.
2. **LD.** Read the LD blocks, keep the matched variants, flip signs where the reference A1
   differs, and average each block with its positive semi-definite part.
3. **Sample.** Gibbs sampling of the effects (block by block), the residual variance, the
   local shrinkage of each SNP (generalized inverse Gaussian) and, when not fixed, phi.
4. **Write.** Posterior means, per allele unless `beta_std=True`.

What is faster, and why:

| Step | Original | GWASLab |
|---|---|---|
| Local shrinkage, every iteration | A Python loop over SNPs, one GIG draw each | All SNPs at once (Devroye's sampler on arrays), about 14× faster |
| Effect update, every block and iteration | Cholesky, two solves, and `β'Dβ` as a matrix product | The same Cholesky (LAPACK, in place); `β'Dβ` read from the solve, no matrix product |
| Matching | Sumstats written to a temporary file row by row and read back; Python sets | Vectorized, hash lookups |
| LD blocks | Membership tested against a list (quadratic); SVD | Hash lookups; symmetric eigendecomposition (same matrix, faster) |
| Reference and `.bim` | Read once per chromosome | Read once |
| Parallel chromosomes | The whole sumstats sent to every process | Each process gets its chromosome |

When the LD blocks are large, the Cholesky factorisations dominate in both programs; they
cannot be avoided by a Gibbs sampler, so the gain is smallest there (17× on simulated
800-SNP blocks, against 68× on 200-SNP blocks, with the old numpy).

Other changes:

- Seeds: each chromosome uses its own stream of `seed` (`numpy.random.default_rng([seed, chrom])`),
  so results no longer depend on which chromosomes run together. The original seeds the
  global numpy generator.
- `n_gwas` omitted: the median of N is used, as documented; before, the run failed.
- Variants with a non-finite standardized effect (SE 0 or missing) are dropped; before,
  one such variant turned the whole chain into NaN.
- An unrecognised reference folder raises an error instead of skipping every chromosome.
- `out` is a prefix of the file names, as in PRS-CS (`prscs` when omitted; before, `./`,
  which wrote files named `_pst_eff_...`).

## See also

- [LDSC](../../LDSCinGWASLab.md): heritability, also on HapMap3 variants.
- [Polygenic scores](../../calculations/polygenic-scores.md): the score and the PRS-CS model.
- Ge et al. (2019), [Polygenic prediction via Bayesian regression and continuous shrinkage priors](https://doi.org/10.1038/s41467-019-09718-5);
  Devroye (2014), [Random variate generation for the generalized inverse Gaussian distribution](https://doi.org/10.1007/s11222-012-9367-z).

??? note "Changes from v4"
    `run_prscs(build=..., match_allele=..., how=..., **kwargs)` → `run_prscs(ref_dir=..., bim_prefix=..., ...)`
    with named parameters; `chrom` → `chromosomes`, `out_dir` → `out`; `how` is dropped. It
    returns the written files by chromosome.
