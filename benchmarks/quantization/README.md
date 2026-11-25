# GWAS summary statistic quantization pilot

This benchmark measures Parquet size and downstream changes after quantizing BBJ summary statistics. It uses the current checkout's LDSC, Wakefield ABF and SuSiE-RSS implementations.

## Run

Use Python 3.12 or later with the GWASLab dependencies and matplotlib. Install PLINK 1.9 and PLINK 2, and keep a `sumstats_compression` checkout next to GWASLab or pass its path with `--gwaspress-root`. The pilot uses its `gwaspress.quantize` module. The BBJ T2D, EAS LD scores and PAX4 reference VCF are in `test/ref/`. The BMI and height inputs are `examples/0_sample_data/bbj_bmi.txt.gz` and `bbj_height.txt.gz`. The sample download script in that directory provides those two files if needed.

From the GWASLab repository root, with both PLINK binaries on `PATH`:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python -B benchmarks/quantization/run.py --out /tmp/gwaslab-quantization
```

Use `--plink` and `--plink2` for explicit executable paths. The default seed is `20261123`. `--replicates 2` runs a smoke check with the same real-data analyses and fewer simulations. The full run uses 100 simulations per scenario. The program keeps intermediate GWAS and PLINK files in a temporary directory under `--out` and writes the final result tables, figure, manifest and log to `--out`.

## Design

- The real-data comparison uses the HapMap3/EAS LD-score intersection for each BBJ trait. The BMI–height analysis also fixes the common-variant intersection and allele orientation. The pilot uses a single-step LDSC fit with a free intercept and up to 200 jackknife blocks. The two-step estimator makes its first-stage SNP selection from the input Z scores. The single-step fit keeps that selection out of the quantization comparison. T2D heritability is on the observed scale.
- PAX4 uses the tutorial's ±500 kb window around rs2233580 in GRCh37 and the signed 1000 Genomes EAS LD matrix. Both methods use the PLINK-aligned variant order after excluding variants with an undefined LD diagonal. ABF uses a prior SD of 0.2. SuSiE-RSS uses the mean per-variant sample size rounded down, a minimum absolute LD purity of 0.5, and `L=5` in all comparisons. The lossless PAX4 fit with `L=10` reached its iteration limit even at 1,000 iterations. The lossless fit with `L=5` converged in five iterations. All groups use 95% credible sets.
- The eight groups are lossless GSF, Float32 BETA and SE, three signed-Z grids, two GWASPress `-q` variants, and a reconstruction-only control. The signed-Z groups store integer Z and the original SE and P, and restore BETA as decoded Z times SE. The GWASPress groups use its BETA/SE scale of 10,000 and `-log10(P)` scale of 100. The Wald reconstruction groups use the same GWASPress decoder. The compression comparison puts every payload through the same Zstd GSF writer and holds the non-statistical columns fixed. Measured sizes represent the effect of the statistic encoding on the analysis tables.
- The simulations use 80 variants with `R[i, j] = rho**abs(i - j)` for `rho = 0.5` or `0.95`. They draw paired Z scores with covariance `R`, use one or two causal effects and permute a fixed grid of SEs covering `0.0005` to `0.02`. The same simulated data are passed to every group. A causal variant counts as covered if it belongs to any returned 95% credible set from a converged fit. In two-signal scenarios, ABF still fits one signal.
- The full-input contrast includes the consequences of lost variants. If an encoding produces invalid analysis rows, the common-variant contrast reruns the original statistics on the surviving rows. Credible-set overlap uses maximum one-to-one Jaccard matching, with zero overlap assigned to unmatched sets. The tables retain fit failures and SuSiE nonconvergence.
- The decoder audit compares its recovered absolute Z with `sqrt(2) * scipy.special.erfcinv(P)` for valid rows with `0 < P < 1`. At `P = 4.101e-74`, the GWASPress decoder returns about 8.376, while the stable normal inverse gives 18.213. The subtraction `1 - erf(x)` loses precision in the tail. This numerical error also affects the reconstruction-only control.

## Pilot results

The [included results](results/) cover 3,203,614 real analysis rows across three BBJ studies, 3,553 PAX4 variants, and 400 paired simulation replicates. All LDSC and PAX4 fits completed successfully at the reported settings. All 6,400 full-input simulation evaluations finished without fit failures or nonconvergence.

| Encoding | Space saved | Largest LDSC shift / baseline SE | Largest PAX4 PIP shift | Largest absolute simulation coverage shift |
| --- | ---: | ---: | ---: | ---: |
| Float32 BETA/SE | 19.5% | 2.2 × 10⁻⁷ | 6.7 × 10⁻⁷ | 0 pp |
| Z step 0.001 | 15.8% | 0.00014 | 0.0011 | 0 pp |
| Z step 0.01 | 17.5% | 0.0013 | 0.033 | 0 pp |
| Z step 0.1 | 19.5% | 0.058 | 0.123 | 1.5 pp |
| GWASPress, stored SE | 35.7% | 0.089 | 0 | 6 pp |
| GWASPress, reconstructed SE | 39.7% | 1.26 | 1.000 | 0.5 pp |
| Wald reconstruction only | 20.7% | 1.51 | 1.000 | 0.5 pp |

Float32 preserved PAX4 credible-set membership and simulated causal-variant coverage in this pilot. GWASPress with stored SE had a six-percentage-point coverage loss in single-signal SuSiE simulations with strong LD. The stored-SE mode left the supplied PAX4 BETA and SE values unchanged, so its PAX4 comparison exercises the codec on already grid-aligned effect estimates. Both Wald arms changed the top PAX4 variant and the SuSiE credible sets. The simulation uses a small set of LD and signal scenarios, and the real fine-mapping comparison covers one locus. Float32 is the strongest candidate here for further evaluation as a derived export. Keep research inputs in lossless GSF.

## Outputs

| File | Contents |
| --- | --- |
| `compression.tsv` | File bytes and bits per variant, zero estimates, invalid SE, and significance-threshold changes. The Wald arms also compare their recovered absolute Z with the stable normal inverse for the same P. |
| `ldsc.tsv` | `h2_obs`, intercept and `rg`, absolute shifts and shifts in units of baseline jackknife SE. |
| `pax4.tsv`, `pax4_pips.tsv.gz`, `pax4_credible_sets.json` | Locus summaries, variant-level PIPs and credible-set members. |
| `simulation_summary.tsv`, `simulation_replicates.tsv.gz` | Causal-variant coverage, paired PIP and credible-set summaries, and per-replicate results. |
| `compression_impact.png` | Space saved across the three BBJ analysis tables versus the largest changes in LDSC, PAX4 PIP and simulated coverage. |
| `run.json`, `run.log` | Run settings, input checksums, dependency versions and execution log. |
