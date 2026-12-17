---
title: SMR and HEIDI
summary: Run cis-SMR and HEIDI with molecular QTL summary statistics and signed LD.
ops:
  - analysis.run_smr
stage: analysis
skill: true
---

# SMR and HEIDI

## When to use

Use summary-data-based Mendelian randomization (SMR) to test whether a molecular phenotype
and a GWAS trait show an association at the lead cis-QTL. HEIDI tests whether the ratios
from several correlated cis-QTLs are consistent with a shared signal. Use independent GWAS
and QTL samples, and choose an LD panel that represents their ancestry. [Zhu et al. (2016)](https://doi.org/10.1038/ng.3538)

## Quick start

```python
import gwaslab_agent as gl

gwas = gl.load("trait.gsf")
results = gwas.run_smr(
    besd="qtl/tissue",
    qtl_build="GRCh38",
    bfile="reference/eur",
    out="smr.tsv",
)
```

```bash
gwaslab-agent analysis run-smr --in trait.gsf --besd qtl/tissue \
  --qtl-build GRCh38 --bfile reference/eur --out smr.tsv
```

## Before you start

The BESD prefix identifies `tissue.besd`, `tissue.esi` and `tissue.epi`. GWASLab reads both
dense and sparse layouts, including the older versions with single-field headers. Use one
QTL dataset per run and give each probe or molecular phenotype its own ID.

| Input | Required fields |
| --- | --- |
| GWAS | `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE` |
| QTL long table | `PROBE_ID`, `PROBE_CHR`, `PROBE_POS`, `SNPID`, `CHR`, `POS`, `EA`, `NEA`, `BETA`, `SE` |
| Optional | `GENE` in the QTL table and an effect-allele frequency (`EAF`) in either table |

Use positive, one-based positions on the same genome build with alleles on the same
reference strand. Each QTL long-table row describes one variant for one probe. Repeat the
probe annotations on its rows. GWAS effects for binary traits should be log odds. The op
matches by chromosome, position and allele pair, so GWAS and QTL variant IDs may differ.
When available, aligned frequencies more than `diff_freq=0.2` apart exclude the variant.

Choose one LD input for HEIDI. A PLINK BED prefix (`bfile`) or PGEN prefix (`pfile`)
requires the `gwaslab-agent[plink]` extra. A [GWASLab signed LD bundle](../../concepts/intermediate-files.md#ld-bundles) (`ld`) supplies variant
order, allele coding and signed `r`. Use `heidi=False` or `--no-heidi` to run the
single-instrument test with no LD input.

## How it works

The default cis window extends 2,000 kb to either side of the probe position. The strongest
matched QTL must have `P_QTL <= 5e-8`. The SMR estimate divides the GWAS effect by the QTL
effect and propagates both standard errors. HEIDI starts with QTL P values below `0.0015654`
and keeps up to 500 candidates for LD pruning. It filters by `0.05 ≤ r² ≤ 0.9` against the
anchor, prunes high LD among the candidates from the strongest QTL down, so the stronger
instrument of a pair with `r² > 0.9` is kept, and tests with 3–20 retained SNPs, including
the anchor. [Yang Lab SMR documentation](https://yanglab.westlake.edu.cn/software/smr/)

Each output row identifies the probe and its lead QTL. `BETA_GWAS`, `BETA_QTL` and the
frequency fields use the QTL effect allele. `BETA_SMR`, `SE_SMR` and `P_SMR` describe the
single-instrument estimate. `P_HEIDI` and `N_HEIDI` describe the heterogeneity test.
The summary line (`log: -SMR:`) reports how many probes received SMR and HEIDI results.

Account for the number of probes tested when assessing `P_SMR`. A low `P_HEIDI` is evidence
that the ratios differ across instruments. A high `P_HEIDI` means the test did not detect
heterogeneity. The shared-signal interpretation allows both mediation and pleiotropy.

## Recipes

### Combine a QTL long table with precomputed signed LD

```python
results = gwas.run_smr(
    qtl="qtl/tissue.parquet",
    qtl_build="GRCh38",
    ld="reference.ld.zip",
)
```

Use `qtl` or `--qtl` for a TSV, CSV or Parquet long table.

### Compare with official SMR 1.4.3

The benchmark ran both tools on the same synthetic PLINK BED reference and BESD files,
with the same GWAS effects in GWASLab TSV and COJO `.ma` format. It used the updated
HEIDI method (`--heidi-mtd 1`) and the same cis and LD thresholds. Setting
`--diff-freq-prop 1` in official SMR allowed the comparison to use per-variant frequency
filtering in both tools. [Benchmark inputs and settings](https://github.com/Cloufield/gwaslab-agent/tree/main/benchmarks/smr)

SMR effect estimates, standard errors and P values agree with SMR 1.4.3 within a relative
tolerance of `5e-6`. HEIDI P values are not expected to match digit for digit, for two
reasons:

- GWASLab evaluates the HEIDI null distribution exactly (Imhof's inversion) when P is at
  least `1e-6` and uses the saddlepoint approximation only below that. On the frozen small
  case, the shared-signal probe gives `P_HEIDI` 0.85716 in GWASLab and 0.85661 in SMR 1.4.3;
  on SMR's own instrument set the exact value is 0.85696.
- When two candidates have `r² > 0.9`, GWASLab keeps the one with the stronger QTL. SMR
  1.4.3 kept the weaker one in the frozen case, so the heterogeneous probe is tested on a
  different instrument set (`P_HEIDI` 3.3e-25 against 4.3e-14, the same 4 SNPs counted and
  the same conclusion).

[Frozen small-case result](https://github.com/Cloufield/gwaslab-agent/blob/main/test/golden/smr-1.4.3.smr)

The batch timing below was measured on 2026-12-15 with the previous native implementation,
which matched SMR 1.4.3's HEIDI digits. It will be re-measured with the current code; the
HEIDI calculation itself now takes about 0.09 ms per probe with 20 instruments.

Each tool ran with one thread in the same x86-64 Linux container on Apple Silicon using
Rosetta. The figures are medians of three end-to-end runs and include process startup,
input parsing and result writing. Peak RSS is the maximum resident memory within each run.

| Workload | Reference samples | Input probes | Official time | GWASLab time | Official peak RSS | GWASLab peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 512 | 4 | 0.047 s | 1.174 s | 81.1 MiB | 240.5 MiB |
| Batch | 4,096 | 5,120 | 0.517 s | 2.398 s | 182.9 MiB | 251.8 MiB |

GWASLab took longer and used more peak memory in both workloads. Peak RSS rose by
11.3 MiB for GWASLab and 101.8 MiB for official SMR between the two workloads.
[Individual benchmark runs](https://github.com/Cloufield/gwaslab-agent/blob/main/benchmarks/smr/results.json)

#### Reproduce the benchmark

From the repository root, install the checkout with `pip install -e '.[plink,viz]'`. Download
the Linux x86-64 build of SMR 1.4.3 and run the AppImage with `--appimage-extract` once to
prepare the executable. [Yang Lab downloads](https://yanglab.westlake.edu.cn/software/smr/)

```bash
python benchmarks/smr/run.py \
  --smr /path/to/squashfs-root/usr/bin/smr \
  --out-dir /tmp/gwaslab-smr-benchmark
python scripts/plot_port_agreement.py smr \
  --results-dir /tmp/gwaslab-smr-benchmark/batch
```

The runner generates the synthetic data, checks concordance and records the timing and
memory for each run in `results.json`.

## Key options

Adjust `cis_window_kb` to the probe window used by the QTL study. Use `p_qtl_smr` to set
the lead QTL threshold and `heidi_min_snps` and `heidi_max_snps` to set the range of
instruments for the heterogeneity test. `max_ld_snps` bounds the initial LD calculation.

## Troubleshooting

When HEIDI cannot run, `P_HEIDI` and `N_HEIDI` are empty. `HEIDI_STATUS` reports
`disabled`, `insufficient_snps`, `invalid_ld` or `numerical_failure`. The row still carries
the SMR result. For an empty result, check coordinate builds, variant matching, allele
frequency differences and the lead QTL threshold.

## See also

- [SMR and HEIDI formulas](../../methods/smr-heidi.md)
- [All SMR and HEIDI parameters](../../reference/analysis.md#analysisrun_smr)
- [GWASLab LD bundle preparation](../../GenomicIO.md#validate-ld-for-fine-mapping)
- [SMR executable and molecular-QTL data](https://yanglab.westlake.edu.cn/software/smr/)
