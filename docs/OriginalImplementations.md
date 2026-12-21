# Implementations and speed compared with the original tools

> 🚧 **Under construction.** This table covers only some features. Values will be added or changed.

Values are copied from the documentation and benchmark records at commit `f5a0edd` (SMR / HEIDI and MR-MEGA rows: commit `8867d3f`); they were not re-measured. Timing conditions differ between rows, so do not compare one row with another.

🚀 faster than the original　🐢 slower than the original　TBD: to be determined (no value found in the records yet)

## Reimplemented in GWASLab

Times are "original → GWASLab". Letters refer to the timing conditions below.

| Feature | Original | Speed | Time | Agreement with the original | Original license |
|---|---|---|---|---|---|
| Genomic SEM GWAS, iterative (`userGWAS`) | GenomicSEM 0.0.5 | 🚀 | 3,536 SNPs: 82 s → 0.3–1.9 s (A). 1.03 M SNPs: TBD → 176 s (A) | Same SNPs at P < 5×10⁻⁸. Q differs widely for some SNPs | GPL v3 |
| Genomic SEM GWAS, closed form | GenomicSEM 0.0.5 (`analytic=TRUE`) | TBD | TBD | 30 simulated SNPs, 4 traits: maximum difference 2.2×10⁻¹¹ (BETA), 1.4×10⁻⁸ (Q_SNP) | GPL v3 |
| Multivariable LDSC | GenomicSEM 0.0.5 | 🚀 | 11 s → 2 s (A) | Relative difference in S, V and I below 10⁻¹¹ | GPL v3 |
| COJO, fixed conditioning | GCTA 1.95.3 | 🚀 | 15.94 s → 3.85 s (B) | β, SE and P match to 6 digits on the GCTA example data | GPL v3 |
| COJO, stepwise selection | GCTA 1.95.3 | 🚀 | 39.13 s → 3.98 s (B) | As above | GPL v3 |
| SMR / HEIDI | SMR 1.4.3 | TBD | Previous implementation (C): small 0.047 s → 1.174 s, batch 0.517 s → 2.398 s. Current code: TBD | SMR effect, SE and P agree within a relative 5×10⁻⁶. HEIDI P values differ by design (exact tail above 10⁻⁶; the stronger QTL of a high-LD pair is kept). Same HEIDI SNP counts and decisions on the small test case | GPL v2 |
| MR-MEGA | MR-MEGA 0.2 | TBD | 1 M variants: TBD → 2.5 s (D) | Test data: 6 cohorts, 2 ancestry axes, 17 or 18 variants, 8 runs. Effects, sample counts, degrees of freedom and pooled EAF match in all 140 rows. With the official marker set and genomic-control factors supplied, coefficients, SEs, χ² and lnBF agree within a relative 2×10⁻⁵. GWASLab differs by design in the ancestry marker set, the median used for genomic control and the P value (v0.2 prints NA for many large statistics) | None stated |
| SuSiE (summary statistics) | susieR 0.14.2 | TBD | TBD | 40 simulated SNPs: same credible sets | BSD-3-Clause |
| Colocalization | coloc 5.2.3 | TBD | TBD | 40 simulated SNPs: compared in a figure | GPL |
| LDSC | bulik/ldsc 1.0.1 | TBD | TBD | Compared in a figure | GPL v3 |

SMR / HEIDI and MR-MEGA are written from the published methods and the tools' documentation, without reading the original source code.

SuSiE and coloc can also be run through the original R packages.

## Timing conditions

| Letter | Data | Machine and run settings | Source |
|---|---|---|---|
| A | Three BioBank Japan allergy traits (LDSC: 1.06 M variants). The 3,536 SNPs are 3,000 random ones plus every SNP at P < 5×10⁻⁸ and 300 that the batch fit could not solve | One core of a shared machine with varying load (ranges are two runs). CPU and OS: TBD. Recorded on 2026-11-20, before the speed-up of the iterative fit (PR #3) | `docs/guides/analysis/genomic-sem.md` |
| B | Synthetic: 100,000 SNPs, 10,000 reference samples (20 conditioning SNPs for fixed conditioning) | Apple M5 MacBook Air, one thread, median of 3 end-to-end runs | `docs/guides/loci/cojo.md` |
| C | Generated data. Small: 512 reference samples, 4 probes. Batch: 4,096 reference samples, 5,120 probes | x86-64 in a Linux VM on Apple Silicon (Rosetta), one thread, median of 3 runs including start-up and file I/O. Recorded on 2026-12-15 with the implementation before the rewrite; the benchmark has not been rerun | `benchmarks/smr/README.md` |
| D | Generated data: 1 M variants, 6 cohorts, 2 ancestry axes | macOS arm64 development machine (model: TBD), in memory, one process, median of 3 runs. Recorded on 2026-12-17 | `docs/methods/mr-mega.md` |

## Features that run the original program

The original program does the computation. Times: TBD.

| Feature | Program |
|---|---|
| LD-based clumping, polygenic scoring, LD matrices | PLINK |
| MAGMA, PRS-CS, MTAG, scDRS | The original tool of the same name |
| CC-GWAS | CCGWAS (R) |
