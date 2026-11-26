# COJO benchmark

Run from the repository root on macOS or Linux with `gwaslab-agent[plink]` installed
and the GCTA 1.95.3 executable available.

```bash
python benchmarks/cojo/run.py \
  --gcta /path/to/gcta64 \
  --workdir /path/to/cojo-benchmark \
  --scale medium --threads 1 --repeats 3
```

The script generates one deterministic synthetic BED and one GWAS summary
file per scale. Each panel has 20 chromosomes, correlated SNPs, deliberately
collinear proxies and planted association signals. Fixed conditioning uses
20 SNPs. Both programs receive the same inputs and use the default COJO
thresholds.

Each measurement starts a fresh process. The report uses median wall time
and the highest operating-system peak RSS across repetitions. Peak RSS
includes loading, analysis and output. The script records input generation
time separately. The optional `--scale large` BED needs 5.6 GB of scratch space.

Use `--scale smoke --repeats 1` for a quick check. The output directory holds
logs, result tables and `results.json`. The script checks selected SNPs,
allele orientation, missing estimates, β, SE and log P against GCTA. It
reports the number of differences after six-significant-digit rounding and
checks that both large GWASLab runs use less peak RSS.

Completed repetitions can be resumed. Use `--force` to rerun the selected
measurements. The `--engine` and `--mode` filters let you run subsets.

## Recorded results

[results.json](results.json) contains the three-repeat benchmark for
100,000 SNPs and 10,000 reference samples. Both modes passed the GCTA
comparisons. The large benchmark was stopped after the first fixed-condition
comparison passed.

As a separate numerical check, BBJ type 2 diabetes summary statistics and the
1000 Genomes EAS chr7 reference in `test/ref` agreed on 7,326 conditional
results and four stepwise-selected SNPs after deduplicating SNP IDs.
