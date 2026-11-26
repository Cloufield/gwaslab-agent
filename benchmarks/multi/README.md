# Multi-study merge and meta benchmarks

Run [benchmark.py](benchmark.py) in a fresh process for each measurement. To
compare changes, save copies of the original `src/gwaslab_agent/ops/merge.py` and
`src/gwaslab_agent/ops/meta.py` in the same directory and pass `--baseline-dir`
when measuring the original kernels.

## In-memory kernels

Apple M5, 32 GB RAM, Python 3.12, Polars 1.41.2. These two-cohort synthetic
runs include DataFrame conversion. Merge inputs span 22 chromosomes and the
second cohort has 3% swapped alleles. The meta input is a pre-existing wide
table. Time is for the named operation. Peak RSS is the process high-water
mark. Input size is the sum of pandas column sizes.

| Operation | Variants | Input MiB | Baseline seconds | Polars seconds | Baseline peak MiB | Polars peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Merge | 1,000,000 | 145 | 1.403 | 0.484 | 1,508 | 738 |
| Merge | 10,000,000 | 1,467 | 23.580 | 5.307 | 4,872 | 4,594 |
| Fixed-effect meta with heterogeneity | 1,000,000 | 95 | 1.174 | 0.504 | 620 | 691 |
| Fixed-effect meta with heterogeneity | 10,000,000 | 962 | 14.255 | 5.014 | 3,871 | 3,236 |

All four timings met the architecture's 2× target. Peak RSS exceeded
1.5× input size in all four runs. At one million rows, meta peak RSS also
increased relative to the baseline.

## TSV-to-TSV workflow

For the same 500,000-variant fixture used in the original timings, pass its
3 or 8 cohort paths to `benchmark.py tsv --inputs`. The numbers below are
medians across six baseline processes and three final-implementation
processes per cohort count. Total wall time
includes imports, parsing, merge, computation, and TSV serialization. Peak
RSS is cumulative across the workflow.

| Cohorts | Merge seconds | Meta seconds | Total seconds | Peak MiB |
|---:|---:|---:|---:|---:|
| 3 | 1.287 → 0.623 | 0.996 → 0.177 | 6.422 → 4.587 | 1,042 → 822 |
| 8 | 3.526 → 1.794 | 1.822 → 0.220 | 11.267 → 7.279 | 1,804 → 1,486 |

Both sets of cohorts matched on output variant order, IDs, alleles, counts,
direction and missing values for all 500,000 variants. The numeric comparison
used absolute tolerance `2e-14` and relative tolerance `2e-12`.

## Compare GWASLab with METAL

The [documentation comparison](../../docs/MetaAnalysis.md#comparison-with-metal)
uses the same fixture for both tools. From the repository root, generate the
inputs and METAL scripts. Run METAL 2020-05-05 from the generated directory
so the relative input paths resolve.

```bash
python benchmarks/multi/prepare_metal.py /tmp/multi-metal
(cd /tmp/multi-metal && metal metal3_hp.txt)
```

Export the three-cohort GWASLab fit with enough digits for a double-precision
comparison.

```python
from pathlib import Path

import gwaslab_agent as gl

root = Path("/tmp/multi-metal")
studies = [root / f"study{i}.tsv" for i in (1, 2, 3)]
multi = gl.load_multi([str(path) for path in studies], fmt="gwaslab", build="19")
result = multi.run_meta_analysis()
result.data.to_csv(root / "gwaslab.tsv", sep="\t", float_format="%.17g", index=False)
```

```bash
python benchmarks/multi/plot_metal.py \
  --gwaslab /tmp/multi-metal/gwaslab.tsv \
  --metal /tmp/multi-metal/metal3_hp_1.tsv \
  --output docs/images/guides/meta-analysis/metal-scatter.png
```

The plot script checks variant IDs and aligns reported alleles before plotting.
For the timed runs, use the `metal3.txt` and `metal8.txt` scripts, with eight
decimal places for METAL `Effect` and `StdErr`. The timed GWASLab export uses
eight significant digits for floating-point columns. Peak memory is the
process high-water RSS from the operating system.
