# SMR and HEIDI benchmark

The comparison uses generated GWAS, molecular QTL and PLINK BED inputs. The native path
reads the GWASLab TSV and the official binary reads the equivalent COJO `.ma` file. Both
read the same BED and BESD files with the same cis, frequency and HEIDI thresholds.

## Results

Both implementations ran as x86-64 processes with one thread in a Debian container in a
local Linux VM on Apple Silicon using Rosetta. The table reports the median of three
interleaved end-to-end runs, including process startup, input parsing and result writing.

| Workload | Reference samples | Input probes | Official time | Native time | Official peak RSS | Native peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 512 | 4 | 0.047 s | 1.174 s | 81.1 MiB | 240.5 MiB |
| Batch | 4,096 | 5,120 | 0.517 s | 2.398 s | 182.9 MiB | 251.8 MiB |

The native process took more time and used more peak RSS on both workloads. Across these
two workload sizes, native peak RSS rose by 11.3 MiB and official peak RSS rose by
101.8 MiB. These measurements include the Python runtime and its package imports.
[Trial data](results.json)

These results were recorded on 2026-12-15 with the previous native implementation. The
current implementation was rewritten from the published method and the SMR documentation
(development/cleanroom/smr/). Its SMR columns still agree with SMR 1.4.3 within `5e-6`, but
HEIDI P values differ by design: the tail is computed exactly above `1e-6`, and LD pruning
keeps the stronger QTL of a high-LD pair. `compare_smr_results` now reports HEIDI SNP-count
and decision agreement instead of digit agreement. Rerun the benchmark to refresh
`results.json`.

## Reproduce

Install `gwaslab-agent[plink]` from this checkout. Download the official SMR 1.4.3 Linux x86-64
archive and extract the AppImage once with `--appimage-extract` before timing. The archive
used here has SHA-256 `ee3f1c565d4efcc4f4563e979ca5e3c4bac526c64ede9fdb1fe959911aa8e1b1`.
[Yang Lab downloads](https://yanglab.westlake.edu.cn/software/smr/)

```bash
python benchmarks/smr/run.py \
  --smr /path/to/squashfs-root/usr/bin/smr \
  --out-dir /tmp/gwaslab-smr-benchmark
```

The runner writes the inputs, outputs, trial logs and `results.json` under `--out-dir`.
Use `--golden` to save the unmodified small-case official output. The offline regression
test uses that output. [Frozen SMR 1.4.3 result](../../test/golden/smr-1.4.3.smr)
