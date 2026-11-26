"""Conversion benchmark for ARCHITECTURE.md §7.1: object vs string[pyarrow] string columns.

Run: python benchmarks/bench_frames_conversion.py [rows]
"""

from __future__ import annotations

import sys
import time
import tracemalloc

import numpy as np
import pandas as pd

from gwaslab_agent.common.frames import to_pandas, to_polars


def make(n: int, arrow: bool) -> pd.DataFrame:
    rng = np.random.default_rng(1)
    chr_ = rng.integers(1, 23, n)
    pos = rng.integers(1, 250_000_000, n)
    alleles = np.array(["A", "C", "G", "T"])
    ea = alleles[rng.integers(0, 4, n)]
    nea = alleles[rng.integers(0, 4, n)]
    snpid = pd.Series(chr_.astype(str)).str.cat([pd.Series(pos.astype(str)), pd.Series(nea), pd.Series(ea)], sep=":")
    df = pd.DataFrame({"SNPID": snpid, "CHR": chr_, "POS": pos, "EA": ea, "NEA": nea,
                       "BETA": rng.normal(size=n), "SE": rng.random(n), "P": rng.random(n)})
    if arrow:
        for c in ("SNPID", "EA", "NEA"):
            df[c] = df[c].astype("string[pyarrow]")
    return df


def run(n: int) -> None:
    for arrow in (False, True):
        df = make(n, arrow)
        size = df.memory_usage(deep=True).sum()
        tracemalloc.start()
        t = time.perf_counter()
        pl_df = to_polars(df)
        t_to = time.perf_counter() - t
        t = time.perf_counter()
        back = to_pandas(pl_df, arrow_strings=arrow)
        t_back = time.perf_counter() - t
        peak = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        assert back.shape == df.shape
        label = "string[pyarrow]" if arrow else "object"
        print(f"{n:>10,} rows {label:>16}: frame {size / 1e6:8.1f} MB, to_polars {t_to:6.3f}s, "
              f"to_pandas {t_back:6.3f}s, peak alloc {peak / 1e6:8.1f} MB")


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000)
