"""Seeded synthetic sumstats of any size, for performance budgets (ARCHITECTURE.md §5.7).

``ops.simulate_sumstats_*`` need a genotype VCF, so the nightly 1M-row input is generated
here instead: canonical columns and dtypes, sorted coordinates on chr1–22 in proportion to
chromosome length, distinct SNP alleles, and statistics consistent with each other
(Z = BETA/SE, P from Z, N_CASE + N_CONTROL = N). Same ``n`` and ``seed`` give the same frame.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

# hg19 autosome lengths (Mb), for the per-chromosome share of variants
_CHR_MB = [249, 243, 198, 191, 181, 171, 159, 146, 141, 136, 135, 134, 115, 107, 103, 90, 81, 78, 59,
           63, 48, 51]


def sumstats(n: int = 1_000_000, seed: int = 1) -> pd.DataFrame:
    from scipy.special import ndtr

    from gwaslab_agent.schema.status import new_status

    rng = np.random.default_rng(seed)
    share = np.array(_CHR_MB, dtype=float) / sum(_CHR_MB)
    counts = rng.multinomial(n, share)
    chrom = np.repeat(np.arange(1, 23), counts)
    pos = np.concatenate([np.sort(rng.choice(mb * 1_000_000, size=c, replace=False)) + 1
                          for mb, c in zip(_CHR_MB, counts)])
    bases = np.array(list("ACGT"))
    ea_i = rng.integers(0, 4, n)
    nea_i = (ea_i + rng.integers(1, 4, n)) % 4
    ea, nea = bases[ea_i], bases[nea_i]
    eaf = rng.uniform(0.01, 0.99, n)
    se = rng.uniform(0.005, 0.05, n)
    beta = rng.normal(0, 0.02, n)
    z = beta / se
    p = 2 * ndtr(-np.abs(z))
    df = pd.DataFrame({
        "SNPID": pd.array([f"{c}:{q}:{a}:{b}" for c, q, a, b in zip(chrom, pos, nea, ea)], dtype="string[pyarrow]"),
        "CHR": pd.array(chrom, dtype="Int64"),
        "POS": pd.array(pos, dtype="Int64"),
        "EA": pd.Categorical(ea),
        "NEA": pd.Categorical(nea),
        "EAF": eaf,
        "BETA": beta,
        "SE": se,
        "Z": z,
        "P": p,
        "MLOG10P": -np.log10(np.maximum(p, np.finfo(float).tiny)),
        "N": pd.array(rng.integers(10_000, 500_000, n), dtype="Int64"),
    })
    df["N_CASE"] = pd.array((df["N"].to_numpy() * rng.uniform(0.1, 0.5, n)).astype("int64"), dtype="Int64")
    df["N_CONTROL"] = df["N"] - df["N_CASE"]
    df["STATUS"] = new_status(n)
    return df
