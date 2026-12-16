"""Time and peak memory of one iterative Genomic SEM GWAS (run_sem_gwas, user model) on synthetic studies.

One run per process. To compare two checkouts, alternate them with PYTHONPATH=<checkout>/src.

Run: python benchmarks/bench_sem_gwas.py --traits 13 --factors 5 --variants 100000
"""

from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd
from _harness import measure

from gwaslab_agent.algorithm.sem.fit import vech_pairs
from gwaslab_agent.analysis.genomicsem import _run_sem_gwas
from gwaslab_agent.common.log import Log


def make(k: int, p: int, n: int, seed: int = 0):
    rng = np.random.default_rng(seed)
    groups = np.arange(k) * p // k
    loadings = np.zeros((k, p))
    loadings[np.arange(k), groups] = rng.uniform(0.35, 0.6, k)
    phi = np.full((p, p), 0.4)
    np.fill_diagonal(phi, 1)
    s = loadings @ phi @ loadings.T
    s += np.diag(0.5 - np.diag(s))
    a = rng.normal(size=(k, k)) * 0.1
    i = a @ a.T + np.eye(k)
    m = len(vech_pairs(k))
    b = rng.normal(size=(m, m)) * 0.002
    v = b @ b.T + np.eye(m) * 1e-4
    eaf = rng.uniform(0.05, 0.95, n)
    var = 2 * np.minimum(eaf, 1 - eaf) * (1 - np.minimum(eaf, 1 - eaf))
    table = {"SNPID": [f"rs{j}" for j in range(n)], "CHR": 1, "POS": np.arange(n), "EA": "A", "NEA": "G"}
    for t in range(1, k + 1):
        n_study = rng.uniform(5e4, 4e5, n)
        se = 1 / np.sqrt(n_study * var)
        table |= {f"BETA_{t}": se * rng.normal(size=n), f"SE_{t}": se, f"N_{t}": n_study, f"EAF_{t}": eaf}
    names = [f"t{t + 1}" for t in range(k)]
    model = "\n".join(f"F{f + 1} =~ " + " + ".join(names[t] for t in np.flatnonzero(groups == f)) for f in range(p))
    model += "\n" + "\n".join(f"F{f + 1} ~ SNP" for f in range(p))
    return pd.DataFrame(table), dict(s=s, v=v, i=i, names=names, kinds=["continuous"] * k, model=model)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--traits", type=int, default=13)
    ap.add_argument("--factors", type=int, default=5)
    ap.add_argument("--variants", type=int, default=100_000)
    ap.add_argument("--save", help="write the output table to this parquet file")
    args = ap.parse_args()
    table, kw = make(args.traits, args.factors, args.variants)
    seconds, peak, out = measure(lambda: _run_sem_gwas(table, log=Log(verbose=False), **kw))
    if args.save:
        out.to_parquet(args.save)
    print(json.dumps(dict(traits=args.traits, factors=args.factors, variants=len(out), seconds=round(seconds, 2),
                          peak_mb=round(peak / 1e6, 1), converged=int(out["CONVERGED"].sum()))))


if __name__ == "__main__":
    main()
