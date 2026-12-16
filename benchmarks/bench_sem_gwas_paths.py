"""Closed form against the iterative fit for second-order and factor-regression models, on synthetic studies.

One run per process. Run: python benchmarks/bench_sem_gwas_paths.py --model second_order --method closed
"""

from __future__ import annotations

import argparse
import json

import numpy as np
from _harness import measure

from gwaslab_agent.algorithm.sem.fit import vech_pairs
from gwaslab_agent.algorithm.sem.gwas import analytic_gwas, user_gwas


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
    var = rng.uniform(0.02, 0.5, n)
    se = 1 / np.sqrt(rng.uniform(5e4, 4e5, (n, k)) * var[:, None])
    beta = se * rng.normal(size=(n, k))
    names = [f"t{t + 1}" for t in range(k)]
    measurement = "\n".join(f"F{f + 1} =~ " + " + ".join(names[t] for t in np.flatnonzero(groups == f))
                            for f in range(p))
    return s, v, i, names, beta, se, var, measurement


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--traits", type=int, default=13)
    ap.add_argument("--factors", type=int, default=5)
    ap.add_argument("--variants", type=int, default=20_000)
    ap.add_argument("--model", choices=["second_order", "factor_regression"], default="second_order")
    ap.add_argument("--method", choices=["closed", "iterative"], default="closed")
    ap.add_argument("--save", help="write z of each latent variable regressed on SNP to this .npy file")
    args = ap.parse_args()
    s, v, i, names, beta, se, var, measurement = make(args.traits, args.factors, args.variants)
    factors = [f"F{f + 1}" for f in range(args.factors)]
    if args.model == "second_order":  # needs at least three first-order factors
        model, latent = measurement + "\nH =~ " + " + ".join(factors) + "\nH ~ SNP", ["H"]
    else:
        model, latent = measurement + "\nF2 ~ F1\n" + "\n".join(f"{f} ~ SNP" for f in factors), factors
    if args.method == "closed":
        seconds, peak, res = measure(lambda: analytic_gwas(s, v, i, names, beta, se, model))
    else:
        seconds, peak, res = measure(lambda: user_gwas(s, v, i, names, beta, se, var, model))
    cols = [res.row(f, "~", "SNP") if args.method == "iterative" else res.lhs.index(f) for f in latent]
    if args.save:
        np.save(args.save, res.est[:, cols] / res.se[:, cols])
    print(json.dumps(dict(model=args.model, method=args.method, traits=args.traits, factors=args.factors,
                          variants=args.variants, seconds=round(seconds, 3), peak_mb=round(peak / 1e6),
                          fitted=int(res.converged.sum()))))


if __name__ == "__main__":
    main()
