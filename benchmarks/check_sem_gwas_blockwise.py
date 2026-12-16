"""Block-by-block handling of the per-SNP V against the full-matrix functions, on synthetic inputs.

Both sides are in algorithm/sem/gwas.py: _smooth_stack + _quad_solve (full matrix) and _smooth_v +
_quad_solve_v (block by block). Smoothing flags, smoothed V and raised errors must be identical; the largest
relative difference of eta' V^-1 eta is reported. Takes about 20 minutes (nearPD runs one matrix at a time).

Run: python benchmarks/check_sem_gwas_blockwise.py [--reference]   (--reference needs mpmath)
"""

from __future__ import annotations

import argparse
import warnings

import numpy as np

from gwaslab_agent.algorithm.sem import gwas
from gwaslab_agent.algorithm.sem.fit import vech_pairs


def spd(rng, m, scale):
    a = rng.normal(size=(m, m))
    return (a @ a.T / m + np.eye(m) * 0.5) * scale


def with_min_eig(rng, m, scale, low):  # symmetric, largest eigenvalue scale, smallest scale * low
    q, _ = np.linalg.qr(rng.normal(size=(m, m)))
    d = np.linspace(0.3, 1.0, m)
    d[0] = low
    x = (q * d) @ q.T * scale
    return (x + x.T) / 2


def equicorr(k, delta):  # smallest eigenvalue -delta
    m = np.full((k, k), -(1 + delta) / (k - 1))
    np.fill_diagonal(m, 1)
    return m


def cases(k, seed, n=4000):
    rng = np.random.default_rng(seed)
    m = len(vech_pairs(k))
    v_ld = spd(rng, m, 1e-4)
    i_ld = spd(rng, k, 1.0)
    i_ld /= np.sqrt(np.outer(np.diag(i_ld), np.diag(i_ld)))
    var = rng.uniform(0.02, 0.5, n)
    se = 1 / np.sqrt(rng.uniform(5e4, 4e5, (n, k)) * var[:, None])
    base = dict(v_ld=v_ld, i_ld=i_ld, var=var, se=se, snp_se=5e-4)
    yield "normal", base
    yield "se_spread", dict(base, se=se * 10.0 ** rng.uniform(-3, 3, (n, k)))
    tiny = se.copy()
    tiny[0] *= 1e-6
    yield "tiny_se_first_row", dict(base, se=tiny)
    if k > 1:
        for d in (-1e-2, -1e-6, -1e-9, -1e-12, 0.0, 1e-12, 1e-10, 1e-8, 1e-7, 1e-6, 1e-4, 1e-2):
            yield f"intercept_eig{d:g}", dict(base, i_ld=equicorr(k, d))
    for low in (-1e-3, -1e-9, 0.0, 1e-12, 1e-9, 3e-8, 1e-7, 1e-6, 1e-4):  # V of S across zero and the threshold
        yield f"vld_eig{low:g}", dict(base, v_ld=with_min_eig(rng, m, 1e-4, low))
    for snp_se in (1e-8, 1e-5, 1e-2):
        yield f"snp_se{snp_se:g}", dict(base, snp_se=snp_se)
    missing = se.copy()
    missing[3, 0] = np.nan
    yield "missing_se", dict(base, se=missing)


def run(f):
    try:
        return None, f()
    except Exception as e:  # both routes must raise the same error
        return type(e).__name__, None


def reference_errors(v, eta, old, new):  # relative errors of one SNP against a 40-digit solve
    import mpmath as mp

    mp.mp.dps = 40
    b = mp.matrix(eta.tolist())
    ref = mp.fsum(a * x for a, x in zip(b, mp.lu_solve(mp.matrix(v.tolist()), b)))
    return [float(abs((mp.mpf(float(x)) - ref) / ref)) for x in (old, new)]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference", action="store_true", help="check the worst SNP of each case over 1e-9")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    n_cases = n_matrices = 0
    worst, mismatches, errored = 0.0, [], []
    for k in (1, 2, 3, 6, 13):
        for seed in range(3):
            for name, c in cases(k, seed):
                tag = f"k={k} seed={seed} {name}"
                rng = np.random.default_rng(100 + seed)
                v = gwas.snp_v(c["v_ld"], gwas.snp_v_block(c["se"], c["i_ld"], c["var"], "standard"), c["snp_se"])
                eta = rng.normal(size=v.shape[:2]) * np.sqrt(np.abs(np.einsum("nii->ni", v)))
                n_cases += 1
                n_matrices += len(v)
                e_old, old = run(lambda: gwas._smooth_stack(v.copy()))
                e_new, new = run(lambda: gwas._smooth_v(v.copy(), c["v_ld"], k))
                if e_old or e_new:
                    (mismatches if e_old != e_new else errored).append(f"{tag}: {e_old} / {e_new}")
                    continue
                (va, sm_a), (vn, sm_n, full) = old, new
                if not np.array_equal(sm_a, sm_n) or not np.array_equal(va, vn, equal_nan=True):
                    mismatches.append(f"{tag}: smoothing differs")
                qa = gwas._quad_solve(va, eta)
                qn = gwas._quad_solve_v(vn, c["v_ld"], eta, k, full)
                if not np.array_equal(np.isfinite(qa), np.isfinite(qn)):
                    mismatches.append(f"{tag}: missing positions differ")
                rel = np.where(np.isfinite(qa), np.abs(qa - qn) / np.abs(qa), 0.0)
                worst = max(worst, float(rel.max()))
                if args.reference and rel.max() > 1e-9:
                    i = int(rel.argmax())
                    err_old, err_new = reference_errors(v[i], eta[i], qa[i], qn[i])
                    print(f"{tag}: difference {rel[i]:.1e}, cond {np.linalg.cond(v[i]):.1e}, "
                          f"error full {err_old:.1e}, block {err_new:.1e}", flush=True)
    print(f"cases {n_cases}, matrices {n_matrices:,}, raised by both {len(errored)}, mismatches {len(mismatches)}, "
          f"largest relative difference {worst:.1e}")
    for line in mismatches:
        print(line)


if __name__ == "__main__":
    main()
