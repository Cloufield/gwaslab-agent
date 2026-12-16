"""Analytic SEM GWAS before and after the latent-path change, through the public route, on synthetic studies.

Run once on each checkout, then compare:
    PYTHONPATH=<old>/src python benchmarks/check_sem_gwas_paths.py run old.pkl
    PYTHONPATH=<new>/src python benchmarks/check_sem_gwas_paths.py run new.pkl
    python benchmarks/check_sem_gwas_paths.py compare old.pkl new.pkl --figure equivalence.png
    PYTHONPATH=<new>/src python benchmarks/check_sem_gwas_paths.py iterative --figure iterative.png
The last command plots the two newly accepted model types against the iterative fit.
"""

from __future__ import annotations

import argparse
import pickle

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.sem.fit import vech_pairs
from gwaslab_agent.analysis.genomicsem import _run_sem_gwas
from gwaslab_agent.common.log import Log

N_VARIANTS = 20_000


def make(k: int, p: int, seed: int = 0, n: int = N_VARIANTS):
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
    maf = np.minimum(eaf, 1 - eaf)
    table = {"SNPID": [f"rs{j}" for j in range(n)], "CHR": 1, "POS": np.arange(n), "EA": "A", "NEA": "G"}
    for t in range(1, k + 1):
        n_study = rng.uniform(5e4, 4e5, n)
        se = 1 / np.sqrt(n_study * 2 * maf * (1 - maf))
        table |= {f"BETA_{t}": se * rng.normal(size=n), f"SE_{t}": se, f"N_{t}": n_study, f"EAF_{t}": eaf}
    names = [f"t{t + 1}" for t in range(k)]
    measurement = [f"F{f + 1} =~ " + " + ".join(names[t] for t in np.flatnonzero(groups == f)) for f in range(p)]
    return pd.DataFrame(table), dict(s=s, v=v, i=i, names=names, kinds=["continuous"] * k), measurement


def model_text(measurement, effects, extra=()):
    return "\n".join([*measurement, *extra, *[f"{f} ~ SNP" for f in effects]])


def cases():
    """(name, table, keyword arguments) of inputs the previous code accepted or rejected."""
    for k, p in ((3, 1), (6, 2), (13, 5)):
        table, kw, meas = make(k, p)
        factors = [f"F{f + 1}" for f in range(p)]
        yield f"{k} studies, {p} factor(s)", table, kw | dict(model=model_text(meas, factors))
    table, kw, meas = make(6, 2)
    base = model_text(meas, ["F1", "F2"])
    yield "std_lv", table, kw | dict(model=base, std_lv=True)
    yield "cross-loading", table, kw | dict(model=model_text([meas[0], meas[1] + " + t1"], ["F1", "F2"]))
    yield "one SNP effect only", table, kw | dict(model=model_text(meas, ["F2"]))
    yield "fixed factor covariance", table, kw | dict(model=model_text(meas, ["F1", "F2"], ["F1 ~~ 0*F2"]))
    yield "parameter F2", table, kw | dict(model=base, parameter="F2~SNP")
    yield "batch size 7", table.iloc[:2000], kw | dict(model=base, batch_size=7)
    rng = np.random.default_rng(1)
    corr = np.full((6, 6), 0.6) + 0.4 * np.eye(6)
    yield "correlated intercept", table, kw | dict(model=base, i=corr)
    bad = np.full((6, 6), 0.9) + 0.1 * np.eye(6)
    bad[0, 1] = bad[1, 0] = -0.9
    yield "non positive definite intercept (smoothed)", table, kw | dict(model=base, i=bad)
    s = kw["s"].copy()
    s[0, 0] = 0.01
    yield "non positive definite S (smoothed)", table, kw | dict(model=base, s=s)
    spread = table.copy()  # continuous studies: the SE used follows from N and the allele frequency, so spread N
    maf = np.minimum(spread["EAF_1"], 1 - spread["EAF_1"])
    for t in range(1, 7):
        spread[f"N_{t}"] *= 10.0 ** rng.uniform(-12, 12, len(spread))
        spread[f"SE_{t}"] = 1 / np.sqrt(spread[f"N_{t}"] * 2 * maf * (1 - maf))
        spread[f"BETA_{t}"] = spread[f"SE_{t}"] * rng.normal(size=len(spread))
    yield "SEs spread over 12 orders (near singular)", spread, kw | dict(model=base)
    holes = table.copy()
    for t in range(1, 7):
        for column, value in (("BETA", np.nan), ("SE", np.nan), ("SE", 0.0), ("SE", -1.0), ("BETA", np.inf)):
            holes.loc[rng.choice(len(holes), 20, replace=False), f"{column}_{t}"] = value
    yield "missing and invalid values", holes, kw | dict(model=base)
    # rejected inputs: the errors must stay
    for label, model in (("error: regression between studies", base + "\nt2 ~ t1"),
                         ("error: SNP effect on a study", base + "\nt1 ~ SNP"),
                         ("error: fixed SNP effect", "\n".join([*meas, "F1 ~ 0.5*SNP", "F2 ~ SNP"])),
                         ("error: not identified", "F1 =~ t1 + t2\nF1 ~ SNP"),
                         ("error: no SNP effect", "\n".join(meas)),
                         ("error: unknown variable", model_text([meas[0], meas[1] + " + t9"], ["F1", "F2"]))):
        yield label, table.iloc[:100], kw | dict(model=model)


def run(path: str) -> None:
    results = {}
    for name, table, kw in cases():
        log = Log(verbose=False)
        try:
            out = _run_sem_gwas(table, analytic=True, log=log, **kw)
            warnings = [line.split("#WARNING!")[1].strip() for line in log.log_text.splitlines() if "#WARNING!" in line]
            results[name] = ("ok", out, warnings)
        except Exception as e:  # noqa: BLE001 - the errors are part of what is compared
            results[name] = ("error", f"{type(e).__name__}: {e}", [])
    with open(path, "wb") as handle:
        pickle.dump(results, handle)


def scatter(figure_path, panels):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(panels), figsize=(4 * len(panels), 3.9))
    for ax, (title, x, y, scale, xlabel, ylabel) in zip(np.atleast_1d(axes), panels):
        keep = np.isfinite(x) & np.isfinite(y)
        x, y = x[keep], y[keep]
        lim = (min(x.min(), y.min()), max(x.max(), y.max()))
        ax.plot(lim, lim, color="0.6", lw=0.8, zorder=1)
        ax.scatter(x, y, s=3, color="#1f4e79", linewidths=0, rasterized=True, zorder=2)
        if scale == "symlog":
            ax.set_xscale(scale, linthresh=1e-2)
            ax.set_yscale(scale, linthresh=1e-2)
            ticks = [-100, -1, 0, 1, 100]
            ax.set_xticks(ticks)
            ax.set_yticks(ticks)
        else:
            ax.set_xscale(scale)
            ax.set_yscale(scale)
        ax.set(title=f"{title} (n = {len(x):,})", xlabel=xlabel, ylabel=ylabel)
    fig.tight_layout()
    fig.savefig(figure_path, dpi=200)


def compare(old_path: str, new_path: str, figure_path: str) -> None:
    with open(old_path, "rb") as a, open(new_path, "rb") as b:
        old, new = pickle.load(a), pickle.load(b)
    assert old.keys() == new.keys()
    pooled = {c: ([], []) for c in ("BETA", "SE", "Q_SNP")}
    for name in old:
        kind_a, a, warn_a = old[name]
        kind_b, b, warn_b = new[name]
        if kind_a == "error" or kind_b == "error":
            print(f"| {name} | - | {'same error' if a is not None and str(a) == str(b) else 'DIFFERENT'} |")
            if str(a) != str(b):
                print(f"    before: {a}\n    after:  {b}")
            continue
        assert list(a.columns) == list(b.columns) and len(a) == len(b), name
        differ, worst = [], 0.0
        for column in a.columns:
            x, y = a[column], b[column]
            if pd.api.types.is_float_dtype(x):
                x, y = x.to_numpy(float), y.to_numpy(float)
                if not np.array_equal(x, y, equal_nan=True):
                    differ.append(column)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        worst = max(worst, np.nanmax(np.where(x == y, 0, np.abs(x - y) / np.abs(x))))
                    assert np.array_equal(np.isnan(x), np.isnan(y)), (name, column)
            elif not x.equals(y):
                differ.append(column)
        for column, (xs, ys) in pooled.items():
            xs.append(a[column].to_numpy(float))
            ys.append(b[column].to_numpy(float))
        verdict = "all columns bit-identical" if not differ else f"DIFFERENT {differ} max {worst:.1e}"
        same_warnings = "same warnings" if warn_a == warn_b else "WARNINGS DIFFER"
        print(f"| {name} | {len(a):,} rows, {int(a['CONVERGED'].sum()):,} fitted | {verdict}, {same_warnings} |")
    scatter(figure_path, [(c, np.concatenate(xs), np.concatenate(ys), scale, "previous code", "this change")
                          for (c, (xs, ys)), scale in zip(pooled.items(), ("symlog", "log", "log"))])


def iterative(figure_path: str) -> None:
    panels = []
    table, kw, meas = make(9, 3)
    factors = ["F1", "F2", "F3"]
    models = {"second-order factor": ("\n".join([*meas, "H =~ 1*F1 + 1*F2 + 1*F3", "H ~ SNP"]), ["H~SNP"]),
              "factor regression": (model_text(meas, factors, ["F2 ~ F1"]), [f"{f}~SNP" for f in factors])}
    for label, (model, parameters) in models.items():
        z = {True: [], False: []}
        for flag in (True, False):
            for parameter in parameters:
                out = _run_sem_gwas(table, analytic=flag, model=model, parameter=parameter,
                                    log=Log(verbose=False), **kw)
                z[flag].append(out["Z"].to_numpy(float))
        x, y = np.concatenate(z[False]), np.concatenate(z[True])
        print(f"| {label} | {len(x):,} effects | largest |z difference| {np.nanmax(np.abs(x - y)):.2e} |")
        panels.append((label, x, y, "linear", "z, iterative fit", "z, analytic"))
    scatter(figure_path, panels)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["run", "compare", "iterative"])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--figure")
    args = ap.parse_args()
    if args.step == "run":
        run(args.files[0])
    elif args.step == "compare":
        compare(*args.files, args.figure)
    else:
        iterative(args.figure)


if __name__ == "__main__":
    main()
