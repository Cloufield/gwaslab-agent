"""Genomic SEM on a merged multi-study table: LD scores in, the covariance structure out.

Reads per-chromosome LD scores (``<prefix>@.l2.ldscore.gz`` and ``.l2.M_5_50``, as GenomicSEM
``ldsc()``), joins them to the wide table of ``SumstatsMulti`` by rsID in genome order and
runs :func:`gwaslab.algorithm.sem.ldsc_multi.ldsc_multi`. The studies of the wide table
share one effect allele, so no allele flips are needed here.
"""
from __future__ import annotations

import glob

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log


def _sub_chr(prefix: str, chrom: int) -> str:
    # LDSC convention: "@" is the chromosome, else the chromosome is appended
    return prefix.replace("@", str(chrom)) if "@" in prefix else f"{prefix}{chrom}"


def read_ld_scores(prefix: str, *, log: Log) -> tuple[pd.DataFrame, float]:
    """Read the LD scores of chromosomes 1-22 and the sum of their ``M_5_50``.

Parameters
----------
prefix : str
    LDSC prefix of the per-chromosome files (``folder/`` or ``folder/@``).
log : Log
    Logger.

Returns
-------
tuple of (pandas.DataFrame, float)
    CHR, SNP, BP and L2 sorted by CHR and BP (stable, as GenomicSEM), and M.
"""
    chroms = [c for c in range(1, 23) if glob.glob(_sub_chr(prefix, c) + ".l2.ldscore*")]
    if not chroms:
        raise InputError(f"no LD score files found at {prefix!r} (expected {_sub_chr(prefix, 1)}.l2.ldscore.gz)")
    frames, m = [], 0.0
    for c in chroms:
        path = glob.glob(_sub_chr(prefix, c) + ".l2.ldscore*")[0]
        x = pd.read_csv(path, sep=r"\s+")
        if "L2" not in x.columns:
            raise InputError(f"{path} has no L2 column (Genomic SEM needs single-annotation LD scores)")
        frames.append(x[["CHR", "SNP", "BP", "L2"]])
        with open(_sub_chr(prefix, c) + ".l2.M_5_50") as f:
            m += sum(float(v) for v in f.readline().split())
    ld = pd.concat(frames, ignore_index=True).sort_values(["CHR", "BP"], kind="stable", ignore_index=True)
    log.write(f" -LD scores: {len(ld):,} SNPs on {len(chroms)} chromosome(s), M = {m:,.0f}")
    return ld, m


def _study_arrays(table: pd.DataFrame, n_studies: int, sample_sizes: list | None) -> tuple[np.ndarray, np.ndarray]:
    z = np.full((len(table), n_studies), np.nan)
    n = np.full((len(table), n_studies), np.nan)
    for i in range(1, n_studies + 1):
        if f"Z_{i}" in table:
            z[:, i - 1] = pd.to_numeric(table[f"Z_{i}"], errors="coerce")
        elif f"BETA_{i}" in table and f"SE_{i}" in table:
            z[:, i - 1] = pd.to_numeric(table[f"BETA_{i}"], errors="coerce") / pd.to_numeric(table[f"SE_{i}"],
                                                                                               errors="coerce")
        else:
            raise InputError(f"study {i} needs Z or BETA and SE", hint_op="qc.fill_data")
        if sample_sizes is not None and sample_sizes[i - 1] is not None:
            n[:, i - 1] = np.where(np.isfinite(z[:, i - 1]), float(sample_sizes[i - 1]), np.nan)
        elif f"N_{i}" in table:
            n[:, i - 1] = pd.to_numeric(table[f"N_{i}"], errors="coerce")
        else:
            raise InputError(f"study {i} has no N column; pass sample_sizes")
    return z, n


def _estimate_gcov_by_ldsc(
    table: pd.DataFrame,
    *,
    names: list[str],
    ref_ld_chr: str,
    w_ld_chr: str | None = None,
    sample_sizes: list | None = None,
    sample_prev: list | None = None,
    population_prev: list | None = None,
    n_blocks: int = 200,
    chisq_max: float | None = None,
    log: Log,
):
    """Multivariable LDSC of the studies of a wide table (GenomicSEM ``ldsc()``).

Parameters
----------
table : pandas.DataFrame
    Wide table with rsID and per study Z_i (or BETA_i and SE_i) and N_i.
names : list of str
    Study names.
ref_ld_chr : str
    LD score prefix.
w_ld_chr : str, optional
    Weight LD score prefix; the LD scores themselves when omitted or equal to ``ref_ld_chr``.
sample_sizes : list, optional
    Per-study N replacing the N columns.
sample_prev, population_prev : list, optional
    Per-study prevalences (None for continuous traits).
n_blocks : int
    Jackknife blocks.
chisq_max : float, optional
    z² filter; ``max(0.001 · max N, 80)`` per study when omitted.
log : Log
    Logger.

Returns
-------
tuple of (GeneticCovariance, pandas.DataFrame)
    The covariance structure and one row per pair of studies (diagonal = heritability).
"""
    from gwaslab.algorithm.sem.ldsc_multi import ldsc_multi

    if "rsID" not in table.columns:
        raise InputError("Genomic SEM LDSC matches LD scores by rsID; the merged table has no rsID",
                         hint_op="harmonize.assign_rsid")
    k = len(names)
    ld, m = read_ld_scores(ref_ld_chr, log=log)
    if w_ld_chr is not None and w_ld_chr != ref_ld_chr:
        w, _ = read_ld_scores(w_ld_chr, log=log)
        ld = ld.merge(w[["SNP", "L2"]].rename(columns={"L2": "wLD"}), on="SNP", how="inner", sort=False)
    else:
        ld = ld.assign(wLD=ld["L2"])
    studies = table.dropna(subset=["rsID"]).drop_duplicates(subset="rsID", keep=False)
    merged = ld.merge(studies.rename(columns={"rsID": "SNP"}), on="SNP", how="inner", sort=False,
                      suffixes=("", "_sumstats"))
    log.write(f" -Variants with LD scores: {len(merged):,} of {len(table):,}")
    z, n = _study_arrays(merged, k, sample_sizes)
    res = ldsc_multi(z, n, merged["L2"].to_numpy(dtype=float), m, wld=merged["wLD"].to_numpy(dtype=float),
                     sample_prev=sample_prev, population_prev=population_prev, n_blocks=n_blocks,
                     chisq_max=chisq_max)
    return res, _summary(res, names, log)


def _summary(res, names: list[str], log: Log) -> pd.DataFrame:
    from gwaslab.algorithm.sem.ldsc_multi import vech

    k = len(names)
    se = np.sqrt(np.diag(res.V))
    se_std = np.sqrt(np.diag(res.V_std)) if res.V_std is not None else np.full(len(se), np.nan)
    pairs = [(t, j) for j in range(k) for t in range(j, k)]
    rows = []
    for s, (t, j) in enumerate(pairs):
        rg = res.S_std[t, j] if res.S_std is not None else np.nan
        rows.append({"TRAIT_1": names[j], "TRAIT_2": names[t], "GCOV": res.S[t, j], "SE": se[s],
                     "RG": rg, "RG_SE": se_std[s] if t != j else np.nan,
                     "INTERCEPT": res.I[t, j], "INTERCEPT_SE": res.intercept_se[t, j],
                     "N_SNP": res.n_snp[t, j], "N": res.N[s]})
    out = pd.DataFrame(rows)
    for j in range(k):
        log.write(f" -{names[j]}: h2 = {res.S[j, j]:.4f} ({se[pairs.index((j, j))]:.4f}), intercept = "
                  f"{res.I[j, j]:.4f}, mean chi2 = {res.mean_chi2[j]:.4f}, {res.n_snp[j, j]:,} SNPs")
    if res.S_std is None:
        log.warning(" -A heritability is not positive: no genetic correlations")
    else:
        for (t, j), r, e in zip(pairs, vech(res.S_std), se_std):
            if t != j:
                log.write(f" -rg {names[j]} ~ {names[t]}: {r:.4f} ({e:.4f})")
    return out


def write_gcov(res, names: list[str], path) -> None:
    """Save a covariance structure (S, V, I, N, m and the standardised S and V) as JSON."""
    import json

    def arr(a):
        return None if a is None else np.asarray(a, dtype=float).tolist()

    with open(path, "w") as f:
        json.dump({"format": "gwaslab-gcov-1", "names": list(names), "S": arr(res.S), "V": arr(res.V),
                   "I": arr(res.I), "N": arr(res.N), "m": float(res.m), "S_std": arr(res.S_std),
                   "V_std": arr(res.V_std)}, f)


def read_gcov(path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Read S, V and the trait names from a file written by :func:`write_gcov`."""
    import json

    with open(path) as f:
        d = json.load(f)
    if d.get("format") != "gwaslab-gcov-1":
        raise InputError(f"{path} is not a gwaslab covariance structure (estimate_gcov_by_ldsc save_gcov=)")
    return np.array(d["S"], dtype=float), np.array(d["V"], dtype=float), list(d["names"])


def _fit_sem(s: np.ndarray, v: np.ndarray, names: list[str], model: str | None, *, std_lv: bool = False,
             fix_resid: bool = True, log: Log) -> tuple[pd.DataFrame, dict]:
    """Fit a Genomic SEM model to S and V (GenomicSEM ``usermodel()``; ``commonfactor()`` without a model).

Parameters
----------
s, v : numpy.ndarray
    Genetic covariance matrix and the sampling covariance of its lower triangle.
names : list of str
    Trait names, the variable names of the model.
model : str, optional
    lavaan model syntax; one common factor of all traits when omitted.
std_lv : bool
    Scale latent variables by fixing their variances to 1.
fix_resid : bool
    Refit with residual variances above 0.0001 when the model does not converge.
log : Log
    Logger.

Returns
-------
tuple of (pandas.DataFrame, dict)
    One row per parameter (LHS, OP, RHS, EST, SE, STD_GENOTYPE, STD_GENOTYPE_SE, STD_ALL, P)
    and the model fit (chisq, df, p_chisq, AIC, CFI, SRMR).
"""
    from gwaslab.algorithm.sem.fit import commonfactor_model, usermodel
    from gwaslab.algorithm.sem.model import ModelSyntaxError

    bad = [n for n in names if not n.replace("_", "a").replace(".", "a").isalnum() or n[0].isdigit()]
    if bad:
        raise InputError(f"study names {bad} cannot be model variables; rename the studies (letters, digits, _ or .)")
    if model is None:
        model = commonfactor_model(names)
        log.write(" -Model: one common factor of all studies (commonfactor)")
    try:
        res = usermodel(s, v, names, model, std_lv=std_lv, fix_resid=fix_resid)
    except ModelSyntaxError as e:
        raise InputError(f"model: {e}") from e
    log.write(f" -Traits in the model: {', '.join(res.names)}")
    for w in res.warnings:
        log.warning(f" -{w}")
    table = pd.DataFrame({"LHS": res.lhs, "OP": res.op, "RHS": res.rhs, "EST": res.est, "SE": res.se,
                          "STD_GENOTYPE": res.std_genotype, "STD_GENOTYPE_SE": res.std_genotype_se,
                          "STD_ALL": res.std_all, "P": res.p_value})
    f = res.modelfit
    if np.isfinite(f["chisq"]):
        log.write(f" -Model fit: chisq = {f['chisq']:.4f}, df = {f['df']:.0f}, p = {f['p_chisq']:.4g}, "
                  f"AIC = {f['AIC']:.4f}, CFI = {f['CFI']:.4f}, SRMR = {f['SRMR']:.4f}")
    return table, dict(f)
