"""Genomic SEM on a merged multi-study table: LD scores in, the covariance structure out.

Reads per-chromosome LD scores (``<prefix>@.l2.ldscore.gz`` and ``.l2.M_5_50``, as GenomicSEM
``ldsc()``), joins them to the wide table of ``SumstatsMulti`` by rsID in genome order and
runs :func:`gwaslab_agent.algorithm.sem.ldsc_multi.ldsc_multi`. The studies of the wide table
share one effect allele, so no allele flips are needed here.
"""
from __future__ import annotations

from gwaslab_agent.io.files import chr_path, has_chr_placeholder
from gwaslab_agent.io.formats.tabular import read_delimited
from gwaslab_agent.io.files import read_json, read_text, write_json

import glob

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log


def _sub_chr(prefix: str, chrom: int) -> str:
    # LDSC convention: "@" is the chromosome, else the chromosome is appended
    return chr_path(prefix, chrom) if has_chr_placeholder(prefix) else f"{prefix}{chrom}"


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
        x = read_delimited(path, sep=r"\s+")
        if "L2" not in x.columns:
            raise InputError(f"{path} has no L2 column (Genomic SEM needs single-annotation LD scores)")
        frames.append(x[["CHR", "SNP", "BP", "L2"]])
        content = read_text(_sub_chr(prefix, c) + ".l2.M_5_50")
        m += sum(float(v) for v in content.partition("\n")[0].split())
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
    from gwaslab_agent.algorithm.sem.ldsc_multi import ldsc_multi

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
    from gwaslab_agent.algorithm.sem.ldsc_multi import vech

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
    def arr(a):
        return None if a is None else np.asarray(a, dtype=float).tolist()

    write_json(path, {"format": "gwaslab-gcov-1", "names": list(names), "S": arr(res.S), "V": arr(res.V),
                      "I": arr(res.I), "N": arr(res.N), "m": float(res.m), "S_std": arr(res.S_std),
                      "V_std": arr(res.V_std)})


def read_gcov(path) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]:
    """Read S, V, the LDSC intercepts and the trait names from a file written by :func:`write_gcov`."""
    d = read_json(path)
    if d.get("format") != "gwaslab-gcov-1":
        raise InputError(f"{path} is not a gwaslab covariance structure (estimate_gcov_by_ldsc save_gcov=)")
    return (np.array(d["S"], dtype=float), np.array(d["V"], dtype=float), np.array(d["I"], dtype=float),
            list(d["names"]))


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
    and the model fit (chisq, df, p_chisq, AIC, CFI, SRMR, and Q_Factor: a table of each pair
    of correlated factors, FACTOR_1, FACTOR_2, Q, Q_DF, P).
"""
    from gwaslab_agent.algorithm.sem.fit import commonfactor_model, usermodel
    from gwaslab_agent.algorithm.sem.model import ModelSyntaxError

    _check_names(names)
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
    q_fac = pd.DataFrame(res.q_factor, columns=["FACTOR_1", "FACTOR_2", "Q", "Q_DF", "P"])
    for r in q_fac.itertuples():
        log.write(f" -Q_Factor {r.FACTOR_1}-{r.FACTOR_2}: Q = {r.Q:.4f}, df = {r.Q_DF}, p = {r.P:.4g}")
    return table, {**f, "Q_Factor": q_fac}


def _check_names(names: list[str]) -> None:
    bad = [n for n in names if not n.replace("_", "a").replace(".", "a").isalnum() or n[0].isdigit()]
    if bad:
        raise InputError(f"study names {bad} cannot be model variables; rename the studies (letters, digits, _ or .)")


def _qtrait(s: np.ndarray, v: np.ndarray, names: list[str], indicators: list[str], traits: list[str] | None, *,
            mresid: float, mresid_threshold: float, lsrmr: float, lsrmr_threshold: float, log: Log) -> pd.DataFrame:
    """QTrait of each external trait against the common factor of ``indicators`` (GenomicSEM ``QTrait()``).

Parameters
----------
s, v : numpy.ndarray
    Genetic covariance matrix and the sampling covariance of its lower triangle.
names : list of str
    Trait names.
indicators : list of str
    Traits loading on the common factor (at least three).
traits : list of str, optional
    External traits; every other trait when omitted.
mresid, mresid_threshold, lsrmr, lsrmr_threshold : float
    Outlier and lSRMR thresholds (see ``algorithm.sem.qtrait.qtrait``).
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    One row per external trait (see ``SumstatsMulti.estimate_qtrait``).
"""
    from gwaslab_agent.algorithm.sem.qtrait import qtrait

    _check_names(names)
    if traits is None:
        traits = [n for n in names if n not in indicators]
    unknown = [n for n in list(indicators) + list(traits) if n not in names]
    if unknown:
        raise InputError(f"not studies of the covariance structure: {unknown}; studies: {names}")
    if len(set(indicators)) < 3:
        raise InputError("indicators: at least three studies are needed to identify the common factor")
    if not traits or set(traits) & set(indicators):
        raise InputError("traits: one or more studies that are not indicators")
    log.write(f" -Common factor of {', '.join(indicators)}; external traits: {', '.join(traits)}")
    rows, lam, warn = qtrait(s, v, names, list(indicators), list(traits), mresid=mresid,
                             mresid_threshold=mresid_threshold, lsrmr=lsrmr, lsrmr_threshold=lsrmr_threshold)
    log.write(" -Loadings (latent variance 1): " + ", ".join(f"{k} {x:.4f}" for k, x in lam.items()))
    for w in warn:
        log.warning(f" -{w}")
    out = pd.DataFrame(rows)
    for r in out.itertuples():
        msg = f"rG = {r.RG_CPM:.4f}, Q = {r.Q_CPM:.4f} (df {r.Q_DF_CPM:.0f}), lSRMR = {r.LSRMR_CPM:.4f}"
        if r.UNCONSTRAINED_PATHS != "None":
            msg += f"; heterogeneous, freed {r.UNCONSTRAINED_PATHS}: rG = {r.RG_FUM:.4f}, Q = {r.Q_FUM:.4f}"
        log.write(f" -{r.TRAIT}: {msg}")
    return out


def _gwas_inputs(table: pd.DataFrame, k: int, kinds: list[str], maf_filter: float, log: Log):
    # per-study effects converted as GenomicSEM sumstats(); MAF from the studies' EAF
    from scipy.stats import norm

    from gwaslab_agent.algorithm.sem.gwas import convert_effects

    eaf_cols = [f"EAF_{i}" for i in range(1, k + 1) if f"EAF_{i}" in table]
    if not eaf_cols:
        raise InputError("Genomic SEM GWAS needs allele frequencies (EAF) for var(SNP) = 2·MAF·(1 − MAF)",
                         hint_op="harmonize.check_af")
    eaf = table[eaf_cols].apply(pd.to_numeric, errors="coerce").mean(axis=1).to_numpy()
    maf = np.minimum(eaf, 1 - eaf)
    var = 2 * maf * (1 - maf)
    beta = np.full((len(table), k), np.nan)
    se = np.full_like(beta, np.nan)
    for i, kind in enumerate(kinds, start=1):
        cols = {c: pd.to_numeric(table[f"{c}_{i}"], errors="coerce").to_numpy() for c in ("BETA", "SE", "P", "N", "Z")
                if f"{c}_{i}" in table}
        b = cols.get("BETA", cols.get("Z"))
        if b is None:
            raise InputError(f"study {i} needs BETA (and SE) or Z", hint_op="qc.fill_data")
        if kind == "binary" and ("BETA" not in cols or "SE" not in cols):
            raise InputError(f"study {i} is binary: it needs BETA (log odds ratio) and SE")
        if kind != "binary" and "N" not in cols:
            raise InputError(f"study {i} is {kind}: it needs N")
        p = cols.get("P")
        if p is None:
            z = cols["Z"] if "Z" in cols else cols["BETA"] / cols["SE"]
            p = 2 * norm.sf(np.abs(z))
        beta[:, i - 1], se[:, i - 1] = convert_effects(b, cols.get("SE", np.ones(len(b))), p, cols.get("N"),
                                                         var, kind)
    keep = (maf >= maf_filter) & np.isfinite(beta).all(axis=1) & np.isfinite(se).all(axis=1)
    log.write(f" -Variants with all studies and MAF >= {maf_filter}: {int(keep.sum()):,} of {len(table):,}")
    return keep, beta[keep], se[keep], var[keep], eaf[keep]


def _run_sem_gwas(table: pd.DataFrame, *, s: np.ndarray, v: np.ndarray, i: np.ndarray, names: list[str],
                  kinds: list[str], model: str | None = None, parameter: str | None = None,
                  fix_measurement: bool = True, std_lv: bool = False, gc: str = "standard", analytic: bool = False,
                  maf_filter: float = 0.01, snp_se: float = 5e-4, batch_size: int = 20000,
                  log: Log) -> pd.DataFrame:
    """Multivariate GWAS of the studies of a wide table (GenomicSEM ``commonfactorGWAS``/``userGWAS``).

Parameters
----------
table : pandas.DataFrame
    Wide table (SNPID, CHR, POS, EA, NEA and per study BETA_i, SE_i, P_i, N_i, EAF_i).
s, v, i : numpy.ndarray
    Genetic covariance matrix, its sampling covariance and the LDSC intercepts.
names : list of str
    Study names (model variables).
kinds : list of str
    Per study ``continuous``, ``binary`` or ``linprob``.
model : str, optional
    Model with ``SNP``; the common-factor GWAS when omitted.
parameter : str, optional
    Parameter reported as BETA/SE, e.g. ``F1~SNP``; the first latent variable regressed on
    SNP when omitted.
fix_measurement, std_lv, gc, snp_se, batch_size
    As :func:`gwaslab_agent.algorithm.sem.gwas.user_gwas`.
analytic : bool
    Fit the measurement model once and estimate SNP effects and omnibus Q in closed form.
maf_filter : float
    Drop variants with MAF below this.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    One row per variant: SNPID, rsID, CHR, POS, EA, NEA, EAF, BETA, SE, Z, P, Q_SNP, Q_SNP_DF,
    P_Q_SNP (and CHISQ_MODEL, DF_MODEL, P_MODEL, AIC_MODEL for an iterative user model), CONVERGED,
    NEGATIVE_VARIANCE (a free variance below 0 for that SNP: a Heywood case, unstable estimates).
"""
    from scipy.stats import chi2, norm

    from gwaslab_agent.algorithm.sem.gwas import analytic_gwas, commonfactor_gwas, user_gwas
    from gwaslab_agent.algorithm.sem.model import ModelSyntaxError

    if analytic and (not fix_measurement or gc != "standard"):
        raise InputError("analytic GWAS requires fix_measurement=True and gc='standard'")
    if analytic and batch_size < 1:
        raise InputError("batch_size must be positive")
    k = len(names)
    keep, beta, se, var, eaf = _gwas_inputs(table, k, kinds, maf_filter, log)
    if len(var) == 0:
        raise InputError("no variant has all studies and MAF above the filter")
    try:
        if analytic:
            log.write(" -Estimator: analytic GWAS with fixed measurement and omnibus Q_SNP")
            res = analytic_gwas(s, v, i, names, beta, se, model, std_lv=std_lv, batch_size=batch_size)
        elif model is None:
            log.write(" -Model: common factor of all studies regressed on SNP (commonfactorGWAS)")
            res = commonfactor_gwas(s, v, i, names, beta, se, var, gc=gc, snp_se=snp_se, batch_size=batch_size)
        else:
            res = user_gwas(s, v, i, names, beta, se, var, model, fix_measurement=fix_measurement, std_lv=std_lv,
                            gc=gc, snp_se=snp_se, q_snp=True, batch_size=batch_size)
    except ModelSyntaxError as e:
        raise InputError(f"model: {e}") from e
    if parameter is None:
        cands = [(a, o, b) for a, o, b in zip(res.lhs, res.op, res.rhs) if o == "~" and b == "SNP" and a not in names]
        cands = cands or [(a, o, b) for a, o, b in zip(res.lhs, res.op, res.rhs) if o == "~" and b == "SNP"]
        if not cands:
            raise InputError("the model has no '~ SNP' regression; pass parameter")
        lhs, op_, rhs = cands[0]
    else:
        p = parameter.replace(" ", "")
        op_ = next((o for o in (":=", "=~", "~~", "~") if o in p), None)
        if op_ is None:
            raise InputError(f"parameter {parameter!r} is not 'lhs op rhs'")
        lhs, rhs = p.split(op_, 1)
    try:
        col = res.row(lhs, op_, rhs)
    except KeyError as e:
        raise InputError(str(e.args[0])) from e
    log.write(f" -Reported parameter: {lhs} {op_} {rhs}")
    for w in res.warnings:
        log.warning(f" -{w}")
    base = [c for c in ("SNPID", "rsID", "CHR", "POS", "EA", "NEA") if c in table]
    out = table.loc[keep, base].reset_index(drop=True)
    out["EAF"] = eaf
    out["BETA"], out["SE"] = res.est[:, col], res.se[:, col]
    out["Z"] = out["BETA"] / out["SE"]
    out["P"] = 2 * norm.sf(np.abs(out["Z"]))
    if analytic or model is None:
        q, qdf = res.chisq, res.df
    else:
        q, qdf = res.q_snp.get(lhs, (np.full(len(out), np.nan), np.nan))
        out["CHISQ_MODEL"], out["DF_MODEL"] = res.chisq, res.df
        out["P_MODEL"] = chi2.sf(res.chisq, res.df) if res.df > 0 else np.nan
        out["AIC_MODEL"] = res.aic
    out["Q_SNP"], out["Q_SNP_DF"] = q, qdf
    out["P_Q_SNP"] = chi2.sf(q, qdf) if np.isfinite(qdf) and qdf > 0 else np.nan
    out["CONVERGED"] = res.converged
    out["NEGATIVE_VARIANCE"] = res.negative_variance()
    failed = "could not be estimated" if analytic else "did not converge"
    log.write(f" -{int(res.converged.sum()):,} variants fitted; {int((~res.converged).sum()):,} {failed}")
    return out
