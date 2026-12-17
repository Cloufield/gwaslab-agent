"""Trans-ancestry meta-regression (MR-MEGA model) of a wide multi-study summary-statistics table.

This module was written from the publication and documentation listed in
development/cleanroom/mrmega/SPEC.md, and from black-box comparison with the program's
output, without reference to the MR-MEGA program's source code. The method is that of
Mägi et al. (2017), doi:10.1093/hmg/ddx280; genomic control follows Devlin & Roeder (1999).
"""

from __future__ import annotations

import re
from typing import List, Optional, Sequence

import numpy as np
import pandas as pd

from gwaslab_agent.algorithm.heterogeneity import mrmega as _mm
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log

_STUDY_COLUMN = re.compile(r"^(BETA|SE|EAF|N)_(\d+)$")
_BLOCK = 200_000


def _as_float(series: pd.Series) -> np.ndarray:
    """Float array with nullable values and non-numeric entries as NaN."""
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float, na_value=np.nan)


def _studies(columns) -> List[int]:
    found = {}
    for col in columns:
        m = _STUDY_COLUMN.match(str(col))
        if m:
            found.setdefault(int(m.group(2)), set()).add(m.group(1))
    studies = sorted(k for k, fields in found.items() if fields & {"BETA", "SE", "EAF"})
    if not studies:
        raise UsageError("No study columns found: need BETA_i, SE_i and EAF_i for at least one study i")
    missing = [f"{f}_{k}" for k in studies for f in ("BETA", "SE", "EAF") if f not in found[k]]
    if missing:
        raise UsageError(f"Missing study columns: {', '.join(missing)}")
    return studies


def _output_columns(num_pcs: int, ids: Sequence[str]) -> List[str]:
    cols: List[str] = []
    for t in range(num_pcs + 1):
        cols += [f"beta_{t}", f"se_{t}"]
    for test in ("association", "ancestry_het", "residual_het"):
        cols += [f"chisq_{test}", f"ndf_{test}", f"P-value_{test}"]
    cols += ["lnBF", "Comments", "Ncohort", "Nsample", "EAF", "Effects"]
    cols += list(ids)
    cols += ["BETA", "SE", "P", "Z", "Q_HET", "DOF", "P_HET", "I2_HET"]
    return cols


def _effects(beta: np.ndarray, contrib: np.ndarray) -> np.ndarray:
    chars = np.where(beta > 0, "+", np.where(beta < 0, "-", "0"))
    chars = np.where(contrib, chars, "?").astype("<U1")
    k = chars.shape[1]
    return np.ascontiguousarray(chars).view(f"<U{k}")[:, 0].astype(object)


def meta_regress_mrmega_python(
    sumstats_multi,
    num_pcs: int = 2,
    use_genomic_control: bool = True,
    use_gco: bool = True,
    min_maf: float = 0.01,
    log: Optional[Log] = None,
    selected_marker_snpids: Optional[Sequence[str]] = None,
) -> Optional[pd.DataFrame]:
    r"""Meta-regress per-study effects on ancestry axes derived from allele frequencies.

Parameters
----------
sumstats_multi : pandas.DataFrame or object with ``.data``
    Wide table, one row per aligned variant, with ``CHR``, ``POS`` and per study ``i``
    the columns ``BETA_i``, ``SE_i``, ``EAF_i`` and optionally ``N_i``.
num_pcs : int, default 2
    Number of ancestry axes ``T``.
use_genomic_control : bool, default True
    Correct each study's standard errors by its genomic-control factor before fitting.
use_gco : bool, default True
    Correct the association statistic by a second genomic-control factor after fitting.
min_maf : float, default 0.01
    Minimum minor-allele frequency in every study for automatic marker selection.
log : Log, optional
    Log for progress lines and warnings; a new one is created when omitted.
selected_marker_snpids : list of str, optional
    ``SNPID`` values of the markers used for the ancestry axes instead of the automatic
    one-marker-per-1-Mb selection.

Returns
-------
pandas.DataFrame or None
    One row per variant, sorted by ``CHR`` then ``POS``; empty when the input has no rows.

Raises
------
UsageError
    On a bad input object, missing columns or invalid parameters.

Notes
-----
For each variant, $b_k=\alpha+\sum_t\beta_t x_{kt}+\varepsilon_k$ is fitted over the
contributing studies with weights $s_k^{-2}$; see
:func:`gwaslab_agent.algorithm.heterogeneity.mrmega.meta_regression_fit`. A variant needs
at least $T+3$ contributing studies.

References
----------
Mägi R, et al. (2017). Human Molecular Genetics, 26(18), 3639-3650. doi:10.1093/hmg/ddx280.
"""
    if log is None:
        log = Log()
    data = sumstats_multi if isinstance(sumstats_multi, pd.DataFrame) else getattr(sumstats_multi, "data", None)
    if not isinstance(data, pd.DataFrame):
        raise UsageError("sumstats_multi must be a pandas DataFrame or an object whose .data is one")
    missing = [c for c in ("CHR", "POS") if c not in data.columns]
    if missing:
        raise UsageError(f"Missing required columns: {', '.join(missing)}")
    studies = _studies(data.columns)
    if isinstance(num_pcs, (bool, np.bool_)) or not isinstance(num_pcs, (int, np.integer)) or num_pcs < 0:
        raise UsageError(f"num_pcs must be a non-negative integer, got {num_pcs!r}")
    num_pcs = int(num_pcs)
    if (
        isinstance(min_maf, (bool, np.bool_))
        or not isinstance(min_maf, (int, float, np.integer, np.floating))
        or not np.isfinite(min_maf)
        or not 0 <= min_maf < 0.5
    ):
        raise UsageError(f"min_maf must be a real number in [0, 0.5), got {min_maf!r}")
    if selected_marker_snpids is not None and "SNPID" not in data.columns:
        raise UsageError("selected_marker_snpids needs a SNPID column")

    ids = [c for c in ("SNPID", "CHR", "POS", "EA", "NEA") if c in data.columns]
    columns = _output_columns(num_pcs, ids)
    n = len(data)
    if n == 0:
        return pd.DataFrame(columns=columns)

    k_all = len(studies)
    t = num_pcs
    log.write(f" -MR-MEGA meta-regression: {n} variants, {k_all} studies ({studies}), {t} ancestry axes")

    beta = np.column_stack([_as_float(data[f"BETA_{k}"]) for k in studies])
    se = np.column_stack([_as_float(data[f"SE_{k}"]) for k in studies])
    eaf = np.column_stack([_as_float(data[f"EAF_{k}"]) for k in studies])
    nn = np.column_stack([
        _as_float(data[f"N_{k}"]) if f"N_{k}" in data.columns else np.full(n, np.nan) for k in studies
    ])
    with np.errstate(invalid="ignore"):
        contrib = (
            np.isfinite(beta) & np.isfinite(se) & np.isfinite(eaf) & (se > 0) & (eaf >= 0) & (eaf <= 1)
        )
    kj = contrib.sum(axis=1)

    # Descriptive columns, filled for every variant.
    n_ok = contrib & np.isfinite(nn) & (nn >= 0)
    n_use = np.where(n_ok, nn, 0.0)
    n_sum = n_use.sum(axis=1)
    eaf0 = np.where(contrib, eaf, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        eaf_w = (n_use * eaf0).sum(axis=1) / n_sum
        eaf_u = eaf0.sum(axis=1) / kj
    pooled_eaf = np.where(n_sum > 0, eaf_w, eaf_u)
    pooled_eaf[kj == 0] = np.nan
    effects = _effects(np.where(contrib, beta, 0.0), contrib)

    # Input genomic control.
    se_fit = np.where(contrib, se, np.nan)
    if use_genomic_control:
        for i, k in enumerate(studies):
            m = contrib[:, i]
            lam = _mm.genomic_control_lambda((beta[m, i] / se[m, i]) ** 2, df=1) if m.any() else float("nan")
            log.write(f" -Study {k}: genomic-control lambda = {lam:.4f}")
            if np.isfinite(lam) and lam > 1:
                se_fit[:, i] = se_fit[:, i] * np.sqrt(lam)

    comments = np.full(n, "", dtype=object)
    comments[kj == 0] = "NoValidStudies"
    axes = np.zeros((k_all, 0))
    fit_possible = True
    if t > k_all - 3:
        log.warning(f" -num_pcs={t} needs at least {t + 3} studies but the input has {k_all}; nothing is fitted")
        comments[kj > 0] = "SmallCohortCount"
        fit_possible = False
    elif t > 0:
        eligible = contrib.all(axis=1)
        if selected_marker_snpids is not None:
            wanted = pd.Index(pd.unique(pd.Series(list(selected_marker_snpids), dtype=object)))
            snp = data["SNPID"].astype(object)
            listed = snp.isin(wanted).to_numpy()
            found = int(wanted.isin(snp).sum())
            markers = np.flatnonzero(listed & eligible)
            log.write(
                f" -Ancestry markers from the given list: {found} of {len(wanted)} IDs found, "
                f"{markers.size} rows usable; {len(wanted) - found} IDs absent"
            )
        else:
            markers = _mm.select_bin_markers(
                _as_float(data["CHR"]),
                _as_float(data["POS"]),
                eaf,
                eligible,
                float(min_maf),
                snpid=data["SNPID"].to_numpy() if "SNPID" in data.columns else None,
            )
            log.write(f" -Ancestry markers: {markers.size} (one per 1 Mb bin, MAF >= {min_maf} in every study)")
        if markers.size == 0:
            log.warning(" -No usable markers for the ancestry axes")
            comments[(kj > 0)] = "NoAncestryMarkers"
            fit_possible = False
        else:
            dist = _mm.eaf_distance_matrix(eaf[markers])
            axes, eigval = _mm.mds_axes(dist, t)
            lead = eigval[0]
            for a in range(t):
                if lead <= 0 or eigval[a] <= 1e-12 * lead:
                    log.warning(f" -Ancestry axis {a + 1} is degenerate (eigenvalue {eigval[a]:.3g})")
                if a + 1 < t and lead > 0 and abs(eigval[a] - eigval[a + 1]) <= 1e-10 * lead:
                    log.warning(f" -Ancestry axes {a + 1} and {a + 2} have tied eigenvalues; their rotation is arbitrary")
            for k, row in zip(studies, axes):
                log.write(f" -Study {k} axes: " + ", ".join(f"{v:.6g}" for v in row))

    p = t + 1
    coef = np.full((n, p), np.nan)
    coef_se = np.full((n, p), np.nan)
    assoc = np.full(n, np.nan)
    anc = np.full(n, np.nan)
    res = np.full(n, np.nan)
    if fit_possible:
        small = (comments == "") & (kj < t + 3)
        comments[small] = "SmallCohortCount"
        todo = np.flatnonzero(comments == "")
        if todo.size:
            mask = contrib[todo]
            if k_all <= 62:
                codes = mask.astype(np.int64) @ (np.int64(1) << np.arange(k_all, dtype=np.int64))
                _, inverse = np.unique(codes, return_inverse=True)
            else:
                _, inverse = np.unique(mask, axis=0, return_inverse=True)
            inverse = np.asarray(inverse).ravel()
            order = np.argsort(inverse, kind="stable")
            bounds = np.flatnonzero(np.diff(inverse[order])) + 1
            for group in np.split(order, bounds):
                cols = np.flatnonzero(mask[group[0]])
                rows_all = todo[group]
                for start in range(0, rows_all.size, _BLOCK):
                    rows = rows_all[start:start + _BLOCK]
                    fit = _mm.meta_regression_fit(
                        beta[np.ix_(rows, cols)], se_fit[np.ix_(rows, cols)], axes[cols]
                    )
                    coef[rows] = fit["coef"]
                    coef_se[rows] = fit["se"]
                    assoc[rows] = fit["chisq_association"]
                    anc[rows] = fit["chisq_ancestry_het"]
                    res[rows] = fit["chisq_residual_het"]
                    comments[rows[fit["collinear"]]] = "collinear"
        fitted = comments == ""
        bad = fitted & ~(
            np.isfinite(coef).all(axis=1)
            & np.isfinite(coef_se).all(axis=1)
            & np.isfinite(assoc)
            & np.isfinite(anc)
            & np.isfinite(res)
        )
        comments[bad] = "NumericalFailure"
        n_coll = int((comments == "collinear").sum())
        if n_coll:
            log.warning(f" -{n_coll} variants have a rank-deficient design (collinear)")
    fitted = comments == ""
    for arr in (assoc, anc, res):
        arr[~fitted] = np.nan
    coef[~fitted] = np.nan
    coef_se[~fitted] = np.nan

    lnbf = _mm.mrmega_lnbf(assoc, t, kj)
    lnbf[~fitted] = np.nan
    if use_gco:
        lam_out = _mm.genomic_control_lambda(assoc[fitted], df=t + 1) if fitted.any() else float("nan")
        log.write(f" -Output genomic-control lambda = {lam_out:.4f}")
        if np.isfinite(lam_out) and lam_out > 1:
            assoc = assoc / lam_out

    df_assoc = np.where(fitted, float(t + 1), np.nan)
    df_anc = np.where(fitted, float(t), np.nan)
    df_res = np.where(fitted, (kj - t - 1).astype(float), np.nan)
    p_assoc = _mm.chisq_pvalue(assoc, df_assoc)
    p_anc = _mm.chisq_pvalue(anc, df_anc)
    p_res = _mm.chisq_pvalue(res, df_res)
    log.write(f" -Fitted {int(fitted.sum())} of {n} variants")

    out = {}
    for a in range(p):
        out[f"beta_{a}"] = coef[:, a]
        out[f"se_{a}"] = coef_se[:, a]
    out.update({
        "chisq_association": assoc, "ndf_association": df_assoc, "P-value_association": p_assoc,
        "chisq_ancestry_het": anc, "ndf_ancestry_het": df_anc, "P-value_ancestry_het": p_anc,
        "chisq_residual_het": res, "ndf_residual_het": df_res, "P-value_residual_het": p_res,
        "lnBF": lnbf,
        "Comments": comments,
        "Ncohort": kj.astype(np.int64),
        "Nsample": np.rint(n_sum).astype(np.int64),
        "EAF": pooled_eaf,
        "Effects": effects,
    })
    result = pd.DataFrame(out)
    for c in ids:
        result[c] = data[c].reset_index(drop=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = coef[:, 0] / coef_se[:, 0]
        i2 = np.where(res > 0, np.maximum(0.0, (res - df_res) / res), np.where(res == 0, 0.0, np.nan))
    result["BETA"] = coef[:, 0]
    result["SE"] = coef_se[:, 0]
    result["P"] = p_assoc
    result["Z"] = z
    result["Q_HET"] = res
    result["DOF"] = df_res
    result["P_HET"] = p_res
    result["I2_HET"] = i2
    result = result[columns]

    chr_key = _as_float(data["CHR"])
    pos_key = _as_float(data["POS"])
    order = np.lexsort((pos_key, chr_key))
    return result.iloc[order].reset_index(drop=True)


def meta_regress_mrmega(
    sumstats_multi,
    num_pcs: int = 2,
    use_genomic_control: bool = True,
    use_gco: bool = True,
    min_maf: float = 0.01,
    log: Optional[Log] = None,
    selected_marker_snpids: Optional[Sequence[str]] = None,
) -> Optional[pd.DataFrame]:
    """Alias of :func:`meta_regress_mrmega_python`.

Parameters
----------
sumstats_multi : pandas.DataFrame or object with ``.data``
    Wide multi-study table.
num_pcs : int, default 2
    Number of ancestry axes.
use_genomic_control : bool, default True
    Apply input genomic control.
use_gco : bool, default True
    Apply output genomic control.
min_maf : float, default 0.01
    Minimum MAF for automatic marker selection.
log : Log, optional
    Log for progress lines.
selected_marker_snpids : list of str, optional
    Markers for the ancestry axes.

Returns
-------
pandas.DataFrame or None
    See :func:`meta_regress_mrmega_python`.
"""
    return meta_regress_mrmega_python(
        sumstats_multi,
        num_pcs=num_pcs,
        use_genomic_control=use_genomic_control,
        use_gco=use_gco,
        min_maf=min_maf,
        log=log,
        selected_marker_snpids=selected_marker_snpids,
    )
