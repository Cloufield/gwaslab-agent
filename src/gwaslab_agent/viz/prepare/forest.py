"""Forest-plot rows: study estimates, inverse-variance fixed-effect summary, Cochran's Q.

pandas/numpy only. Used by :func:`gwaslab_agent.viz.plots.forest.plot_forest`.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError

Z975 = 1.959963984540054  # scipy.stats.norm.ppf(0.975)
SUMMARY_LABEL = "Fixed effect"


def fixed_effect(beta: np.ndarray, se: np.ndarray) -> dict:
    """Inverse-variance fixed-effect estimate and Cochran's Q heterogeneity.

    Returns
    -------
    dict
        ``BETA``, ``SE``, ``Q``, ``Q_DF``, ``Q_P``, ``I2`` (percent; 0 when Q <= df).
    """
    from scipy.stats import chi2

    from gwaslab_agent.algorithm.heterogeneity.meta import fixed_effect_meta

    beta = np.asarray(beta, dtype=float)
    se = np.asarray(se, dtype=float)
    b, s, _, _ = fixed_effect_meta(beta, se)
    # Cochran's Q over k studies (the algorithm layer has only the two-study form).
    q = float(np.sum((beta - b) ** 2 / se ** 2))
    dof = len(beta) - 1
    qp = float(chi2.sf(q, dof)) if dof > 0 else float("nan")
    i2 = max(0.0, (q - dof) / q * 100.0) if q > 0 else 0.0
    return {"BETA": b, "SE": s, "Q": q, "Q_DF": dof, "Q_P": qp, "I2": i2}


def forest_rows(data: pd.DataFrame, *, study_col: str, beta_col: str = "beta", se_col: str = "se",
                group_col: Optional[str] = None, meta: bool = True) -> pd.DataFrame:
    """One row per study (and one summary row per group when ``meta``).

    Parameters
    ----------
    data : DataFrame
        One row per study.
    study_col, beta_col, se_col : str
        Columns with the study label, effect (log scale for ratios) and standard error.
    group_col : str, optional
        Column splitting studies into groups; one group when omitted.
    meta : bool
        Add the fixed-effect summary row (with Q, Q_DF, Q_P, I2) per group.

    Returns
    -------
    DataFrame
        ``GROUP``, ``LABEL``, ``BETA``, ``SE``, ``CI_L``, ``CI_U``, ``WEIGHT`` (inverse
        variance relative to the largest in the group, 0-1), ``SUMMARY`` (bool), ``ROW`` (0 = top
        row of the group), and ``Q``, ``Q_DF``, ``Q_P``, ``I2`` on summary rows. Studies
        with a missing or non-finite effect, or a missing, non-finite or non-positive SE,
        are dropped; a missing group is shown as ``"NA"``; groups keep their first-seen order.

    Raises
    ------
    InputError
        Missing columns, empty table, or no study with an effect and SE.
    """
    missing = [c for c in (study_col, beta_col, se_col) if c not in data.columns]
    if group_col is not None and group_col not in data.columns:
        missing.append(group_col)
    if missing:
        raise InputError(f"forest table has no column(s) {', '.join(missing)}; "
                         f"columns: {', '.join(map(str, data.columns))}")
    beta_all = pd.to_numeric(data[beta_col], errors="coerce").to_numpy(dtype=float)
    se_all = pd.to_numeric(data[se_col], errors="coerce").to_numpy(dtype=float)
    with np.errstate(invalid="ignore"):
        valid = np.isfinite(beta_all) & np.isfinite(se_all) & (se_all > 0)
    df = data.loc[valid]
    if df.empty:
        raise InputError("forest table has no study with a finite effect and a positive standard error")
    if group_col is not None:
        groups = df[group_col].map(lambda v: "NA" if pd.isna(v) else str(v))
    else:
        groups = pd.Series("", index=df.index)
    out = []
    for name in pd.unique(groups):
        g = df.loc[groups == name]
        beta = g[beta_col].to_numpy(dtype=float)
        se = g[se_col].to_numpy(dtype=float)
        w = 1.0 / se ** 2
        rows = pd.DataFrame({"GROUP": str(name), "LABEL": g[study_col].astype("string").to_numpy(),
                             "BETA": beta, "SE": se, "WEIGHT": w / w.max(), "SUMMARY": False})
        if meta and len(g) > 0:
            fe = fixed_effect(beta, se)
            rows = pd.concat([rows, pd.DataFrame([{"GROUP": str(name), "LABEL": SUMMARY_LABEL,
                                                   "BETA": fe["BETA"], "SE": fe["SE"], "WEIGHT": np.nan,
                                                   "SUMMARY": True, "Q": fe["Q"], "Q_DF": fe["Q_DF"],
                                                   "Q_P": fe["Q_P"], "I2": fe["I2"]}])],
                             ignore_index=True)
        rows["ROW"] = np.arange(len(rows))
        out.append(rows)
    res = pd.concat(out, ignore_index=True)
    for c in ("Q", "Q_DF", "Q_P", "I2"):
        if c not in res.columns:
            res[c] = np.nan
    res["CI_L"] = res["BETA"] - Z975 * res["SE"]
    res["CI_U"] = res["BETA"] + Z975 * res["SE"]
    return res
