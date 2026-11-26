"""SuSiE-RSS fine-mapping in Python (no R), one locus per row of a fine-mapping file list.

The maths is in :mod:`gwaslab_agent.algorithm.finemapping.susie`; this module reads the locus
sumstats and LD matrices written by ``calculate_ld_matrix`` / ``extract_ld_matrix`` and
returns the same PIP table as the susieR backend (:mod:`gwaslab_agent.analysis.r.susie`).
"""
from __future__ import annotations

from gwaslab_agent.io.formats.tabular import write_delimited

import os
from typing import Any

import numpy as np
import pandas as pd

from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log


def _locus_sample_size(locus: pd.DataFrame, lead: Any) -> int:
    """Floor of the mean non-missing N of a locus file; InputError when there is none."""
    n = pd.to_numeric(locus["N"], errors="coerce") if "N" in locus else pd.Series(dtype=float)
    n = n[np.isfinite(n)]
    if n.empty:
        raise InputError(f"Locus {lead}: the locus file has no N; pass n=")
    return int(np.floor(n.mean()))


def _pipcs_table(fit: Any, snpids: pd.Series) -> pd.DataFrame:
    """The ``summary(fit)$vars`` table of susieR: variable, variable_prob, cs."""
    p = len(fit.pip)
    vars_ = pd.DataFrame({"variable": np.arange(1, p + 1), "variable_prob": fit.pip,
                          "cs": np.full(p, -1, dtype=int)})
    for members, idx in zip(fit.cs, fit.cs_index):
        vars_.loc[members, "cs"] = int(idx)
    if len(fit.cs) > 0:
        vars_ = vars_.sort_values("variable_prob", ascending=False, kind="stable")
    vars_["SNPID"] = snpids.to_numpy()[vars_["variable"].to_numpy() - 1]
    return vars_.reset_index(drop=True)


def _run_susie_rss_python(
    sumstats: pd.DataFrame,
    *,
    filelist: str | None,
    mode: str = "bs",
    out_dir: str | None = None,
    max_iter: int = 100,
    min_abs_corr: float = 0.5,
    refine: bool = False,
    L: int = 10,
    fillldna: bool = False,
    n: int | None = None,
    delete: bool = False,
    susie_kwargs: dict | None = None,
    show_diagnostic: bool = True,
    diagnostics: list | None = None,
    log: Log,
) -> pd.DataFrame:
    """Run SuSiE-RSS (numpy port of ``susieR::susie_rss``) for each locus of a file list.

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics; SNPID, CHR and POS are merged into the results.
filelist : str or None
    File list (columns SNPID, LD_R_MATRIX, LOCUS_SUMSTATS, STUDY). None returns an empty table.
mode : str
    ``bs`` (BETA and SE) or ``z`` (Z) as input.
out_dir : str, optional
    Directory of the per-locus ``.pipcs`` files; next to each locus file when omitted.
max_iter, min_abs_corr, refine, L
    Passed to :func:`gwaslab_agent.algorithm.finemapping.susie.susie_rss`.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero.
n : int, optional
    Sample size; when omitted, the floor of the mean of the non-missing N of the locus
    file. InputError when the locus file has no N column or no non-missing N.
delete : bool
    Do not keep the per-locus ``.pipcs`` files.
susie_kwargs : dict, optional
    Extra keyword arguments of ``susie_rss`` (for example ``{"coverage": 0.9}``).
show_diagnostic : bool
    Run the ``kriging_rss`` LD-consistency check and log its result.
diagnostics : list, optional
    When given (and ``delete`` is False), receives ``(png_path, table, lambda)`` per locus:
    the file the R backend would write its diagnostic plot to, and the ``kriging_rss``
    table (SNPID, z, condmean, logLR) for the op to draw.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    N_SNP, PIP, CREDIBLE_SET_INDEX, SNPID, LOCUS, STUDY, CHR, POS.
"""
    from gwaslab_agent.algorithm.finemapping.susie import kriging_rss, susie_rss
    from gwaslab_agent.analysis.r.susie import _prepare_paths

    if filelist is None:
        log.write(" -File path is None.")
        return pd.DataFrame()
    filelist_df = read_ld_filelist(filelist)
    kwargs = dict(susie_kwargs or {})
    parts = []
    for _, row in filelist_df.iterrows():
        checked = read_locus_ld(row, filelist, fillldna=fillldna, log=log)
        study, locus_file, ld_file = row["STUDY"], str(checked.sumstats_path), str(checked.matrix_path)
        log.write(" -Running for: {} - {}".format(row["SNPID"], study))
        log.write(f"  -Locus sumstats:{locus_file}")
        log.write(f"  -LD r matrix:{ld_file}")
        locus, R = checked.sumstats, checked.matrix
        n_locus = n if n is not None else _locus_sample_size(locus, row["SNPID"])
        columns = {"z": "Z"} if mode == "z" else {"bhat": "BETA", "shat": "SE"}
        inputs = {key: pd.to_numeric(locus[col], errors="coerce").to_numpy(dtype=float) for key, col in columns.items()}
        if not all(np.isfinite(v).all() for v in inputs.values()):
            raise InputError(f"Locus {row['SNPID']}: missing or non-finite {'/'.join(columns.values())} "
                             "in the locus file; drop those variants and their LD rows")
        log.write("  -susie_rss({}, n={}, L={}, max_iter={}, min_abs_corr={}, refine={}{})".format(
            "z" if mode == "z" else "bhat, shat", n_locus, L, max_iter, min_abs_corr, refine,
            "".join(f", {k}={v!r}" for k, v in kwargs.items())))
        try:
            fit = susie_rss(R=R, n=n_locus, L=L, max_iter=max_iter, min_abs_corr=min_abs_corr,
                            refine=refine, **inputs, **kwargs)
        except ValueError as e:
            log.warning("  -SuSiE failed for {} ({}): {}".format(row["SNPID"], study, e))
            continue
        if not fit.converged:
            log.warning(f"  -IBSS did not converge in {max_iter} iterations; check the LD matrix "
                        "against the summary statistics")
        log.write(f"  -Converged in {fit.niter} iterations; {len(fit.cs)} credible set(s)")
        pip_cs = _pipcs_table(fit, locus["SNPID"])
        pip_cs["LOCUS"] = row["SNPID"]
        pip_cs["STUDY"] = study
        if show_diagnostic:
            z = inputs["z"] if mode == "z" else inputs["bhat"] / inputs["shat"]
            k = kriging_rss(z, R, n=n_locus)
            flagged = locus["SNPID"].to_numpy()[(k["logLR"] > 2) & (np.abs(k["z"]) > 2)]
            log.write("  -LD consistency (kriging_rss): lambda = {:.4g}; {} possible allele "
                      "flip(s){}".format(k["s"], len(flagged),
                                         ": " + ", ".join(map(str, flagged[:10])) if len(flagged) else ""))
        if not delete:
            with log.muted():
                paths = _prepare_paths(row, locus_file, study, out_dir, log)
            pipcs_file = os.path.join(paths["working_dir"], paths["pipcs_basename"])
            write_delimited(pip_cs, pipcs_file, index=False, sep=",")
            log.write(f"  -SuSiE result summary to: {pipcs_file}")
            if show_diagnostic and diagnostics is not None:
                table = pd.DataFrame({"SNPID": locus["SNPID"].to_numpy(), "z": k["z"],
                                      "condmean": k["condmean"], "logLR": k["logLR"]})
                diagnostics.append((os.path.join(paths["working_dir"], paths["diagnostic_basename"]),
                                    table, float(k["s"])))
        parts.append(pip_cs)

    if not parts:
        return pd.DataFrame()
    out = pd.concat(parts, ignore_index=True).rename(columns={
        "variable": "N_SNP", "variable_prob": "PIP", "cs": "CREDIBLE_SET_INDEX"})
    return pd.merge(out, sumstats[["SNPID", "CHR", "POS"]], on="SNPID", how="left")
