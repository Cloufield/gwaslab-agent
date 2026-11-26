"""coloc.abf and coloc.susie in Python (no R), one locus at a time.

The maths is in :mod:`gwaslab_agent.algorithm.finemapping.coloc`. ``_run_coloc_susie_python``
reads the locus tables and LD matrices of a fine-mapping file list and returns the same
table as the R backend (:mod:`gwaslab_agent.analysis.r.coloc`); ``_run_coloc_abf_python`` needs
no LD and works on the merged table directly.
"""
from __future__ import annotations

from gwaslab_agent.io.formats.tabular import write_delimited

import os
from typing import Any

import numpy as np
import pandas as pd

from gwaslab_agent.analysis.ld_validation import effect_vectors, read_ld_filelist, read_locus_ld
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log

_PP = ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"]


def _dataset_args(d_kwargs: dict[str, Any] | None) -> dict[str, Any]:
    d = dict(d_kwargs or {})
    unknown = set(d) - {"sdY"}
    if unknown:
        raise ValueError(f"d1_kwargs/d2_kwargs accept only sdY, got {sorted(unknown)}")
    return d


def _abf(locus: pd.DataFrame, suffixes: tuple[str, str], types: tuple[str, str],
         ns: tuple[float, float], d_args: tuple[dict, dict], priors: dict[str, float]):
    from gwaslab_agent.algorithm.finemapping.coloc import coloc_abf

    s1, s2 = suffixes
    maf = locus["EAF" + s1].to_numpy(dtype=float) if "EAF" + s1 in locus else None
    res = coloc_abf(locus["BETA" + s1].to_numpy(dtype=float), locus["SE" + s1].to_numpy(dtype=float) ** 2,
                    locus["BETA" + s2].to_numpy(dtype=float), locus["SE" + s2].to_numpy(dtype=float) ** 2,
                    type1=types[0], type2=types[1], sdY1=d_args[0].get("sdY"), sdY2=d_args[1].get("sdY"),
                    maf=maf, n1=ns[0], n2=ns[1], **priors)
    row: dict[str, Any] = {"nsnps": res.nsnps}
    row.update(dict(zip(_PP, res.pp)))
    return row, res


def _run_coloc_susie_python(
    filepath: str | None,
    *,
    types: tuple[str, str] | None = None,
    ns: tuple[int, int] | None = None,
    fillldna: bool = False,
    delete: bool = False,
    coloc_kwargs: dict[str, Any] | None = None,
    susie_kwargs: dict[str, Any] | None = None,
    d1_kwargs: dict[str, Any] | None = None,
    d2_kwargs: dict[str, Any] | None = None,
    out: str | None = None,
    log: Log,
) -> pd.DataFrame:
    """Run coloc.abf and coloc.susie (numpy ports) for every locus of a fine-mapping file list.

Parameters
----------
filepath : str or None
    File list (columns STUDY, SNPID, LD_R_MATRIX, LOCUS_SUMSTATS); locus tables hold
    BETA_1/SE_1 and BETA_2/SE_2.
types : tuple of str, optional
    Trait types of the two studies (``cc`` or ``quant``); ``("cc", "cc")`` when None.
ns : tuple of int
    Sample sizes of the two studies.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero.
delete : bool
    Do not keep the per-locus result files.
coloc_kwargs : dict, optional
    ``coloc.bf_bf`` arguments for coloc.susie (``p1``, ``p2``, ``p12``, ``overlap_min``,
    ``trim_by_posterior``); ``p1``, ``p2`` and ``p12`` are not passed to coloc.abf, as in R.
susie_kwargs : dict, optional
    ``runsusie`` / ``susie_rss`` arguments (for example ``{"L": 5}``).
d1_kwargs, d2_kwargs : dict, optional
    Dataset arguments; only ``sdY`` (needed for ``quant`` traits).
out : str, optional
    Directory of the result files; next to the locus tables when None.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    coloc.abf and coloc.susie summaries of every locus (METHOD column), as the R backend.
"""
    from gwaslab_agent.algorithm.finemapping.coloc import coloc_susie, runsusie

    if filepath is None:
        log.write(" -File path is None.")
        return pd.DataFrame()
    types = tuple(types) if types is not None else ("cc", "cc")
    if ns is None:
        raise ValueError("ns (sample sizes of the two studies) is required")
    log.write(f" -Phenotype types: {types[0]} and {types[1]}")
    log.write(f" -Ns: {ns[0]} and {ns[1]}")
    d_args = (_dataset_args(d1_kwargs), _dataset_args(d2_kwargs))
    coloc_kwargs = dict(coloc_kwargs or {})
    susie_kwargs = dict(susie_kwargs or {})
    filelist = read_ld_filelist(filepath)
    parts = []
    for _, row in filelist.iterrows():
        checked = read_locus_ld(row, filepath, fillldna=fillldna, log=log)
        locus_file, study = str(checked.sumstats_path), row["STUDY"]
        prefix = locus_file.replace(".sumstats.gz", "")
        if out is not None:
            prefix = os.path.join(out, os.path.basename(prefix))
        log.write(" -Running for: {} - {}".format(row["SNPID"], study))
        log.write(f"  -Locus sumstats:{locus_file}")
        log.write("  -LD r matrix:{}".format(row["LD_R_MATRIX"]))
        locus, R = checked.sumstats, checked.matrix
        try:
            abf = pd.DataFrame([_abf(locus, ("_1", "_2"), types, ns, d_args, {})[0]])
            snps = locus["SNPID"].astype("string").tolist()
            effects = [effect_vectors(locus, suffix=f"_{k}") for k in (1, 2)]
            fits = [runsusie(beta / se, R, n, **susie_kwargs) for (beta, se), n in zip(effects, ns)]
            rows = coloc_susie(fits[0], fits[1], snps, snps, **coloc_kwargs)
        except ValueError as e:
            log.warning("  -coloc failed for {} ({}): {}".format(row["SNPID"], study, e))
            continue
        susie = pd.DataFrame(rows)
        if not rows:  # coloc.susie returns no summary; the R backend then adds no row either
            log.write("  -coloc.susie: no credible set in one of the studies")
        log.write("  -PP.H4 (abf) = {:.4g}; {} credible-set pair(s) for coloc.susie".format(
            abf["PP.H4.abf"].iloc[0], len(rows)))
        if not delete:
            write_delimited(abf, prefix + ".coloc.abf", index=False, sep=",")
            write_delimited(susie, prefix + ".coloc.susie", index=False, header=bool(rows), sep=",")
            log.write(f"  -coloc-abf result summary to: {prefix}.coloc.abf")
            log.write(f"  -coloc-susie result summary to: {prefix}.coloc.susie")
        abf = abf.assign(LOCUS=row["SNPID"], STUDY=study, HIT1=row["SNPID"], METHOD="abf")
        parts.append(abf)
        if rows:
            parts.append(susie.assign(LOCUS=row["SNPID"], STUDY=study, METHOD="susie"))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def _run_coloc_abf_python(
    sumstats: pd.DataFrame,
    *,
    loci: pd.DataFrame,
    window_kb: int,
    suffixes: tuple[str, str],
    types: tuple[str, str],
    ns: tuple[float, float],
    d_kwargs: tuple[dict | None, dict | None] = (None, None),
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
    log: Log,
) -> pd.DataFrame:
    """coloc.abf at each locus of a merged two-study table (no LD needed).

Parameters
----------
sumstats : pandas.DataFrame
    Merged table with CHR, POS, SNPID and BETA/SE (and optionally EAF) of both studies.
loci : pandas.DataFrame
    Locus centres (SNPID, CHR, POS).
window_kb : int
    Half-width of each locus (kb).
suffixes : tuple of str
    Column suffixes of the two studies.
types : tuple of str
    Trait types (``cc`` or ``quant``).
ns : tuple of float
    Sample sizes (used only to estimate sdY of a ``quant`` trait from EAF). When sdY is
    estimated, variants with a missing first-study EAF are dropped from the locus
    (InputError when none remain).
d_kwargs : tuple of dict
    Per-study dataset arguments; only ``sdY``.
p1, p2, p12 : float
    coloc priors.
log : Log
    Logger.

Returns
-------
pandas.DataFrame
    LOCUS, CHR, POS, nsnps, PP.H0.abf .. PP.H4.abf, and the top SNP for H4 (SNP_PP_H4).
"""
    d_args = tuple(_dataset_args(d) for d in d_kwargs)
    need = [c + s for s in suffixes for c in ("BETA", "SE")]
    need_maf = any(t == "quant" and d.get("sdY") is None for t, d in zip(types, d_args))
    rows = []
    for _, lead in loci.iterrows():
        in_locus = ((sumstats["CHR"] == lead["CHR"]) & (sumstats["POS"] >= lead["POS"] - window_kb * 1000)
                    & (sumstats["POS"] < lead["POS"] + window_kb * 1000))
        locus = sumstats.loc[in_locus].dropna(subset=need)
        locus = locus.loc[(locus["SE" + suffixes[0]] > 0) & (locus["SE" + suffixes[1]] > 0)]
        if len(locus) == 0:
            log.warning("  -No variant with both studies at {}".format(lead["SNPID"]))
            continue
        if need_maf and "EAF" + suffixes[0] in locus:
            finite = np.isfinite(pd.to_numeric(locus["EAF" + suffixes[0]], errors="coerce").to_numpy(dtype=float))
            if not finite.all():
                log.write("  -{}: dropped {} variant(s) with missing EAF{} (needed for sdY)".format(
                    lead["SNPID"], int((~finite).sum()), suffixes[0]))
                locus = locus.loc[finite]
            if len(locus) == 0:
                raise InputError("No variant with a finite EAF{} at {}; sdY of a quant trait is estimated "
                                 "from EAF (or pass sdY)".format(suffixes[0], lead["SNPID"]))
        try:
            stats, res = _abf(locus, suffixes, types, ns, d_args, {"p1": p1, "p2": p2, "p12": p12})
        except ValueError as e:
            log.warning("  -coloc.abf failed for {}: {}".format(lead["SNPID"], e))
            continue
        row = {"LOCUS": lead["SNPID"], "CHR": lead["CHR"], "POS": lead["POS"], **stats}
        snp_pp = np.asarray(res.snp_pp_h4, dtype=float)
        row["SNP_PP_H4"] = locus["SNPID"].iloc[int(np.argmax(snp_pp))] if np.isfinite(snp_pp).all() else None
        rows.append(row)
        log.write("  -{}: {} SNPs, PP.H4 = {:.4g}".format(lead["SNPID"], res.nsnps, res.pp[4]))
    return pd.DataFrame(rows)


def _check_backend(backend: str, *, r_args: tuple[str, ...], ns: list | None) -> None:
    """Raise ``InputError`` for an unknown backend, R-code arguments given to the python one, or no N."""
    from gwaslab_agent.common.errors import InputError

    if ns is None:
        raise InputError("run_coloc_susie needs sample_sizes (the studies have no N column)")
    if backend not in ("python", "R"):
        raise InputError(f"backend must be 'python' or 'R', got {backend!r}")
    if backend == "python" and any(r_args):
        raise InputError("coloc_args, susie_args, d1_args and d2_args are R code (backend='R'); "
                         "pass coloc_kwargs, susie_kwargs and sdy to the python backend")


def _run_coloc_susie_backend(filepath: str | None, *, backend: str, r: str, types: list | tuple | None,
                             ns: tuple[int, int], fillldna: bool, r_args: tuple[str, str, str, str],
                             kwargs: tuple, out: str | None, log: Log) -> pd.DataFrame:
    """Run coloc.abf + coloc.susie with the python port or with R (``backend``)."""
    types = tuple(types) if types is not None else None
    if backend == "R":
        from gwaslab_agent.analysis.r.coloc import _run_coloc_susie

        return _run_coloc_susie(filepath, r=r, types=types, ns=ns, fillldna=fillldna, coloc_kwargs=r_args[0],
                                susie_kwargs=r_args[1], d1_kwargs=r_args[2], d2_kwargs=r_args[3], out=out, log=log)
    coloc_kwargs, susie_kwargs, sdy = kwargs
    d1, d2 = ({"sdY": v} if v is not None else None for v in (sdy or [None, None]))
    return _run_coloc_susie_python(filepath, types=types, ns=ns, fillldna=fillldna, coloc_kwargs=coloc_kwargs,
                                   susie_kwargs=susie_kwargs, d1_kwargs=d1, d2_kwargs=d2, out=out, log=log)
