"""PRS-CS on the HapMap3 rows of a sumstats: reference panel, allele matching, LD blocks, output files.

The sampler is :func:`gwaslab.algorithm.prs.prscs.prscs_gibbs` (numpy rewrite of PRS-CS);
this module reads the PRS-CS reference directory (``snpinfo_*_hm3`` and
``ldblk_*_chr<N>.hdf5``) and the target ``.bim``, matches the three variant sets with the
rules of PRS-CS (strand flips and allele swaps), and writes the ``_pst_eff`` files in the
PRS-CS layout.

Reference: T Ge, CY Chen, Y Ni, YCA Feng, JW Smoller. Polygenic Prediction via Bayesian
Regression and Continuous Shrinkage Priors. Nature Communications, 10:1776, 2019.
"""
from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from gwaslab.algorithm.prs.prscs import prscs_gibbs, symmetrize_ld

if TYPE_CHECKING:
    from gwaslab.common.log import Log

DEFAULT_SEED = 123
_COMP = str.maketrans("ATGC", "TACG")
_ATGC = ["A", "T", "G", "C"]


def _panel(ref_dir: str) -> str:
    """``1kg`` or ``ukbb`` from the reference directory name, as PRS-CS decides it."""
    base = os.path.basename(os.path.normpath(ref_dir))
    for panel in ("1kg", "ukbb"):
        if panel in base:
            return panel
    raise ValueError(f"PRS-CS reference directory name must contain '1kg' or 'ukbb': {ref_dir}")


def _key(snp: pd.Series, a1: pd.Series, a2: pd.Series) -> np.ndarray:
    return (snp + ":" + a1 + ":" + a2).to_numpy()


def _comp(allele: pd.Series) -> pd.Series:
    return allele.str.translate(_COMP)


def _four_keys(snp: pd.Series, a1: pd.Series, a2: pd.Series) -> list[np.ndarray]:
    """Keys of (a1, a2), (a2, a1), complement (a1, a2) and complement (a2, a1), in this order."""
    c1, c2 = _comp(a1), _comp(a2)
    return [_key(snp, a1, a2), _key(snp, a2, a1), _key(snp, c1, c2), _key(snp, c2, c1)]


def _match(ref: pd.DataFrame, vld: pd.DataFrame, sst: pd.DataFrame, n_gwas: float) -> pd.DataFrame:
    """Variants in the reference, target and sumstats, aligned to the target alleles.

    The rules of PRS-CS ``parse_sumstats``: a variant is kept when its target alleles match
    the reference and the sumstats alleles up to a strand flip or a swap; BETA is the
    standardized effect of the target A1; FLP is -1 where the reference LD must be
    sign-flipped. Rows are in reference order.
    """
    sst = sst[sst["A1"].isin(_ATGC) & sst["A2"].isin(_ATGC)]
    ref = ref[ref["A1"].isin(_ATGC) & ref["A2"].isin(_ATGC)]
    ref_keys = _four_keys(ref["SNP"], ref["A1"], ref["A2"])
    sst_keys = _four_keys(sst["SNP"], sst["A1"], sst["A2"])
    vld_keys = pd.Index(_key(vld["SNP"], vld["A1"], vld["A2"]))
    comm = vld_keys[vld_keys.isin(np.concatenate(ref_keys)) & vld_keys.isin(np.concatenate(sst_keys))]
    comm = set(comm)

    def isin(keys: np.ndarray) -> np.ndarray:
        return pd.Series(keys).isin(comm).to_numpy()

    pos = isin(sst_keys[0]) | isin(sst_keys[2])
    neg = ~pos & (isin(sst_keys[1]) | isin(sst_keys[3]))
    z = sst["BETA"].to_numpy(dtype=float) / sst["SE"].to_numpy(dtype=float) / np.sqrt(n_gwas)
    eff = pd.Series(np.where(pos, z, -z), index=sst["SNP"].to_numpy())[pos | neg]
    eff = eff[np.isfinite(eff.to_numpy())]
    eff = eff[~eff.index.duplicated(keep="last")]

    hit = [isin(k) for k in ref_keys]
    which = np.select(hit, [0, 1, 2, 3], default=-1)
    keep = (which >= 0) & ref["SNP"].isin(eff.index).to_numpy()
    ref, which = ref[keep], which[keep]
    swapped = (which == 1) | (which == 3)
    a1 = np.where(which >= 2, _comp(ref["A1"]), ref["A1"])
    a2 = np.where(which >= 2, _comp(ref["A2"]), ref["A2"])
    maf = ref["MAF"].to_numpy(dtype=float)
    return pd.DataFrame({
        "SNP": ref["SNP"].to_numpy(), "BP": ref["BP"].to_numpy(),
        "A1": np.where(swapped, a2, a1), "A2": np.where(swapped, a1, a2),
        "MAF": np.where(swapped, 1.0 - maf, maf),
        "BETA": eff.loc[ref["SNP"]].to_numpy(),
        "FLP": np.where(swapped, -1.0, 1.0),
    })


def _ld_blocks(ref_dir: str, panel: str, chrom: int, matched: pd.DataFrame) -> tuple[pd.DataFrame, list[np.ndarray]]:
    """LD blocks of the matched variants (allele-aligned, symmetrized) and the variants in block order."""
    import h5py
    row = pd.Series(np.arange(len(matched)), index=matched["SNP"].to_numpy())
    row = row[~row.index.duplicated(keep="first")]
    order, blocks = [], []
    with h5py.File(os.path.join(ref_dir, f"ldblk_{panel}_chr{chrom}.hdf5"), "r") as hdf:
        for blk in range(1, len(hdf) + 1):
            group = hdf[f"blk_{blk}"]
            snps = pd.Index([s.decode("UTF-8") for s in group["snplist"][()]])
            idx = np.flatnonzero(snps.isin(row.index))
            if idx.size == 0:
                continue
            rows = row.loc[snps[idx]].to_numpy()
            flip = matched["FLP"].to_numpy()[rows]
            ld = np.asarray(group["ldblk"][()], dtype=float)[np.ix_(idx, idx)] * np.outer(flip, flip)
            blocks.append(symmetrize_ld(ld))
            order.append(rows)
    rows = np.concatenate(order) if order else np.array([], dtype=int)
    return matched.iloc[rows].reset_index(drop=True), blocks


def _write(path: str, chrom: int, variants: pd.DataFrame, values: np.ndarray) -> None:
    """Rows of ``CHR SNP BP A1 A2 value...`` as PRS-CS writes them (``%.6e``)."""
    out = pd.DataFrame({"CHR": chrom, "SNP": variants["SNP"].to_numpy(), "BP": variants["BP"].astype(int).to_numpy(),
                        "A1": variants["A1"].to_numpy(), "A2": variants["A2"].to_numpy()})
    vals = pd.DataFrame(values if values.ndim == 2 else values[:, None])
    pd.concat([out, vals], axis=1).to_csv(path, sep="\t", header=False, index=False, float_format="%.6e")


def _prscs_chrom(job: dict) -> dict:
    """Match, load LD, sample and write one chromosome (runs in a worker process)."""
    t0 = time.time()
    chrom, prm = job["chrom"], job["param"]
    matched = _match(job["ref"], job["vld"], job["sst"], prm["n_gwas"])
    variants, blocks = _ld_blocks(prm["ref_dir"], prm["panel"], chrom, matched)
    info = {"chrom": chrom, "n_matched": len(variants), "file": None}
    if len(variants) == 0:
        return info
    fit = prscs_gibbs(variants["BETA"].to_numpy(), blocks, prm["n_gwas"], a=prm["a"], b=prm["b"],
                      phi=prm["phi"], n_iter=prm["n_iter"], n_burnin=prm["n_burnin"], thin=prm["thin"],
                      seed=[prm["seed"], chrom], keep_samples=prm["write_pst"])
    values = fit.samples if prm["write_pst"] else fit.beta
    if not prm["beta_std"]:
        maf = variants["MAF"].to_numpy()
        scale = np.sqrt(2.0 * maf * (1.0 - maf))
        values = values / (scale[:, None] if values.ndim == 2 else scale)
    tag = f"a{int(prm['a'])}_b{prm['b']:.1f}_phi{prm['phi_str']}_chr{chrom}.txt"
    info["file"] = prm["out_dir"] + "_pst_eff_" + tag
    _write(info["file"], chrom, variants, values)
    if prm["write_psi"]:
        variants[["SNP"]].assign(PSI=fit.psi).to_csv(prm["out_dir"] + "_pst_psi_" + tag, sep="\t", header=False,
                                                     index=False, float_format="%.6e")
    info.update(phi=fit.phi, seconds=time.time() - t0)
    return info


def _run_prscs(
        sumstats: pd.DataFrame,
        *,
        ref_dir: str | None = None,
        bim_prefix: str | None = None,
        a: float = 1,
        b: float = 0.5,
        phi: float | None = None,
        n_gwas: int | None = None,
        n_iter: int = 1000,
        n_burnin: int = 500,
        thin: int = 5,
        out_dir: str = "./",
        chrom: list[int] | None = None,
        beta_std: bool = False,
        write_psi: bool = False,
        write_pst: bool = False,
        seed: int | None = None,
        log: Log,
        threads: int = 1) -> dict[str, str]:
    """Run PRS-CS (posterior SNP effects under continuous shrinkage priors).

Parameters
----------
sumstats : pandas.DataFrame
    Summary statistics with rsID, CHR, POS, EA, NEA, BETA and SE (N when ``n_gwas`` is omitted).
ref_dir : str
    PRS-CS LD reference directory (``ldblk_1kg_*`` or ``ldblk_ukbb_*``).
bim_prefix : str
    PLINK ``.bim`` prefix of the validation (target) genotypes.
a, b : float
    Gamma-gamma prior parameters.
phi : float, optional
    Global shrinkage parameter; learned from the data when omitted.
n_gwas : int, optional
    GWAS sample size; the median of N when omitted.
n_iter, n_burnin, thin : int
    MCMC iterations, burn-in and thinning.
out_dir : str
    Output prefix of the posterior effect files.
chrom : list of int, optional
    Chromosomes to process (1-22 when omitted).
beta_std : bool
    Report standardized effects.
write_psi : bool
    Write the posterior local shrinkage parameters.
write_pst : bool
    Write the posterior samples.
seed : int, optional
    Random seed (123 when omitted); each chromosome draws from its own stream of it.
log : Log
    Logger.
threads : int
    Chromosomes processed in parallel.

Returns
-------
dict
    ``{"chr<N>": path}`` of the posterior effect files that were written.
"""
    if n_gwas is None:
        if "N" not in sumstats.columns:
            raise ValueError("PRS-CS needs n_gwas= or an N column")
        n_gwas = float(np.nanmedian(sumstats["N"].to_numpy(dtype=float)))
        log.write(f" -n_gwas not given; using the median N: {n_gwas:.0f}")
    chrom_list = list(range(1, 23)) if chrom is None else [int(c) for c in chrom]
    panel = _panel(ref_dir)
    log.write(f" -Running PRS-CS ({panel} panel, {n_iter} iterations, {len(chrom_list)} chromosomes)...")

    ref = pd.read_csv(os.path.join(ref_dir, f"snpinfo_{panel}_hm3"), sep=r"\s+",
                      dtype={"SNP": str, "A1": str, "A2": str})
    vld = pd.read_csv(bim_prefix + ".bim", sep=r"\s+", header=None, usecols=[0, 1, 4, 5],
                      names=["CHR", "SNP", "A1", "A2"], dtype=str)
    vld["CHR"] = pd.to_numeric(vld["CHR"].str.replace("chr", "", case=False), errors="coerce")
    sst = pd.DataFrame({"SNP": sumstats["rsID"].astype("string"), "A1": sumstats["EA"].astype("string"),
                        "A2": sumstats["NEA"].astype("string"), "BETA": sumstats["BETA"], "SE": sumstats["SE"]})

    param = {"ref_dir": ref_dir, "panel": panel, "n_gwas": float(n_gwas), "a": a, "b": b, "phi": phi, "n_iter": n_iter,
                 "n_burnin": n_burnin, "thin": thin, "out_dir": out_dir, "beta_std": beta_std, "write_psi": write_psi,
                 "write_pst": write_pst, "seed": DEFAULT_SEED if seed is None else int(seed),
                 "phi_str": "auto" if phi is None else f"{phi:1.0e}"}
    # Sumstats rows are matched by rsID to the reference variants of each chromosome, like PRS-CS.
    jobs = []
    for c in chrom_list:
        ref_c = ref[ref["CHR"] == c]
        jobs.append({"chrom": c, "param": param, "ref": ref_c, "vld": vld[vld["CHR"] == c],
                     "sst": sst[sst["SNP"].isin(ref_c["SNP"])]})

    workers = max(1, min(threads, len(jobs), os.cpu_count() or 1))
    if workers > 1:
        log.write(f" -Processing chromosomes in {workers} worker processes")
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(_prscs_chrom, jobs))
    else:
        results = []
        for job in jobs:
            log.write(f" -Chromosome {job['chrom']}...")
            results.append(_prscs_chrom(job))

    outputs = {}
    for info in results:
        if info["file"] is None:
            log.write(f" -Chromosome {info['chrom']}: no variant in the reference, target and sumstats; skipped")
            continue
        phi_msg = f", estimated phi {info['phi']:.2e}" if phi is None else ""
        log.write(f" -Chromosome {info['chrom']}: {info['n_matched']} variants{phi_msg} ({info['seconds']:.1f} s)")
        outputs[f"chr{info['chrom']}"] = info["file"]
    log.write(" -Finished PRS-CS.")
    return outputs
