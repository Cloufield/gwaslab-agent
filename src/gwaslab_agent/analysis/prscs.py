"""Prepare GWASLab sumstats and run an external PRS-CS installation."""

from __future__ import annotations

import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import DependencyError, InputError, OpError
from gwaslab_agent.common.process import run_process
from gwaslab_agent.io.formats.plink_tables import read_bim
from gwaslab_agent.io.formats.tabular import write_delimited

if TYPE_CHECKING:
    from gwaslab_agent.common.log import Log


def _prscs_command(prscs: Path | None, python: str | None) -> list[str]:
    if prscs is None:
        executable = shutil.which("prscs")
        if executable is not None:
            return [executable]
        raise DependencyError("PRS-CS is required; pass prscs= with the path to PRScs.py")
    script = Path(prscs).expanduser()
    if not script.is_file():
        raise DependencyError(f"PRS-CS script not found: {script}")
    return [python or sys.executable, str(script)]


def _prepare_inputs(sumstats: pd.DataFrame, bim_prefix: str, work: Path, chromosomes: list[int]) -> None:
    stats = sumstats[["rsID", "EA", "NEA", "BETA", "SE"]].dropna()
    stats = stats.rename(columns={"rsID": "SNP", "EA": "A1", "NEA": "A2"})
    valid = np.isfinite(stats["BETA"]) & np.isfinite(stats["SE"]) & (stats["SE"] > 0)
    write_delimited(stats.loc[valid], work / "sumstats.tsv", sep="\t", index=False)

    # Upstream expects integer chromosome labels, including on rows outside its current chromosome.
    bim = read_bim(f"{bim_prefix}.bim")
    labels = bim["CHR"].astype("string").str.replace(r"^chr", "", case=False, regex=True)
    chrom = pd.to_numeric(labels, errors="coerce")
    keep = chrom.isin(chromosomes)
    bim = bim.loc[keep].copy()
    bim["CHR"] = chrom[keep].astype(int)
    write_delimited(bim[["CHR", "SNPID", "CM", "POS", "EA", "NEA"]],
                    work / "target.bim", sep="\t", header=False, index=False)


def _run_prscs(
    sumstats: pd.DataFrame,
    *,
    ref_dir: Path,
    bim_prefix: str,
    prscs: Path | None = None,
    python: str | None = None,
    a: float = 1,
    b: float = 0.5,
    phi: float | None = None,
    n_gwas: int | None = None,
    n_iter: int = 1000,
    n_burnin: int = 500,
    thin: int = 5,
    out: Path,
    chromosomes: list[int] | None = None,
    beta_std: bool = False,
    write_psi: bool = False,
    write_pst: bool = False,
    seed: int | None = None,
    log: Log,
    threads: int = 1,
) -> dict[str, Path]:
    """Run PRS-CS and return the posterior-effect paths by chromosome."""
    command = _prscs_command(prscs, python)
    ref_dir = Path(ref_dir).expanduser().absolute()
    if not ref_dir.is_dir():
        raise InputError(f"PRS-CS reference directory not found: {ref_dir}")
    if not any(panel in ref_dir.name for panel in ("1kg", "ukbb")):
        raise InputError(f"PRS-CS reference directory name must contain '1kg' or 'ukbb': {ref_dir}")

    if n_gwas is None:
        if "N" not in sumstats:
            raise InputError("PRS-CS needs n_gwas= or an N column")
        n_gwas = sumstats["N"].median()
        if pd.isna(n_gwas) or not np.isfinite(n_gwas):
            raise InputError("PRS-CS needs n_gwas= or an N column with a valid sample size")
        n_gwas = round(n_gwas)
        log.write(f" -n_gwas not given; using the rounded median N: {n_gwas}")
    if n_gwas <= 0:
        raise InputError("PRS-CS needs a positive n_gwas")

    chroms = list(range(1, 23)) if chromosomes is None else list(dict.fromkeys(chromosomes))
    if any(chrom not in range(1, 23) for chrom in chroms):
        raise InputError("PRS-CS chromosomes must be between 1 and 22")
    if not chroms:
        return {}
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    phi_tag = "auto" if phi is None else f"{phi:.0e}"
    workers = max(1, min(threads, len(chroms)))
    log.write(f" -Running external PRS-CS on {len(chroms)} chromosome(s) with {workers} worker(s)")
    with TemporaryDirectory(prefix=".prscs-", dir=out.parent) as tmp:
        work = Path(tmp)
        _prepare_inputs(sumstats, bim_prefix, work, chroms)
        args = command + [
            f"--ref_dir={ref_dir}", f"--bim_prefix={work / 'target'}",
            f"--sst_file={work / 'sumstats.tsv'}", f"--out_dir={work / 'fit'}",
            f"--n_gwas={n_gwas}", f"--a={a}", f"--b={b}", f"--n_iter={n_iter}",
            f"--n_burnin={n_burnin}", f"--thin={thin}", f"--beta_std={beta_std}",
            f"--write_psi={write_psi}", f"--write_pst={write_pst}",
            f"--seed={123 if seed is None else seed}",
        ]
        if phi is not None:
            args.append(f"--phi={phi}")

        if workers == 1:
            log.write(run_process([*args, "--chrom=" + ",".join(map(str, chroms))], check=True).output.rstrip())
        else:
            commands = [[*args, f"--chrom={chrom}"] for chrom in chroms]
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for result in pool.map(partial(run_process, check=True), commands):
                    log.write(result.output.rstrip())

        outputs = {}
        files = {}
        for chrom in chroms:
            tag = f"a{int(a)}_b{b:.1f}_phi{phi_tag}_chr{chrom}.txt"
            effects = work / f"fit_pst_eff_{tag}"
            if not effects.is_file():
                raise OpError(f"PRS-CS did not write the expected effects file for chromosome {chrom}")
            if effects.stat().st_size == 0:
                log.write(f" -Chromosome {chrom}: no variant in the reference, target and sumstats; skipped")
                continue
            files[effects] = out.with_name(f"{out.name}_pst_eff_{tag}")
            outputs[f"chr{chrom}"] = files[effects]
            if write_psi:
                shrinkage = work / f"fit_pst_psi_{tag}"
                if not shrinkage.is_file():
                    raise OpError(f"PRS-CS did not write the expected shrinkage file for chromosome {chrom}")
                files[shrinkage] = out.with_name(f"{out.name}_pst_psi_{tag}")
        for source, destination in files.items():
            source.replace(destination)
    return outputs
