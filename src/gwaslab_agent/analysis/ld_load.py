"""Extract per-locus LD from a precomputed matrix and its ordered variant map."""

from __future__ import annotations

from functools import lru_cache

import pandas as pd

from gwaslab_agent.io.files import chr_path
from gwaslab_agent.analysis.ld_matrix import (
    _single_ld_inputs,
    _single_ld_loci,
    _write_single_ld,
)
from gwaslab_agent.analysis.ld_sources import open_precomputed
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log


def _to_finemapping_using_ld(
    sumstats: pd.DataFrame,
    *,
    study=None,
    ld_map_path=None,
    ld_path=None,
    ld_fmt="npz",
    ld_statistic=None,
    ld_if_square=False,
    ld_if_add_T=False,
    ld_map_rename_dic=None,
    ld_map_kwargs=None,
    loci=None,
    out="./",
    window_kb=1000,
    sig_level=5e-8,
    lead_window_kb=1000,
    exclude_hla=False,
    log: Log,
    suffixes=None,
    species="homo sapiens",
    build=None,
) -> tuple[str | None, pd.DataFrame, str]:
    """Subset both axes once, align to EA and declare the resulting statistic if known."""
    if ld_statistic not in (None, "r", "r2"):
        raise UsageError("ld_statistic must be r or r2")
    if ld_statistic == "r2" and ld_if_square:
        raise UsageError("ld_if_square requires unsquared r input")
    statistic = "r2" if ld_if_square else ld_statistic
    suffixes = suffixes or [""]
    if sumstats["SNPID"].duplicated().any():
        raise InputError("Fine-mapping summary statistics contain duplicate SNP IDs")
    leads = _single_ld_loci(sumstats, loci=loci, loci_chrpos=None, suffixes=suffixes,
                            lead_window_kb=lead_window_kb, sig_level=sig_level, exclude_hla=exclude_hla, log=log)

    @lru_cache(maxsize=1)
    def load_source(path, map_path):
        return open_precomputed(
            path, map_path=map_path,
            fmt=ld_fmt, map_columns=ld_map_rename_dic, map_options=ld_map_kwargs, square=ld_if_square,
            add_transpose=ld_if_add_T, species=species, build=build, statistic=statistic or "r", log=log)

    def prepare_source(region):
        panel = load_source(chr_path(ld_path, region.contig), chr_path(ld_map_path, region.contig))
        return panel, ""

    # These options are used only for genotype sources.
    options = {"plink": "plink", "plink2": "plink2", "threads": 1, "memory": None, "extra_plink_option": ""}
    inputs = _single_ld_inputs(sumstats, leads, prepare_source=prepare_source, window_kb=window_kb,
                               statistic=statistic, fillldna=False, options=options, log=log)
    return _write_single_ld(inputs, out=out, study=study, window_kb=window_kb, statistic=statistic,
                            suffixes=suffixes, log=log)
