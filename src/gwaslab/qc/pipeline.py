"""L2 qc: the QC step sequence shared by basic_check() and harmonize(basic_check=True)."""
from __future__ import annotations

from typing import Any, Callable, Dict, Optional, Sequence

import gc

import pandas as pd

from gwaslab.common.kwargs import remove_overlapping_kwargs
from gwaslab.common.log import Log
from gwaslab.schema.chromosomes import Chromosomes
from gwaslab.qc.fix_allele import fix_allele, normalize_allele
from gwaslab.qc.fix_chr_pos import fix_chr, fix_pos
from gwaslab.qc.fix_sumstats import fix_id, remove_dup as remove_dup_variants
from gwaslab.qc.sort import sort_column, sort_coordinate
from gwaslab.qc.sanity_check import check_data_consistency, check_sanity


def run_substep(table: pd.DataFrame, key: str, title: str, needs: Sequence[str], fn: Callable[[pd.DataFrame], Any],
                *, log: Log, verbose: bool = True, run: bool = True, keep: bool = True) -> pd.DataFrame:
    """Run one sub-step of a composite op, or record why it was skipped (ARCHITECTURE.md §5.4).

    The sub-step runs inside its own log section when ``run`` and every column in ``needs``
    is present; otherwise it is skipped with the reason. Either way ``log.log_substep``
    emits a ``substep`` event (read by the status view in ``sumstats/meta``). With
    ``keep=False`` the result of ``fn`` is discarded (checks that only report).
    """
    missing = [c for c in needs if c not in table.columns]
    if not run or missing:
        log.log_substep(key, False, reason=f"no {', '.join(missing)} column" if run else "not requested",
                        verbose=verbose)
        return table
    with log.section(title, verbose=verbose):
        out = fn(table)
    log.log_substep(key, True, verbose=verbose)
    return out if keep else table


def _run_qc_core(
    sumstats: pd.DataFrame,
    *,
    chromosomes: Optional[Chromosomes] = None,
    remove: bool = False,
    remove_dup: bool = False,
    normalize: bool = True,
    threads: int = 1,
    include_consistency: bool = True,
    fix_id_kwargs: Optional[Dict[str, Any]] = None,
    fix_chr_kwargs: Optional[Dict[str, Any]] = None,
    fix_pos_kwargs: Optional[Dict[str, Any]] = None,
    fix_allele_kwargs: Optional[Dict[str, Any]] = None,
    sanity_check_stats_kwargs: Optional[Dict[str, Any]] = None,
    consistency_check_kwargs: Optional[Dict[str, Any]] = None,
    normalize_allele_kwargs: Optional[Dict[str, Any]] = None,
    remove_dup_kwargs: Optional[Dict[str, Any]] = None,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Run the canonical QC step sequence used by basic_check and harmonize.

    Order: fix_id → fix_chr → fix_pos → fix_allele → check_sanity → [check_data_consistency]
    → [normalize_allele] → [remove_dup] → sort_coordinate → sort_column.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics.
chromosomes : Chromosomes, optional
    Species chromosome table passed to fix_chr.
remove : bool
    Remove bad variants in fix_chr, fix_pos and fix_allele.
remove_dup : bool
    Run remove_dup.
normalize : bool
    Run normalize_allele.
threads : int
    Processes for normalize_allele.
include_consistency : bool
    Run check_data_consistency.
fix_id_kwargs, fix_chr_kwargs, fix_pos_kwargs, fix_allele_kwargs : dict, optional
    Extra keyword arguments of the corresponding step.
sanity_check_stats_kwargs, consistency_check_kwargs : dict, optional
    Extra keyword arguments of check_sanity and check_data_consistency.
normalize_allele_kwargs, remove_dup_kwargs : dict, optional
    Extra keyword arguments of normalize_allele and remove_dup.
log : Log
    Logger.
verbose : bool
    Write progress to the log.

Returns
-------
pd.DataFrame
    The new table. Which sub-steps ran is recorded as ``substep`` events on ``log``.
"""
    common = {"log", "remove", "verbose"}

    def sub(key: str, title: str, needs: Sequence[str], fn: Callable[..., Any], extra: Optional[Dict[str, Any]],
            skip: set, run: bool = True, keep: bool = True, **kw: Any) -> None:
        nonlocal sumstats
        extra = remove_overlapping_kwargs(extra or {}, common | skip)
        sumstats = run_substep(sumstats, key, title, needs, lambda t: fn(t, log=log, verbose=verbose, **kw, **extra),
                               log=log, verbose=verbose, run=run, keep=keep)

    sub("id", "check SNPID/rsID", (), fix_id, fix_id_kwargs, set())
    sub("chr", "fix chromosome notation (CHR)", ("CHR", "STATUS"), fix_chr, fix_chr_kwargs, {"chromosomes"},
        chromosomes=chromosomes, remove=remove)
    sub("pos", "fix basepair positions (POS)", ("POS", "STATUS"), fix_pos, fix_pos_kwargs, set(), remove=remove)
    sub("allele", "fix alleles (EA and NEA)", ("EA", "NEA", "STATUS"), fix_allele, fix_allele_kwargs, set(),
        remove=remove)
    sub("sanity", "perform sanity check for statistics", (), check_sanity, sanity_check_stats_kwargs, set())
    sub("consistency", "check data consistency across columns", (), check_data_consistency,
        consistency_check_kwargs, set(), run=include_consistency, keep=False)
    sub("normalize", "normalize indels", ("POS", "EA", "NEA", "STATUS"), normalize_allele, normalize_allele_kwargs,
        {"threads"}, run=normalize, threads=threads)
    sub("remove_dup", "remove duplicated/multiallelic variants", (), remove_dup_variants, remove_dup_kwargs, set(),
        run=remove_dup)
    sub("sort_coord", "sort the genome coordinates", ("CHR", "POS"), sort_coordinate, None, set())
    sub("sort_column", "reorder the columns", (), sort_column, None, set())

    gc.collect()
    return sumstats
