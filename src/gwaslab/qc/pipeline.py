"""L2 qc: the QC step sequence shared by basic_check() and harmonize(basic_check=True)."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, Optional, Tuple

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


@dataclass
class QcRunReport:
    """Per-step execution record from _run_qc_core.
"""

    steps: Dict[str, bool] = field(default_factory=dict)
    parameters: Dict[str, Any] = field(default_factory=dict)
    log: Optional[Log] = None
    verbose: bool = True

    def mark(self, step: str, ran: bool) -> None:
        """Record a sub-step; the ``substep`` event feeds the QC status view (``sumstats/meta``)."""
        self.steps[step] = bool(ran)
        if self.log is not None:
            self.log.log_substep(step, ran, reason=None if ran else "not requested", verbose=self.verbose)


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
) -> Tuple[pd.DataFrame, QcRunReport]:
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
tuple of (pd.DataFrame, QcRunReport)
    The new table and the record of which steps ran.
"""
    report = QcRunReport(
        log=log,
        verbose=verbose,
        parameters={
            "remove": remove,
            "remove_dup": remove_dup,
            "normalize": normalize,
            "threads": threads,
            "include_consistency": include_consistency,
            "fix_id_kwargs": fix_id_kwargs or {},
            "fix_chr_kwargs": fix_chr_kwargs or {},
            "fix_pos_kwargs": fix_pos_kwargs or {},
            "fix_allele_kwargs": fix_allele_kwargs or {},
            "sanity_check_stats_kwargs": sanity_check_stats_kwargs or {},
            "consistency_check_kwargs": consistency_check_kwargs or {},
            "normalize_allele_kwargs": normalize_allele_kwargs or {},
            "remove_dup_kwargs": remove_dup_kwargs or {},
        }
    )
    common = {"log", "remove", "verbose"}

    def sub(title: str, fn: Callable[..., Any], extra: Optional[Dict[str, Any]], skip: set, **kw: Any) -> Any:
        """Run one sub-step inside its own log section (ARCHITECTURE.md §5.4)."""
        with log.section(title, verbose=verbose):
            return fn(sumstats, log=log, verbose=verbose, **kw,
                      **remove_overlapping_kwargs(extra or {}, common | skip))

    sumstats = sub("check SNPID/rsID", fix_id, fix_id_kwargs, set())
    report.mark("id", True)
    sumstats = sub("fix chromosome notation (CHR)", fix_chr, fix_chr_kwargs, {"chromosomes"},
                   chromosomes=chromosomes, remove=remove)
    report.mark("chr", True)
    sumstats = sub("fix basepair positions (POS)", fix_pos, fix_pos_kwargs, set(), remove=remove)
    report.mark("pos", True)
    sumstats = sub("fix alleles (EA and NEA)", fix_allele, fix_allele_kwargs, set(), remove=remove)
    report.mark("allele", True)
    sumstats = sub("perform sanity check for statistics", check_sanity, sanity_check_stats_kwargs, set())
    report.mark("sanity", True)
    if include_consistency:
        sub("check data consistency across columns", check_data_consistency, consistency_check_kwargs, set())
    report.mark("consistency", include_consistency)
    if normalize:
        sumstats = sub("normalize indels", normalize_allele, normalize_allele_kwargs, {"threads"}, threads=threads)
    report.mark("normalize", normalize)
    if remove_dup:
        sumstats = sub("remove duplicated/multiallelic variants", remove_dup_variants, remove_dup_kwargs, set())
    report.mark("remove_dup", remove_dup)
    sumstats = sub("sort the genome coordinates", sort_coordinate, None, set())
    report.mark("sort_coord", True)
    sumstats = sub("reorder the columns", sort_column, None, set())
    report.mark("sort_column", True)

    gc.collect()
    return sumstats, report
