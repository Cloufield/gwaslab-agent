"""MultiSemMixin: Genomic SEM ``analysis`` ops of ``SumstatsMulti``; part of ``MultiAnalysisMixin``."""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional

import pandas as pd

from gwaslab.common.registry import op


class MultiSemMixin:
    """Genomic SEM ``analysis`` ops; composed into ``MultiAnalysisMixin``."""

    @op(group="analysis", input="multi", output="table", needs=["CHR", "POS"], topic="h2_rg")
    def estimate_gcov_by_ldsc(
        self,
        *,
        ref_ld_chr: Optional[str] = None,
        w_ld_chr: Optional[str] = None,
        sample_sizes: Optional[List[int]] = None,
        sample_prevalences: Optional[List[float]] = None,
        population_prevalences: Optional[List[float]] = None,
        n_blocks: int = 200,
        chisq_max: Optional[float] = None,
        get_hm3: bool = True,
        out: Optional[Path] = None,
        save_gcov: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Estimate the genetic covariance matrix of all studies by multivariable LDSC (Genomic SEM).

A numpy port of ``GenomicSEM::ldsc()``: one LD score regression per heritability and per
pair of studies, and a block jackknife over SNPs that gives the sampling covariance V of all
of them. S and V are what a Genomic SEM model is fitted to; they are kept in ``gcov``.
GenomicSEM's LDSC does not re-weight iteratively, so its estimates differ slightly from
``estimate_rg_by_ldsc`` (the LDSC program).

Parameters
----------
ref_ld_chr : str, optional
    Prefix of per-chromosome LD score files (``folder/`` or ``folder/@``); ``"auto"``: the 1000
    Genomes LD scores of the studies' shared ancestry (EUR or EAS).
w_ld_chr : str, optional
    Prefix of weight LD score files; the LD scores themselves when omitted (as GenomicSEM).
sample_sizes : list of int, optional
    N of each study, replacing the N columns.
sample_prevalences : list of float, optional
    Proportion of cases of each study (NaN for a continuous trait); from each study's
    metadata when omitted.
population_prevalences : list of float, optional
    Population prevalence of each study (NaN for a continuous trait), for liability-scale S
    and V of binary traits.
n_blocks : int
    Number of jackknife blocks.
chisq_max : float, optional
    Drop SNPs with chi-square above this; ``max(0.001 · max N, 80)`` per study when omitted.
get_hm3 : bool
    Keep HapMap3 variants only.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
save_gcov : Path, optional
    Save S, V and the rest of the covariance structure here (JSON), for ``fit_sem(gcov=...)``.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    One row per pair of studies (TRAIT_1 = TRAIT_2: heritability): GCOV, SE, RG, RG_SE,
    INTERCEPT, INTERCEPT_SE, N_SNP, N.
"""
        from gwaslab.analysis.genomicsem import _estimate_gcov_by_ldsc
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.schema.chromosomes import require_human

        require_human(self.species, "LDSC")
        first, others = self.studies[0], tuple(self.studies[1:])
        prev = [s._prevalences() for s in self.studies]
        table = self.data
        if get_hm3:
            from gwaslab.ops.hapmap3 import get_hapmap3

            table = get_hapmap3(table, build=self.build, match_allele=True, log=self.log)
        ref = first._ld_scores(ref_ld_chr if ref_ld_chr is not None else "auto", others)
        self.gcov, summary = _estimate_gcov_by_ldsc(
            table, names=list(self.names), ref_ld_chr=ref, w_ld_chr=first._ld_scores(w_ld_chr, others),
            sample_sizes=sample_sizes,
            sample_prev=sample_prevalences if sample_prevalences is not None else [p[0] for p in prev],
            population_prev=population_prevalences if population_prevalences is not None else [p[1] for p in prev],
            n_blocks=n_blocks, chisq_max=chisq_max, log=self.log)
        if out is not None:
            write_table(summary, out)
        if save_gcov is not None:
            from gwaslab.analysis.genomicsem import write_gcov

            write_gcov(self.gcov, list(self.names), save_gcov)
        return summary

    @op(group="analysis", input="multi", output="table", topic="h2_rg")
    def fit_sem(
        self,
        model: Optional[str] = None,
        *,
        gcov: Optional[Path] = None,
        std_lv: bool = False,
        fix_resid: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Fit a structural equation model to the genetic covariance matrix (Genomic SEM).

A numpy port of ``GenomicSEM::usermodel()`` (and ``commonfactor()`` when no model is given):
the model, in lavaan syntax with the study names as observed variables, is fitted to S by
diagonally weighted least squares, with sandwich standard errors from V, and refitted to the
genetic correlation matrix for standardised estimates. Run ``estimate_gcov_by_ldsc`` first,
or pass a saved covariance structure. Parameters made equal (a shared label) are one
parameter, so their standard errors are narrower than GenomicSEM's.

Parameters
----------
model : str, optional
    lavaan model, e.g. ``"F1 =~ NA*T1 + T2 + T3\\nF1 ~~ 1*F1"``; one common factor of all
    studies when omitted. Operators ``=~ ~ ~~ :=``, labels, ``==`` and ``<``/``>`` bounds.
gcov : Path, optional
    Covariance structure saved by ``estimate_gcov_by_ldsc(save_gcov=...)``; the one of the
    last ``estimate_gcov_by_ldsc`` when omitted.
std_lv : bool
    Scale latent variables by fixing their variances to 1 instead of their first loadings.
fix_resid : bool
    When the model does not converge, refit with residual variances above 0.0001.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    One row per parameter: LHS, OP, RHS, EST, SE, STD_GENOTYPE, STD_GENOTYPE_SE, STD_ALL, P.
    The model fit (chisq, df, p_chisq, AIC, CFI, SRMR) is logged and kept in ``sem_fit``.
"""
        import numpy as np

        from gwaslab.analysis.genomicsem import _fit_sem, read_gcov
        from gwaslab.common.errors import InputError
        from gwaslab.io.formats.tabular import write_table

        if gcov is not None:
            s, v, names = read_gcov(gcov)
        elif getattr(self, "gcov", None) is not None:
            s, v, names = np.asarray(self.gcov.S), np.asarray(self.gcov.V), list(self.names)
        else:
            raise InputError("no genetic covariance matrix: run estimate_gcov_by_ldsc first or pass gcov",
                             hint_op="analysis.estimate_gcov_by_ldsc")
        table, self.sem_fit = _fit_sem(s, v, names, model, std_lv=std_lv, fix_resid=fix_resid, log=self.log)
        if out is not None:
            write_table(table, out)
        return table
