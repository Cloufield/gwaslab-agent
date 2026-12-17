"""MultiSemMixin: Genomic SEM ``analysis`` ops of ``SumstatsMulti``; part of ``MultiAnalysisMixin``."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, List, Optional

import pandas as pd

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats


class MultiSemMixin:
    """Genomic SEM ``analysis`` ops; composed into ``MultiAnalysisMixin``."""

    @op(group="analysis", input="multi", output="table", needs=["CHR", "POS"], topic="h2_rg", cite=("ldsc_rg", "genomic_sem"), cite_when={"kg_phase3": "LD scores of \"auto\" (1000 Genomes)"})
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
        from gwaslab_agent.analysis.genomicsem import _estimate_gcov_by_ldsc
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.schema.chromosomes import require_human

        require_human(self.species, "LDSC")
        first, others = self.studies[0], tuple(self.studies[1:])
        prev = [s._prevalences() for s in self.studies]
        table = self.data
        if get_hm3:
            from gwaslab_agent.ops.hapmap3 import get_hapmap3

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
            from gwaslab_agent.analysis.genomicsem import write_gcov

            write_gcov(self.gcov, list(self.names), save_gcov)
        return summary

    @op(group="analysis", input="multi", output="table", topic="h2_rg", cite=("genomic_sem",))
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
    The model fit (chisq, df, p_chisq, AIC, CFI, SRMR) is logged and kept in ``sem_fit``,
    with ``sem_fit["Q_Factor"]``: for each pair of correlated factors, GenomicSEM's Q_Factor
    test of the residual covariances between their indicators (FACTOR_1, FACTOR_2, Q, Q_DF, P).
"""
        import numpy as np

        from gwaslab_agent.analysis.genomicsem import _fit_sem, read_gcov
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.io.table import write_table

        if gcov is not None:
            s, v, _, names = read_gcov(gcov)
        elif getattr(self, "gcov", None) is not None:
            s, v, names = np.asarray(self.gcov.S), np.asarray(self.gcov.V), list(self.names)
        else:
            raise InputError("no genetic covariance matrix: run estimate_gcov_by_ldsc first or pass gcov",
                             hint_op="analysis.estimate_gcov_by_ldsc")
        table, self.sem_fit = _fit_sem(s, v, names, model, std_lv=std_lv, fix_resid=fix_resid, log=self.log)
        if out is not None:
            write_table(table, out)
        return table

    @op(group="analysis", input="multi", output="table", topic="h2_rg", cite=("genomic_sem", "qtrait"))
    def estimate_qtrait(
        self,
        *,
        indicators: List[str],
        traits: Optional[List[str]] = None,
        gcov: Optional[Path] = None,
        mresid: float = 0.25,
        mresid_threshold: float = 0.1,
        lsrmr: float = 0.25,
        lsrmr_threshold: float = 0.1,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Test whether each trait's genetic correlations with a common factor's indicators go through the factor (QTrait).

A numpy port of ``GenomicSEM::QTrait()``. A common factor of the indicators is fitted and its
loadings fixed. For each external trait, a common pathway model (the trait's genetic factor
predicts the common factor) is compared with an independent pathway model (it predicts each
indicator): Q_Trait is the difference in χ². lSRMR is the root mean square of the observed
minus implied genetic correlations of the trait with the indicators. A trait is heterogeneous
when its factor effect and Q_Trait are significant (Bonferroni over the traits) and lSRMR is
high; follow-up models then free its paths to the indicators with the largest residual
correlations until it is not. Run ``estimate_gcov_by_ldsc`` on all studies first.

Parameters
----------
indicators : list of str
    Studies loading on the common factor (at least three).
traits : list of str, optional
    External studies tested one at a time; all other studies when omitted.
gcov : Path, optional
    Covariance structure saved by ``estimate_gcov_by_ldsc(save_gcov=...)``.
mresid : float
    Outlier residual: |residual genetic correlation| at least this times the root mean square
    of the trait's observed genetic correlations with the indicators (and ``mresid_threshold``).
mresid_threshold : float
    Outlier residual: |residual genetic correlation| at least this (and the ``mresid`` rule).
lsrmr : float
    High lSRMR: above this times the root mean square of the observed genetic correlations
    (and ``lsrmr_threshold``).
lsrmr_threshold : float
    High lSRMR: above this (and the ``lsrmr`` rule).
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    One row per trait. For the common pathway model (``_CPM``) and the last follow-up model
    (``_FUM``, empty when there is none): RG (the trait's effect on the common factor), RG_SE,
    RG_P, RG_SIG, Q (Q_Trait), Q_DF, Q_P, Q_SIG, LSRMR, LSRMR_HIGH, HETEROGENEITY; then
    LSRMR_REDUCTION (fraction) and UNCONSTRAINED_PATHS (indicators with a freed path, or None).
"""
        import numpy as np

        from gwaslab_agent.analysis.genomicsem import _qtrait, read_gcov
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.io.table import write_table

        if gcov is not None:
            s, v, _, names = read_gcov(gcov)
        elif getattr(self, "gcov", None) is not None:
            s, v, names = np.asarray(self.gcov.S), np.asarray(self.gcov.V), list(self.names)
        else:
            raise InputError("no genetic covariance matrix: run estimate_gcov_by_ldsc first or pass gcov",
                             hint_op="analysis.estimate_gcov_by_ldsc")
        table = _qtrait(s, v, names, list(indicators), None if traits is None else list(traits), mresid=mresid,
                        mresid_threshold=mresid_threshold, lsrmr=lsrmr, lsrmr_threshold=lsrmr_threshold, log=self.log)
        if out is not None:
            write_table(table, out)
        return table

    @op(group="analysis", input="multi", output="sumstats", needs=["CHR", "POS", "EA", "NEA"], topic="h2_rg", cite=("genomic_sem",))
    def run_sem_gwas(
        self,
        model: Optional[str] = None,
        *,
        parameter: Optional[str] = None,
        gcov: Optional[Path] = None,
        trait_types: Optional[List[str]] = None,
        fix_measurement: bool = True,
        std_lv: bool = False,
        gc: str = "standard",
        maf_filter: float = 0.01,
        snp_se: float = 0.0005,
        batch_size: int = 20000,
        analytic: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Multivariate GWAS with Genomic SEM: a SNP effect on a latent factor (or any parameter) per variant.

Each study's effects are converted as GenomicSEM's ``sumstats()`` does. The default
estimator fits a model to each variant's extended S and V in batches. With
``analytic=True``, one measurement fit supplies the fixed design of a closed-form weighted
regression of each variant's trait effects. Run ``estimate_gcov_by_ldsc`` first, or pass a
saved covariance structure.

Parameters
----------
model : str, optional
    lavaan model with ``SNP`` as a variable, e.g. ``"F1 =~ NA*T1 + T2 + T3\\nF1 ~~ 1*F1\\nF1 ~ SNP"``;
    the common factor of all studies (first loading 1) regressed on SNP when omitted.
parameter : str, optional
    Parameter reported as BETA and SE, e.g. ``F1~SNP``; the first latent variable regressed
    on SNP when omitted.
gcov : Path, optional
    Covariance structure saved by ``estimate_gcov_by_ldsc(save_gcov=...)``.
trait_types : list of str, optional
    Per study ``continuous`` (BETA standardised from P and N), ``binary`` (BETA = log OR and
    its SE) or ``linprob`` (binary trait analysed by a linear model: P and effective N);
    ``binary`` for studies with a sample prevalence in their metadata, else ``continuous``.
fix_measurement : bool
    For an iterative user model, fix the no-SNP model at its estimates (all but variances).
std_lv : bool
    Scale latent variables by fixing their variances to 1.
gc : str
    Correct the SNP SEs by the LDSC intercepts: ``standard`` (√intercept), ``conserv``
    (intercept) or ``none``.
maf_filter : float
    Drop variants with MAF (mean EAF of the studies, folded) below this.
snp_se : float
    SE of the SNP variance for the iterative estimator.
batch_size : int
    Variants fitted together.
analytic : bool
    Fit the measurement model once without SNP and estimate effects in closed form.
    Requires ``fix_measurement=True`` and ``gc="standard"``. Report one factor's effect and
    the omnibus Q across all traits in the model.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    BETA, SE, Z, P of the parameter, EAF, Q_SNP (heterogeneity: the SNP's effects not
    explained by the factor), Q_SNP_DF, P_Q_SNP, CONVERGED, NEGATIVE_VARIANCE (a Heywood case
    for that SNP in an iterative fit); for an iterative user model also the model
    χ² (CHISQ_MODEL, DF_MODEL, P_MODEL, AIC_MODEL).
"""
        import numpy as np

        from gwaslab_agent.analysis.genomicsem import _run_sem_gwas, read_gcov
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.sumstats.sumstats import Sumstats

        if gcov is not None:
            s, v, i, names = read_gcov(gcov)
        elif getattr(self, "gcov", None) is not None:
            s, v, i, names = (np.asarray(self.gcov.S), np.asarray(self.gcov.V), np.asarray(self.gcov.I),
                              list(self.names))
        else:
            raise InputError("no genetic covariance matrix: run estimate_gcov_by_ldsc first or pass gcov",
                             hint_op="analysis.estimate_gcov_by_ldsc")
        if len(names) != self.n:
            raise InputError(f"the covariance structure has {len(names)} traits, the merged table {self.n} studies")
        if trait_types is None:
            trait_types = ["binary" if st._prevalences()[0] is not None else "continuous" for st in self.studies]
        if len(trait_types) != self.n or any(t not in ("continuous", "binary", "linprob") for t in trait_types):
            raise InputError("trait_types: one of continuous, binary, linprob per study")
        self.log.write(f" -Trait types: {', '.join(f'{n}={t}' for n, t in zip(names, trait_types))}")
        out = _run_sem_gwas(self.data, s=s, v=v, i=i, names=names, kinds=list(trait_types), model=model,
                            parameter=parameter, fix_measurement=fix_measurement, std_lv=std_lv, gc=gc,
                            maf_filter=maf_filter, snp_se=snp_se, batch_size=batch_size, analytic=analytic, log=self.log)
        extra = ["Q_SNP", "Q_SNP_DF", "P_Q_SNP", "CONVERGED", "NEGATIVE_VARIANCE", "CHISQ_MODEL", "DF_MODEL", "P_MODEL", "AIC_MODEL"]
        return Sumstats(out, fmt="gwaslab", other=[c for c in extra if c in out.columns],
                        study=f"{self.group_name}_sem", build=self.build, verbose=verbose)
