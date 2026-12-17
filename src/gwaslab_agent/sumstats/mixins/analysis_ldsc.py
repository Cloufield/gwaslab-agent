"""LdscMixin: LDSC heritability/genetic-correlation and PRS-CS ``analysis`` ops (HapMap3-based); part of ``AnalysisMixin``."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab_agent.common.registry import op




class LdscMixin:
    """LDSC and PRS-CS ``analysis`` ops; composed into ``AnalysisMixin``."""

    def _ld_scores(self, value: Optional[str], others: tuple = ()) -> Optional[str]:
        """``value``; for ``"auto"`` the 1000 Genomes LD scores of the study's ancestry (EUR, EAS),
        which the ``others`` of a genetic correlation must share when their ancestry is known."""
        if value != "auto":
            return value
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.reference.ancestry import ld_score_panel

        mixed = {s.ancestry for s in (self, *others)} - {None}
        if len(mixed) > 1:
            raise InputError(f"LD scores of 'auto' need one ancestry for all traits, got {sorted(mixed)}; pass "
                             "ref_ld_chr= and w_ld_chr=")
        return ld_score_panel(self.ancestry or next(iter(mixed), None), log=self.log)

    def _hapmap3_rows(self, *, build: Optional[str], match_allele: bool, verbose: bool) -> pd.DataFrame:
        """HapMap3 rows of the sumstats (a new frame; the sumstats are not changed)."""
        from gwaslab_agent.ops.hapmap3 import get_hapmap3
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "HapMap3 / LDSC")
        return get_hapmap3(self.data, build=self.build if build is None else build, match_allele=match_allele, log=self.log)

    def _prevalences(self) -> Tuple[Optional[float], Optional[float]]:
        """Sample and population prevalence from the metadata (None when unknown)."""
        values = []
        for key in ("sample_prevalence", "population_prevalence"):
            value = self.meta["gwaslab"].get(key, "Unknown")
            values.append(None if value in ("Unknown", None) else float(value))
        if None in values:
            return None, None
        return values[0], values[1]

    @op(group="analysis", input="sumstats", output="files", needs=["CHR", "POS", "EA", "NEA", "BETA", "SE"], requires=["tool:prscs"], topic="prs", cite=("prscs",))
    def run_prscs(
        self,
        *,
        ref_dir: Path,
        bim_prefix: str,
        prscs: Optional[Path] = None,
        python: Optional[str] = None,
        n_gwas: Optional[int] = None,
        a: float = 1,
        b: float = 0.5,
        phi: Optional[float] = None,
        n_iter: int = 1000,
        n_burnin: int = 500,
        thin: int = 5,
        chromosomes: Optional[list[int]] = None,
        beta_std: bool = False,
        write_psi: bool = False,
        write_pst: bool = False,
        seed: Optional[int] = None,
        threads: int = 1,
        build: Optional[str] = None,
        match_allele: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> dict[str, Path]:
        """Run external PRS-CS to estimate posterior effects from HapMap3 variants.

Parameters
----------
ref_dir : Path
    PRS-CS LD reference directory.
bim_prefix : str
    Prefix of the target PLINK ``.bim`` file.
prscs : Path, optional
    Path to the external ``PRScs.py`` script. Defaults to the ``prscs`` executable on PATH.
python : str, optional
    Python executable for ``PRScs.py``. Defaults to the current Python interpreter.
n_gwas : int, optional
    GWAS sample size, or the rounded median N when omitted.
a : float
    Gamma-gamma prior parameter a.
b : float
    Gamma-gamma prior parameter b.
phi : float, optional
    Global shrinkage; learned from the data when omitted.
n_iter : int
    MCMC iterations.
n_burnin : int
    MCMC burn-in iterations.
thin : int
    MCMC thinning factor.
chromosomes : list of int, optional
    Chromosomes to process (1-22 when omitted).
beta_std : bool
    Return standardized effect sizes.
write_psi : bool
    Write the posterior local shrinkage.
write_pst : bool
    Write the posterior samples.
seed : int, optional
    Random seed, 123 when omitted.
threads : int
    Chromosomes run in parallel, one worker process each.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
out : Path, optional
    Prefix of the output files, e.g. ``results/bmi`` writes
    ``results/bmi_pst_eff_a1_b0.5_phiauto_chr1.txt``; ``prscs`` in the current directory
    when omitted.
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    Posterior effect files by chromosome (``chr1`` ...): CHR, rsID, POS, A1, A2 and the
    posterior effect of A1, without a header, as PRS-CS writes them. With
    ``write_pst=True``, the last columns contain posterior samples.
"""
        from gwaslab_agent.analysis.prscs import _run_prscs
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "PRS-CS")

        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, verbose=verbose)
        return _run_prscs(insumstats, ref_dir=ref_dir, bim_prefix=bim_prefix, prscs=prscs, python=python,
                          a=a, b=b, phi=phi, n_gwas=n_gwas, n_iter=n_iter, n_burnin=n_burnin, thin=thin,
                          out=Path("prscs") if out is None else out, chromosomes=chromosomes, beta_std=beta_std,
                          write_psi=write_psi, write_pst=write_pst, seed=seed, threads=threads, log=self.log)

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"], topic="h2_rg", cite=("ldsc",), cite_when={"lee2011": "sample and population prevalence given (liability scale)", "kg_phase3": "LD scores of \"auto\" (1000 Genomes)"})
    def estimate_h2_by_ldsc(
        self,
        *,
        ref_ld_chr: Optional[str] = None,
        w_ld_chr: Optional[str] = None,
        ref_ld: Optional[str] = None,
        w_ld: Optional[str] = None,
        samp_prev: Optional[float] = None,
        pop_prev: Optional[float] = None,
        n_blocks: int = 200,
        no_intercept: bool = False,
        intercept_h2: Optional[float] = None,
        two_step: Optional[float] = None,
        chisq_max: Optional[float] = None,
        munge: bool = False,
        munge_info: float = 0.9,
        munge_maf: float = 0.01,
        build: Optional[str] = None,
        match_allele: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Estimate SNP heritability with LD score regression on the HapMap3 variants.

Parameters
----------
ref_ld_chr : str, optional
    Prefix of per-chromosome reference LD score files (``@`` is the chromosome); ``"auto"``: the
    1000 Genomes LD scores of the study's ancestry (EUR or EAS; registered with ``add_local_data("1kg_eur_ldscores", folder)``).
w_ld_chr : str, optional
    Prefix of per-chromosome regression weight LD score files; ``"auto"`` as for ``ref_ld_chr``.
ref_ld : str, optional
    Reference LD score file (not split by chromosome).
w_ld : str, optional
    Regression weight LD score file (not split by chromosome).
samp_prev : float, optional
    Sample prevalence; from the metadata when omitted.
pop_prev : float, optional
    Population prevalence; from the metadata when omitted.
n_blocks : int
    Number of jackknife blocks.
no_intercept : bool
    Constrain the intercept to 1.
intercept_h2 : float, optional
    Constrain the intercept to this value.
two_step : float, optional
    Chi-square cutoff of the two-step estimator.
chisq_max : float, optional
    Remove variants with chi-square above this value.
munge : bool
    Apply LDSC munging (INFO, MAF, allele, N, HLA and sex-chromosome filters) first.
munge_info : float
    Minimum INFO when ``munge`` is True.
munge_maf : float
    Minimum MAF when ``munge`` is True.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    h2, intercept, ratio and related statistics (one row); also stored in ``ldsc_h2``.
"""
        from gwaslab_agent.analysis.ldsc import _estimate_h2_by_ldsc
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "LDSC")
        from gwaslab_agent.io.table import write_table

        if samp_prev is None and pop_prev is None:
            samp_prev, pop_prev = self._prevalences()
        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, verbose=verbose)
        self.ldsc_h2, self.ldsc_h2_results = _estimate_h2_by_ldsc(
            insumstats, ref_ld_chr=self._ld_scores(ref_ld_chr), w_ld_chr=self._ld_scores(w_ld_chr), ref_ld=ref_ld, w_ld=w_ld,
            samp_prev=samp_prev, pop_prev=pop_prev, n_blocks=n_blocks, no_intercept=no_intercept,
            intercept_h2=intercept_h2, two_step=two_step, chisq_max=chisq_max, munge=munge,
            munge_info=munge_info, munge_maf=munge_maf, log=self.log)
        if out is not None:
            write_table(self.ldsc_h2, out)
        return self.ldsc_h2

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"], topic="h2_rg", cite=("ldsc_rg",), cite_when={"kg_phase3": "LD scores of \"auto\" (1000 Genomes)"})
    def estimate_rg_by_ldsc(
        self,
        *,
        other_traits: list[str],
        trait_names: Optional[list[str]] = None,
        ref_ld_chr: Optional[str] = None,
        w_ld_chr: Optional[str] = None,
        n_blocks: int = 200,
        get_hm3: bool = True,
        build: Optional[str] = None,
        match_allele: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Estimate genetic correlations with other traits by cross-trait LD score regression.

Parameters
----------
other_traits : list of str
    Other traits as GSF file paths (``Sumstats`` objects are also accepted in Python).
trait_names : list of str, optional
    Names of this trait followed by the other traits; their traits (else study names) when omitted.
ref_ld_chr : str, optional
    Prefix of per-chromosome reference LD score files; ``"auto"``: the 1000 Genomes LD scores of
    the shared ancestry (EUR or EAS).
w_ld_chr : str, optional
    Prefix of per-chromosome regression weight LD score files; ``"auto"`` as for ``ref_ld_chr``.
n_blocks : int
    Number of jackknife blocks.
get_hm3 : bool
    Restrict this trait to HapMap3 variants first.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    rg, se and P for each other trait (this run); all runs accumulate in ``ldsc_rg``.
"""
        from gwaslab_agent.analysis.ldsc import _estimate_rg_by_ldsc
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "LDSC")
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.sumstats.sumstats import Sumstats, load_gsf

        others = [other if isinstance(other, Sumstats) else load_gsf(other, verbose=False)
                  for other in other_traits]
        if trait_names is None:
            from gwaslab_agent.sumstats.multi import study_labels
            trait_names = study_labels([self] + list(others))
        prevalences = [self._prevalences()] + [o._prevalences() for o in others]
        if get_hm3:
            insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, verbose=verbose)
        else:
            insumstats = self.data
        ldsc_rg = _estimate_rg_by_ldsc(insumstats, other_traits=[o.data for o in others], trait_names=trait_names,
                                       ref_ld_chr=self._ld_scores(ref_ld_chr, others),
                                       w_ld_chr=self._ld_scores(w_ld_chr, others),
                                       samp_prev=[s for s, _ in prevalences], pop_prev=[p for _, p in prevalences],
                                       n_blocks=n_blocks, log=self.log)
        self.ldsc_rg = pd.concat([self.ldsc_rg, ldsc_rg], ignore_index=True)
        if out is not None:
            write_table(ldsc_rg, out)
        return ldsc_rg

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"], topic="h2_rg", cite=("ldsc_cts",), cite_when={"kg_phase3": "LD scores of \"auto\" (1000 Genomes)"})
    def estimate_h2_cts_by_ldsc(
        self,
        *,
        ref_ld_chr: str,
        ref_ld_chr_cts: str,
        w_ld_chr: str,
        print_all_cts: bool = False,
        n_blocks: int = 200,
        build: Optional[str] = None,
        match_allele: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Test cell-type-specific heritability enrichment with LD score regression (LDSC-SEG).

Parameters
----------
ref_ld_chr : str
    Prefix of per-chromosome baseline LD score files.
ref_ld_chr_cts : str
    LDSC ``.ldcts`` file listing the cell-type-specific annotations.
w_ld_chr : str
    Prefix of per-chromosome regression weight LD score files; ``"auto"``: the 1000 Genomes LD
    scores of the study's ancestry (EUR or EAS).
print_all_cts : bool
    Report every coefficient of multi-annotation cell types.
n_blocks : int
    Number of jackknife blocks.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Coefficient, standard error and P per cell type; also stored in ``ldsc_h2_cts``.
"""
        from gwaslab_agent.analysis.ldsc import _estimate_h2_cts_by_ldsc
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "LDSC")
        from gwaslab_agent.io.table import write_table

        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, verbose=verbose)
        self.ldsc_h2_cts = _estimate_h2_cts_by_ldsc(insumstats, ref_ld_chr=ref_ld_chr, ref_ld_chr_cts=ref_ld_chr_cts,
                                                    w_ld_chr=self._ld_scores(w_ld_chr), print_all_cts=print_all_cts,
                                                    n_blocks=n_blocks, log=self.log)
        if out is not None:
            write_table(self.ldsc_h2_cts, out)
        return self.ldsc_h2_cts

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"], topic="h2_rg", cite=("ldsc_partitioned",), cite_when={"lee2011": "sample and population prevalence given (liability scale)", "kg_phase3": "LD scores of \"auto\" (1000 Genomes)"})
    def estimate_partitioned_h2_by_ldsc(
        self,
        *,
        ref_ld_chr: str,
        w_ld_chr: str,
        frqfile_chr: Optional[str] = None,
        overlap_annot: bool = True,
        samp_prev: Optional[float] = None,
        pop_prev: Optional[float] = None,
        n_blocks: int = 200,
        build: Optional[str] = None,
        match_allele: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Partition heritability by functional annotation with stratified LD score regression.

Parameters
----------
ref_ld_chr : str
    Prefix of per-chromosome annotation LD score files.
w_ld_chr : str
    Prefix of per-chromosome regression weight LD score files; ``"auto"``: the 1000 Genomes LD
    scores of the study's ancestry (EUR or EAS).
frqfile_chr : str, optional
    Prefix of per-chromosome PLINK frequency files (needed with ``overlap_annot``).
overlap_annot : bool
    The annotations overlap; report enrichment per annotation.
samp_prev : float, optional
    Sample prevalence; from the metadata when omitted.
pop_prev : float, optional
    Population prevalence; from the metadata when omitted.
n_blocks : int
    Number of jackknife blocks.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Enrichment and coefficients per annotation; the summary is stored in
    ``ldsc_partitioned_h2_summary``.
"""
        from gwaslab_agent.analysis.ldsc import _estimate_partitioned_h2_by_ldsc
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "LDSC")
        from gwaslab_agent.io.table import write_table

        if samp_prev is None and pop_prev is None:
            samp_prev, pop_prev = self._prevalences()
        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, verbose=verbose)
        self.ldsc_partitioned_h2_summary, self.ldsc_partitioned_h2_results = _estimate_partitioned_h2_by_ldsc(
            insumstats, ref_ld_chr=ref_ld_chr, w_ld_chr=self._ld_scores(w_ld_chr), frqfile_chr=frqfile_chr,
            overlap_annot=overlap_annot, samp_prev=samp_prev, pop_prev=pop_prev, n_blocks=n_blocks,
            log=self.log)
        results = self.ldsc_partitioned_h2_results
        if results is None:
            results = self.ldsc_partitioned_h2_summary
        if out is not None:
            write_table(results, out)
        return results
