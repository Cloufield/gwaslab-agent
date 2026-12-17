"""MultiAnalysisMixin: ``analysis`` ops of ``SumstatsMulti`` (ARCHITECTURE.md §3 L4; file name = CLI group).

Pairwise ops (``n_inputs=2``) call ``self._require_n(2, ...)`` first; N-way ops accept any
N >= 2. Every op is self-contained: it takes the files it needs as parameters (or computes
them in ``out_dir`` / a temporary directory) instead of reading state left by another op.
"""

from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional

import pandas as pd

from gwaslab_agent.common.registry import op
from gwaslab_agent.schema.chromosomes import require_human
from gwaslab_agent.sumstats.multi_mixins.analysis_sem import MultiSemMixin


def _work_dir(out_dir: Optional[Path]) -> tuple[str, Optional[tempfile.TemporaryDirectory]]:
    """``out_dir`` (created) or a temporary directory that the caller cleans up."""
    if out_dir is not None:
        Path(out_dir).mkdir(parents=True, exist_ok=True)
        return str(out_dir), None
    tmp = tempfile.TemporaryDirectory()
    return tmp.name, tmp


def _per_study(value: Optional[List[str]], n: int, name: str) -> Optional[Any]:
    """One reference per study: a single entry is used for every study."""
    from gwaslab_agent.common.errors import UsageError

    if value is None:
        return None
    if len(value) == 1:
        return value[0]
    if len(value) != n:
        raise UsageError(f"{name} needs 1 or {n} entries (one per study), got {len(value)}")
    return list(value)


class MultiAnalysisMixin(MultiSemMixin):
    """``analysis`` ops; mixed into ``SumstatsMulti``."""

    # ------------------------------------------------------------------ pairwise
    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["CHR", "POS"], topic="select", see_also="finemap", cite=("plink2",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def clump_multi(
        self,
        *,
        bfile: Optional[str] = None,
        pfile: Optional[str] = None,
        vcf: Optional[str] = None,
        clump_p1: float = 5e-8,
        clump_p2: float = 5e-8,
        clump_r2: float = 0.01,
        clump_kb: int = 250,
        scaled: bool = False,
        threads: int = 1,
        memory: Optional[int] = None,
        overwrite: bool = False,
        plink2: str = "plink2",
        backend: Literal["plink2", "native"] = "plink2",
        require_outcome: bool = False,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Clump the variants of study 1 by LD to select independent instruments.

Parameters
----------
bfile : str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome); give one of ``bfile``,
    ``pfile`` and ``vcf``.
pfile : str, optional
    Reference genotypes in PLINK2 format.
vcf : str, optional
    Reference genotypes in VCF format; ``"auto"``: the 1000 Genomes panel of the studies' ancestry.
clump_p1 : float
    P threshold (P_1) of index variants.
clump_p2 : float
    P threshold (P_1) of clumped variants.
clump_r2 : float
    r2 threshold of clumping.
clump_kb : int
    Clumping window (kb).
scaled : bool
    Clump on MLOG10P_1 instead of P_1.
threads : int
    Worker threads.
memory : int, optional
    Working memory limit (MiB).
overwrite : bool
    Overwrite converted reference files.
plink2 : str
    PLINK2 executable.
backend : {"plink2", "native"}
    Use PLINK 2 or the built-in backend for biallelic autosomal references.
require_outcome : bool
    Clump only rows with a finite outcome BETA_2 and a finite positive SE_2.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Rows of the wide table for the index variants of the clumps (instruments for
    :meth:`run_two_sample_mr`).
"""
        from gwaslab_agent.analysis.clumping import _clump
        from gwaslab_agent.io.table import write_table

        self._require_n(2, "analysis.clump_multi")
        data = self.data
        if require_outcome:
            import numpy as np

            from gwaslab_agent.common.errors import InputError

            if missing := {"BETA_2", "SE_2"} - set(data):
                raise InputError(f"Clumping with require_outcome=True needs {', '.join(sorted(missing))}")
            beta = pd.to_numeric(data["BETA_2"], errors="coerce")
            se = pd.to_numeric(data["SE_2"], errors="coerce")
            data = data.loc[np.isfinite(beta) & np.isfinite(se) & se.gt(0)]
            self.log.write(f" -Excluded {len(self.data) - len(data):,} rows without usable outcome effects before clumping")
        with tempfile.TemporaryDirectory() as tmp:
            clumps, _raw, _plink_log = _clump(
                data, vcf=self._panel(vcf), scaled=scaled, out=str(Path(tmp) / "clumping_plink2"), p="P_1",
                mlog10p="MLOG10P_1", overwrite=overwrite, bfile=bfile, pfile=pfile, threads=threads, memory=memory,
                clump_p1=clump_p1, clump_p2=clump_p2, clump_r2=clump_r2, clump_kb=clump_kb, delete=True,
                log=self.log, plink2=plink2, backend=backend, species=self.species, build=self.studies[0].build)
        if out is not None:
            write_table(clumps, out)
        return clumps

    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["SNPID", "CHR", "POS"], requires=["tool:tabix", "extra:allel"], topic="select", cite=("tabix",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def extract_with_ld_proxy(
        self,
        *,
        variant_ids: List[str],
        vcf: str,
        window_kb: int = 100,
        ld_r2: float = 0.8,
        tabix: Optional[str] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Extract variants of study 1 from the wide table, replacing missing ones by an LD proxy.

A variant of study 1 that is absent from study 2, or whose study-2 BETA/SE is missing or
invalid (non-finite BETA, SE not positive and finite), is replaced by an LD proxy: the
variant of the wide table within ``window_kb`` (inclusive window) with valid BETA/SE in
both studies and the highest LD r2 with it in the VCF reference, if that r2 exceeds
``ld_r2``. Ties are broken by distance, then position. A variant without a proxy is left
out.

Parameters
----------
variant_ids : list of str
    SNPIDs to extract (e.g. lead variants of study 1).
vcf : str
    Reference genotypes (bgzipped, tabix-indexed VCF); ``"auto"``: the 1000 Genomes panel of the studies.
window_kb : int
    Search window around each missing variant (kb).
ld_r2 : float
    Minimum LD r2 of a proxy.
tabix : str, optional
    tabix executable; found on PATH when omitted.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Rows of the wide table for the variants and their proxies (LD_REF_VARIANT and RSQ for
    proxies).
"""
        from gwaslab_agent.analysis.ld_proxy import _extract_with_ld_proxy
        from gwaslab_agent.io.table import write_table

        self._require_n(2, "analysis.extract_with_ld_proxy")
        study1 = self.studies[0].data.rename(columns={"EA": "EA_1", "NEA": "NEA_1"})
        table = _extract_with_ld_proxy(snplist=list(variant_ids), common_sumstats=self.data, sumstats1=study1,
                                       vcf_path=self._panel(vcf), tabix=tabix, log=self.log, window_kb=window_kb, ld_threshold=ld_r2)
        if out is not None:
            write_table(table, out)
        return table

    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["SNPID", "CHR", "POS"],
        topic="cross_trait", cite=("coloc_susie", "susie", "susie_rss"), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def run_coloc_susie(
        self,
        *,
        bfile: Optional[str] = None,
        pfile: Optional[str] = None,
        vcf: Optional[str] = None,
        loci: Optional[List[str]] = None,
        window_kb: int = 1000,
        sig_level: float = 5e-8,
        lead_window_kb: int = 1000,
        types: Optional[List[str]] = None,
        sample_sizes: Optional[List[int]] = None,
        fillldna: bool = False,
        backend: Literal["python", "R"] = "python",
        sdy: Optional[List[float]] = None,
        coloc_kwargs: Optional[Dict[str, Any]] = None,
        susie_kwargs: Optional[Dict[str, Any]] = None,
        coloc_args: str = "",
        susie_args: str = "",
        d1_args: str = "",
        d2_args: str = "",
        threads: int = 1,
        memory: Optional[int] = None,
        plink: str = "plink",
        plink2: str = "plink2",
        r: str = "Rscript",
        out_dir: Optional[Path] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Colocalize the two studies with coloc.abf and coloc.susie at each locus.

Both backends check signed, allele-aligned LD computed from one reference panel.
Loci are study 1's leads unless ``loci`` is given.

Parameters
----------
bfile : str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome); give one of ``bfile``,
    ``pfile`` and ``vcf``.
pfile : str, optional
    Reference genotypes in PLINK2 format.
vcf : str, optional
    Reference genotypes in VCF format; ``"auto"``: the 1000 Genomes panel of the studies' ancestry.
loci : list of str, optional
    SNPIDs of the loci; lead variants of study 1 (``sig_level``, ``lead_window_kb``) when
    omitted.
window_kb : int
    Half-width ``w`` of each locus (kb); the locus is the half-open ``[POS - w, POS + w)``.
sig_level : float
    Significance level of the lead extraction.
lead_window_kb : int
    Window of the lead extraction (kb).
types : list of str, optional
    coloc trait types of the two studies (``cc`` or ``quant``); ``["cc", "cc"]`` when
    omitted.
sample_sizes : list of int, optional
    Sample sizes of the two studies; mean N_1 / N_2 when omitted.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero. Missing diagonal or one-sided entries raise an error.
backend : str
    ``python`` (numpy port of coloc and susieR, no R) or ``R`` (Rscript); same table.
sdy : list of float, optional
    Trait sd of each study, needed for ``quant`` traits (python backend).
coloc_kwargs : dict, optional
    coloc.susie arguments, e.g. ``p12`` or ``overlap_min`` (python backend).
susie_kwargs : dict, optional
    ``runsusie`` arguments, e.g. ``{"L": 5}`` (python backend).
coloc_args : str
    Extra R arguments appended to ``coloc.susie`` (R backend).
susie_args : str
    Extra R arguments appended to ``runsusie`` (R backend).
d1_args : str
    Extra R arguments appended to the dataset of study 1 (R backend).
d2_args : str
    Extra R arguments appended to the dataset of study 2 (R backend).
threads : int
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
plink : str
    PLINK 1.9 executable.
plink2 : str
    PLINK 2 executable.
r : str
    Rscript executable (R backend).
out_dir : Path, optional
    Directory for the locus files, LD matrices and coloc results; a temporary directory
    (removed afterwards) when omitted.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    coloc.abf and coloc.susie summaries of every locus (METHOD column).
"""
        from gwaslab_agent.analysis.ld_matrix import _to_finemapping
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.analysis.coloc import _check_backend, _run_coloc_susie_backend
        self._require_n(2, "analysis.run_coloc_susie")
        ns = list(sample_sizes) if sample_sizes is not None else self.ns
        _check_backend(backend, r_args=(coloc_args, susie_args, d1_args, d2_args), ns=ns)
        work, tmp = _work_dir(out_dir)
        try:
            path, _file, _plink_log = _to_finemapping(
                self.data, study=self.group_name, bfile=bfile, pfile=pfile, vcf=self._panel(vcf), loci=loci, out=work,
                plink=plink, plink2=plink2, window_kb=window_kb, sig_level=sig_level, lead_window_kb=lead_window_kb,
                threads=threads, memory=memory, log=self.log, suffixes=self.suffixes, fillldna=fillldna, species=self.species, build=self.build)
            result = _run_coloc_susie_backend(path, backend=backend, r=r, types=types, ns=tuple(ns), fillldna=fillldna,
                                              r_args=(coloc_args, susie_args, d1_args, d2_args),
                                              kwargs=(coloc_kwargs, susie_kwargs, sdy), out=work, log=self.log)
        finally:
            if tmp is not None:
                tmp.cleanup()
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["SNPID", "CHR", "POS"],
        topic="cross_trait", cite=("coloc",))
    def run_coloc_abf(
        self,
        *,
        loci: Optional[List[str]] = None,
        window_kb: int = 1000,
        sig_level: float = 5e-8,
        lead_window_kb: int = 1000,
        types: Optional[List[str]] = None,
        sample_sizes: Optional[List[int]] = None,
        sdy: Optional[List[float]] = None,
        p1: float = 1e-4,
        p2: float = 1e-4,
        p12: float = 1e-5,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Colocalize the two studies with coloc.abf (single causal variant) at each locus; no LD needed.

A numpy port of ``coloc::coloc.abf``. Each locus is ``window_kb`` around a lead variant of
study 1 (or a SNPID in ``loci``), the half-open interval ``[POS - w, POS + w)`` with
``w = window_kb`` kb; variants missing BETA or SE in either study are dropped. When sdY of a
``quant`` trait is estimated from EAF, variants with a missing study-1 EAF are also
dropped (InputError when none remain).

Parameters
----------
loci : list of str, optional
    SNPIDs of the loci; lead variants of study 1 (``sig_level``, ``lead_window_kb``) when
    omitted.
window_kb : int
    Half-width of each locus (kb).
sig_level : float
    Significance level of the lead extraction.
lead_window_kb : int
    Window of the lead extraction (kb).
types : list of str, optional
    Trait types of the two studies (``cc`` or ``quant``); ``["cc", "cc"]`` when omitted.
sample_sizes : list of int, optional
    Sample sizes; used only to estimate sdY of a ``quant`` trait from EAF.
sdy : list of float, optional
    Trait sd of each study, for ``quant`` traits (estimated from EAF and N when omitted).
p1 : float
    Prior that a SNP is associated with trait 1.
p2 : float
    Prior that a SNP is associated with trait 2.
p12 : float
    Prior that a SNP is associated with both traits.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    LOCUS, CHR, POS, nsnps, PP.H0.abf .. PP.H4.abf and the SNP with the highest PP of H4.
"""
        from gwaslab_agent.analysis.coloc import _run_coloc_abf_python
        from gwaslab_agent.common.errors import InputError
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.ops.signals import get_lead

        self._require_n(2, "analysis.run_coloc_abf")
        s1, s2 = self.suffixes
        missing = [c for c in ("BETA" + s1, "SE" + s1, "BETA" + s2, "SE" + s2) if c not in self.data.columns]
        if missing:
            raise InputError(f"run_coloc_abf needs column(s) {', '.join(missing)}")
        if loci is None:
            leads = get_lead(self.data, p_col="P" + s1, mlog10p_col="MLOG10P" + s1, window_kb=lead_window_kb,
                             sig_level=sig_level, log=self.log)
        else:
            leads = self.data.loc[self.data["SNPID"].isin(loci)]
        ns = list(sample_sizes) if sample_sizes is not None else (self.ns or [None, None])
        sdy = list(sdy) if sdy is not None else [None, None]
        result = _run_coloc_abf_python(
            self.data, loci=leads[["SNPID", "CHR", "POS"]], window_kb=window_kb, suffixes=(s1, s2),
            types=tuple(types) if types is not None else ("cc", "cc"), ns=tuple(ns),
            d_kwargs=tuple(None if v is None else {"sdY": v} for v in sdy), p1=p1, p2=p2, p12=p12, log=self.log)
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="multi", n_inputs=2, output="files", needs=["SNPID", "EA", "NEA"],
        topic="cross_trait", cite=("twosamplemr", "mr_ivw", "mr_egger", "mr_weighted_median", "mr_mode", "mr_steiger"))
    def run_two_sample_mr(
        self,
        *,
        instruments: Path | pd.DataFrame | None = None,
        f_check: float = 10,
        n_exposure: Optional[int] = None,
        n_outcome: Optional[int] = None,
        binary_exposure: bool = False,
        ncase_exposure: Optional[int] = None,
        ncontrol_exposure: Optional[int] = None,
        prevalence_exposure: Optional[float] = None,
        binary_outcome: bool = False,
        ncase_outcome: Optional[int] = None,
        ncontrol_outcome: Optional[int] = None,
        prevalence_outcome: Optional[float] = None,
        methods: Optional[List[str]] = None,
        backend: Literal["python", "R"] = "python",
        seed: Optional[int] = None,
        r: str = "Rscript",
        strobe_mr: bool = False,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Two-sample Mendelian randomization with study 1 as exposure and study 2 as outcome.

Parameters
----------
instruments : Path or pandas.DataFrame, optional
    Instrument table with a SNPID column, such as the result of clump_multi.
    Uses all variants of the wide table when omitted.
f_check : float
    Keep instruments with F strictly above this threshold. The quantitative exposure F
    assumes effects on a unit-variance phenotype, as in the R workflow.
n_exposure : int, optional
    Sample size of the exposure, overriding N_1.
n_outcome : int, optional
    Sample size of the outcome, overriding N_2.
binary_exposure : bool
    Use liability-scale R² for a binary exposure. Supply cases, controls and prevalence.
ncase_exposure : int, optional
    Cases of a binary exposure.
ncontrol_exposure : int, optional
    Controls of a binary exposure.
prevalence_exposure : float, optional
    Population prevalence of a binary exposure.
binary_outcome : bool
    Use liability-scale R² for a binary outcome in the Steiger test. Supply cases,
    controls and prevalence to run the test.
ncase_outcome : int, optional
    Cases of a binary outcome.
ncontrol_outcome : int, optional
    Controls of a binary outcome.
prevalence_outcome : float, optional
    Population prevalence of a binary outcome.
methods : list of str, optional
    TwoSampleMR method names; IVW, simple mode, weighted median, Egger, IVW-MRE and
    weighted mode when omitted. Python also supports ``mr_wald_ratio`` for one SNP.
backend : {"python", "R"}
    Native Python by default. Choose ``R`` to use Rscript and the TwoSampleMR package.
seed : int, optional
    Nonnegative random seed for bootstrap estimates in the Python backend. Uses system
    entropy when omitted.
r : str
    Rscript executable for the R backend.
strobe_mr : bool
    Export a partially filled STROBE-MR checklist and retained instrument evidence as TSV.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    Result file of each table (``mr``, ``heterogeneity``, ``pleiotropy``, ``singlesnp``,
    ``leaveoneout``, ``directionality``) that was written. With ``strobe_mr=True``, also
    returns ``strobe_mr`` and ``strobe_mr_instruments``. Returns an empty dictionary if no
    usable instruments remain.
"""
        from gwaslab_agent.analysis.two_sample_mr import MRTrait, run_mr_workflow

        self._require_n(2, "analysis.run_two_sample_mr")
        exposure = MRTrait(self.names[0], n_exposure, binary_exposure, ncase_exposure,
                           ncontrol_exposure, prevalence_exposure)
        outcome = MRTrait(self.names[1], n_outcome, binary_outcome, ncase_outcome,
                          ncontrol_outcome, prevalence_outcome)
        report_metadata = (self.studies[0].meta, self.studies[1].meta) if strobe_mr else None
        return run_mr_workflow(self.data, instruments=instruments, f_check=f_check, exposure=exposure,
                               outcome=outcome, methods=methods, backend=backend, r=r, out=out, log=self.log,
                               seed=seed, report_metadata=report_metadata)

    @op(group="analysis", input="multi", n_inputs=2, output="files", requires=["tool:R:CCGWAS"], topic="cross_trait", cite=("ccgwas",))
    def run_ccgwas(
        self,
        *,
        n_cases: List[int],
        n_controls: List[int],
        n_overlap_controls: int = 0,
        prevalences: Optional[List[float]] = None,
        h2_liab: Optional[List[float]] = None,
        rg: Optional[float] = None,
        gcov_int: Optional[float] = None,
        m: float = 1e4,
        r: str = "Rscript",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Case-case GWAS between two case-control studies with CC-GWAS (R).

Parameters
----------
n_cases : list of int
    Cases of study 1 and study 2.
n_controls : list of int
    Controls of study 1 and study 2.
n_overlap_controls : int
    Controls shared by the two studies.
prevalences : list of float, optional
    Population prevalences of the two disorders; the ``population_prevalence`` in each
    study's meta when omitted.
h2_liab : list of float, optional
    Liability-scale SNP heritabilities; from ``estimate_h2_by_ldsc`` of each study when
    omitted.
rg : float, optional
    Genetic correlation; from ``estimate_rg_by_ldsc`` of study 1 when omitted.
gcov_int : float, optional
    LDSC cross-trait intercept; from ``estimate_rg_by_ldsc`` of study 1 when omitted.
m : float
    Number of independent causal variants.
r : str
    Rscript executable.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    CC-GWAS input tables (``input_1``, ``input_2``) and output prefix (``prefix``).
"""
        from gwaslab_agent.analysis.r.ccgwas import _run_ccgwas
        from gwaslab_agent.common.errors import UsageError

        self._require_n(2, "analysis.run_ccgwas")
        if len(n_cases) != 2 or len(n_controls) != 2:
            raise UsageError("n_cases and n_controls need 2 entries (study 1, study 2)")
        if prevalences is None:
            prevalences = []
            for study in self.studies:
                value = study.meta.get("gwaslab", {}).get("population_prevalence")
                prevalences.append(float(value) if isinstance(value, (int, float)) else None)
        ldsc_h2 = [getattr(s, "ldsc_h2", None) for s in self.studies]
        ldsc_h2 = [t if isinstance(t, pd.DataFrame) and len(t) > 0 else None for t in ldsc_h2]
        ldsc_rg = getattr(self.studies[0], "ldsc_rg", None)
        ldsc_rg = ldsc_rg if isinstance(ldsc_rg, pd.DataFrame) and len(ldsc_rg) > 0 else None
        files = _run_ccgwas(
            self.data, r=r, group=self.group_name, studies=self.names, prevalences=prevalences,
            ldsc_h2=ldsc_h2, ldsc_rg=ldsc_rg, nstudy=2,
            h2l_A1A0=None if h2_liab is None else h2_liab[0], h2l_B1B0=None if h2_liab is None else h2_liab[1],
            rg_A1A0_B1B0=rg, intercept_A1A0_B1B0=gcov_int, m=m, N_A1=n_cases[0], N_B1=n_cases[1],
            N_A0=n_controls[0], N_B0=n_controls[1], N_overlap_A0B0=n_overlap_controls,
            out="./" if out is None else str(out), log=self.log)
        return {k: Path(v) for k, v in files.items()}

    @op(group="analysis", input="multi", n_inputs=2, output="table", requires=["tool:R:MESuSiE"], topic="finemap", cite=("mesusie",))
    def run_mesusie(
        self,
        *,
        filelist: Path,
        L: int = 10,
        fillldna: bool = False,
        mesusie_args: str = "",
        sample_sizes: Optional[List[int]] = None,
        delete: bool = False,
        out_dir: Optional[Path] = None,
        r: str = "Rscript",
        timeout: Optional[float] = None,
        show_diagnostic: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Cross-ancestry fine-mapping of the two studies with MESuSiE (R).

Parameters
----------
filelist : Path
    File list of per-locus sumstats and per-study LD matrices written by
    :meth:`calculate_ld_matrix_multi`. The studies must use the same variant order and
    effect alleles. ``STUDY`` labels, when present, must agree with the input study order
    declared by ``SUBSTUDY``. Legacy files with missing LD declarations or order files issue a
    warning. Supplied declarations and order files are always checked.
L : int
    Maximum number of causal effects per locus.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero. Missing diagonal or one-sided entries raise an error.
mesusie_args : str
    Extra R arguments appended to ``meSuSie_core``.
sample_sizes : list of int, optional
    Sample sizes of the two studies; mean N_1 / N_2 when omitted.
delete : bool
    Delete the per-locus result files after reading.
out_dir : Path, optional
    Directory of the per-locus result files (next to the inputs when omitted).
r : str
    Rscript executable.
timeout : float, optional
    Timeout of the R script (seconds).
show_diagnostic : bool
    Show the diagnostic plot when one is written.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    PIP and credible set of each variant per locus (GROUP, STUDY, LOCUS).
"""
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.analysis.r.mesusie import _run_mesusie

        self._require_n(2, "analysis.run_mesusie")
        result = _run_mesusie(
            str(filelist), study_names=self.names, r=r, ns=list(sample_sizes) if sample_sizes is not None else self.ns, fillldna=fillldna,
            delete=delete, log=self.log, timeout=timeout, show_diagnostic=show_diagnostic, L=L,
            mesusie_kwargs=mesusie_args, out=None if out_dir is None else str(out_dir), reference_data=self.data,
            group_name=self.group_name, study_name=self.group_name)
        if out is not None:
            write_table(result, out)
        return result

    # ------------------------------------------------------------------ N-way
    @op(group="analysis", input="multi", n_inputs=">=2", output="files", needs=["SNPID", "CHR", "POS", "EA", "NEA"], topic="finemap", cite=("plink2",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def calculate_ld_matrix_multi(
        self,
        *,
        bfile: Optional[List[str]] = None,
        pfile: Optional[List[str]] = None,
        vcf: Optional[List[str]] = None,
        ld_bundle: Optional[List[str]] = None,
        loci: Optional[List[str]] = None,
        window_kb: int = 1000,
        sig_level: float = 5e-8,
        lead_window_kb: int = 1000,
        mode: str = "r",
        exclude_hla: bool = False,
        extra_plink_option: str = "",
        threads: int = 1,
        memory: Optional[int] = None,
        overwrite: bool = False,
        plink: str = "plink",
        plink2: str = "plink2",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Write per-locus sumstats and allele-aligned LD matrices for multi-study fine-mapping.

Parameters
----------
bfile : list of str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome), one per study or one
    for all.
pfile : list of str, optional
    Reference genotypes in PLINK2 format, one per study or one for all.
vcf : list of str, optional
    Reference genotypes in VCF or BCF format, one per study or one for all. Use
    ``"auto"`` for each study's 1000 Genomes panel.
ld_bundle : list of str, optional
    One ordered LD bundle per study, in input study order. Mutually exclusive with genotype inputs.
loci : list of str, optional
    SNPIDs of the loci; lead variants of study 1 (``sig_level``, ``lead_window_kb``) when
    omitted.
window_kb : int
    Half-width of each locus (kb).
sig_level : float
    Significance level of the lead extraction.
lead_window_kb : int
    Window of the lead extraction (kb).
mode : str
    Export signed ``r`` (required by MESuSiE and MultiSuSiE) or squared ``r2``.
exclude_hla : bool
    Skip loci in the HLA region.
extra_plink_option : str
    Extra PLINK options.
threads : int
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
overwrite : bool
    Compatibility option. LD preparation reads the supplied reference files in place.
plink : str
    PLINK 1.9 executable.
plink2 : str
    PLINK 2 executable.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    The file list (``filelist``) for :meth:`run_mesusie` and :meth:`run_multisusie_rss`;
    empty when no locus was written. Studies that use the same reference share one
    LD matrix per locus and have their own summary statistics files.
"""
        from gwaslab_agent.analysis.match_ldmatrix import tofinemapping_m
        from gwaslab_agent.common.errors import InputError, UsageError

        require_human(self.species, "calculate_ld_matrix_multi", exclude_hla=exclude_hla)
        if ld_bundle is not None and any(source is not None for source in (bfile, pfile, vcf)):
            raise UsageError("ld_bundle is mutually exclusive with other LD sources")
        if len({study.build for study in self.studies} - {"99"}) > 1:
            raise InputError("Multi-study LD requires the same genome build for every study")
        path, _file, _plink_log = tofinemapping_m(
            self.data, studies=self.names, group=self.group_name, bfile=_per_study(bfile, self.n, "bfile"),
            pfile=_per_study(pfile, self.n, "pfile"), vcf=_per_study(self._panels(vcf), self.n, "vcf"), loci=loci,
            ld_bundle=ld_bundle, species=self.species, build=self.build,
            out="./" if out is None else str(out), plink=plink, plink2=plink2, window_kb=window_kb,
            threads=threads, mode=mode, exclude_hla=exclude_hla,
            getlead_kwargs={"sig_level": sig_level, "window_kb": lead_window_kb}, memory=memory,
            overwrite=overwrite, log=self.log, suffixes=self.suffixes, extra_plink_option=extra_plink_option)
        return {} if path is None else {"filelist": Path(path)}

    @op(group="analysis", input="multi", n_inputs=">=2", output="table", requires=["tool:R:hyprcoloc"], topic="cross_trait", cite=("hyprcoloc",))
    def run_hyprcoloc(
        self,
        *,
        loci: Optional[List[str]] = None,
        window_kb: int = 1000,
        r: str = "Rscript",
        timeout: Optional[float] = 1800,
        stop_on_error: bool = False,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Multi-trait colocalization of all studies with HyPrColoc (R) at each locus.

Parameters
----------
loci : list of str, optional
    SNPIDs of the loci; joint lead variants (smallest P over the studies) when omitted.
window_kb : int
    Half-width of each locus (kb).
r : str
    Rscript executable.
timeout : float, optional
    Timeout of each R script (seconds).
stop_on_error : bool
    Stop at the first failing locus.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    HyPrColoc results of every locus (PREFIX column).
"""
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.analysis.r.hyprcoloc import _run_hyprcoloc
        from gwaslab_agent.qc.fill import _get_multi_min

        data = self.data
        if loci is None:
            data = _get_multi_min(self.data, col="P", nstudy=self.n, log=self.log)
            mlog10p = [f"MLOG10P_{i + 1}" for i in range(self.n) if f"MLOG10P_{i + 1}" in data.columns]
            if mlog10p:
                data["MLOG10P_MIN"] = data[mlog10p].max(axis=1)
            else:
                import numpy as np

                with np.errstate(divide="ignore"):
                    data["MLOG10P_MIN"] = -np.log10(data["P_MIN"].astype(float))
        result = _run_hyprcoloc(data, r=r, study=self.group_name, traits=self.names, loci=loci, nstudy=self.n,
                                window_kb=window_kb, build=self.build,
                                log=self.log, timeout=timeout, stop_on_error=stop_on_error)
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="multi", n_inputs=">=2", output="files", requires=["tool:python"], topic="cross_trait", cite=("mtag",))
    def run_mtag(
        self,
        *,
        mtag: str,
        python: str = "python",
        ld_ref_panel: Optional[str] = None,
        perfect_gencov: bool = False,
        equal_h2: bool = False,
        no_overlap: bool = False,
        fdr: bool = False,
        n_min: int = 0,
        extra_args: str = "",
        out: Optional[str] = None,
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Multi-trait analysis of all studies with MTAG (command line).

Parameters
----------
mtag : str
    Path of ``mtag.py``.
python : str
    Python executable of the MTAG environment.
ld_ref_panel : str, optional
    LD score reference panel directory.
perfect_gencov : bool
    Assume perfect genetic covariance (``--perfect_gencov``).
equal_h2 : bool
    Assume equal heritabilities (``--equal_h2``).
no_overlap : bool
    Assume no sample overlap (``--no_overlap``).
fdr : bool
    Compute the max FDR (``--fdr``).
n_min : int
    Minimum sample size of a variant (``--n_min``).
extra_args : str
    Extra MTAG flags.
out : str, optional
    MTAG output prefix; ``<group>_<N>studies`` when omitted.
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    MTAG input tables (``input_<i>``) and the output prefix (``prefix``).

Raises
------
InputError
    A study lacks Z, P, EAF or N.
OpError
    MTAG exits with an error.
"""
        from gwaslab_agent.analysis.mtag import _run_mtag

        files = _run_mtag(self.data, python=python, mtag=mtag, study=self.group_name, special_flags=extra_args,
                          ld_ref_panel=ld_ref_panel, traits=self.names, out_prefix=out,
                          perfect_gencov=perfect_gencov, equal_h2=equal_h2, no_overlap=no_overlap, fdr=fdr,
                          n_min=n_min, nstudy=self.n, log=self.log)
        return {k: Path(v) for k, v in files.items()}

    @op(group="analysis", input="multi", n_inputs=">=2", output="table", topic="finemap", cite=("multisusie",))
    def run_multisusie_rss(
        self,
        *,
        filelist: Path,
        rho: float = 0.75,
        L: int = 10,
        scaled_prior_variance: float = 0.2,
        max_iter: int = 100,
        tol: float = 1e-3,
        coverage: float = 0.95,
        min_abs_corr: float = 0,
        single_population_mac_thresh: int = 20,
        multi_population_maf_thresh: float = 0,
        sample_sizes: Optional[List[int]] = None,
        assume_aligned_ld: bool = False,
        fillldna: bool = False,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Fine-map each locus across ancestries with the optional MultiSuSiE Python backend.

Parameters
----------
filelist : Path
    File list of per-locus sumstats and per-study LD matrices written by
    :meth:`calculate_ld_matrix_multi`. Each locus must contain one row per input study
    with signed r coded to EA and the same variant order and alleles across studies.
    ``STUDY`` labels, when present, must agree with the input study order declared by ``SUBSTUDY``.
rho : float
    Prior correlation of the causal effects across studies.
L : int
    Maximum number of causal effects per locus.
scaled_prior_variance : float
    Prior variance of an effect, scaled by the phenotype variance.
max_iter : int
    Maximum IBSS iterations.
tol : float
    Convergence tolerance of the ELBO.
coverage : float
    Coverage of the credible sets.
min_abs_corr : float
    Minimum absolute correlation within a credible set.
single_population_mac_thresh : int
    Minor allele count below which a variant's effect is zeroed in a single population.
multi_population_maf_thresh : float
    MAF below which a variant's effect is zeroed in all populations.
sample_sizes : list of int, optional
    Sample sizes in input study order. Defaults to mean N_i from the studies or locus tables.
assume_aligned_ld : bool
    Allow missing LD declarations or order files for legacy inputs after verifying
    signed r, effect-allele coding and SNP order. Supplied metadata and matrix values
    are still checked.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero. Missing diagonal or one-sided entries raise an error.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    PIP and credible set of each variant per locus (GROUP, STUDY, LOCUS).
"""
        from gwaslab_agent.analysis.multisusie import _run_multisusie_rss
        from gwaslab_agent.io.table import write_table

        result = _run_multisusie_rss(
            filelist=filelist, study_names=self.names, population_sizes=sample_sizes if sample_sizes is not None else self.ns,
            rho=rho, L=L, scaled_prior_variance=scaled_prior_variance, max_iter=max_iter, tol=tol,
            coverage=coverage, min_abs_corr=min_abs_corr, assume_aligned_ld=assume_aligned_ld, fillldna=fillldna,
            single_population_mac_thresh=single_population_mac_thresh,
            multi_population_maf_thresh=multi_population_maf_thresh, log=self.log, reference_data=self.data,
            group_name=self.group_name,
        )
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="multi", n_inputs=">=2", output="table", needs=["CHR", "POS"], topic="cross_trait", cite=("mrmega",))
    def run_meta_regression(
        self,
        *,
        num_pcs: int = 2,
        use_genomic_control: bool = True,
        use_gco: bool = True,
        min_maf: float = 0.01,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Trans-ancestry meta-regression of all studies with MR-MEGA (clean-room native implementation).

Effects are regressed on axes of genetic variation (MDS of allele-frequency distances
between studies). Each fitted variant needs BETA_i, SE_i and EAF_i in at least
``num_pcs + 3`` studies, as in MR-MEGA v0.2. Variants below this limit carry
``SmallCohortCount`` in ``Comments`` when at least one study contributes. N_i
is optional and supplies the sample size and pooled EAF annotations.

Parameters
----------
num_pcs : int
    Number of axes of genetic variation.
use_genomic_control : bool
    Genomic-control correction of the input standard errors.
use_gco : bool
    Second genomic-control correction of the output statistics.
min_maf : float
    Minimum MAF (in every study) of the markers used for the MDS.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    MR-MEGA association, ancestry- and residual-heterogeneity statistics per variant.
"""
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.extension.mrmega.mrmega import meta_regress_mrmega_python
        require_human(self.species, "MR-MEGA")
        result = meta_regress_mrmega_python(self.data, num_pcs=num_pcs, use_genomic_control=use_genomic_control,
                                            use_gco=use_gco, min_maf=min_maf, log=self.log)
        result = pd.DataFrame() if result is None else result
        if out is not None:
            write_table(result, out)
        return result
