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

from gwaslab.common.registry import op
from gwaslab.schema.chromosomes import require_human
from gwaslab.sumstats.multi_mixins.analysis_sem import MultiSemMixin


def _work_dir(out_dir: Optional[Path]) -> tuple[str, Optional[tempfile.TemporaryDirectory]]:
    """``out_dir`` (created) or a temporary directory that the caller cleans up."""
    if out_dir is not None:
        Path(out_dir).mkdir(parents=True, exist_ok=True)
        return str(out_dir), None
    tmp = tempfile.TemporaryDirectory()
    return tmp.name, tmp


def _per_study(value: Optional[List[str]], n: int, name: str) -> Optional[Any]:
    """One reference per study: a single entry is used for every study."""
    from gwaslab.common.errors import UsageError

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
    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["CHR", "POS"], requires=["tool:plink2"], topic="select", see_also="finemap")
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
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Clump the variants of study 1 by LD with PLINK2 to select independent instruments.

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
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
overwrite : bool
    Overwrite converted reference files.
plink2 : str
    PLINK2 executable.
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
        from gwaslab.analysis.clumping import _clump
        from gwaslab.io.formats.tabular import write_table

        self._require_n(2, "analysis.clump_multi")
        with tempfile.TemporaryDirectory() as tmp:
            clumps, _raw, _plink_log = _clump(
                self.data, vcf=self._panel(vcf), scaled=scaled, out=str(Path(tmp) / "clumping_plink2"), p="P_1",
                mlog10p="MLOG10P_1", overwrite=overwrite, bfile=bfile, pfile=pfile, threads=threads, memory=memory,
                clump_p1=clump_p1, clump_p2=clump_p2, clump_r2=clump_r2, clump_kb=clump_kb, delete=True,
                log=self.log, plink2=plink2)
        if out is not None:
            write_table(clumps, out)
        return clumps

    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["SNPID", "CHR", "POS"], requires=["tool:tabix", "extra:allel"], topic="select")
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

A variant that is not in the wide table (i.e. absent from both studies) is replaced by
the first variant of the wide table within ``window_kb`` whose LD r2 with it (in the
VCF reference) exceeds ``ld_r2``.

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
        from gwaslab.analysis.ld_proxy import _extract_with_ld_proxy
        from gwaslab.io.formats.tabular import write_table

        self._require_n(2, "analysis.extract_with_ld_proxy")
        study1 = self.studies[0].data.rename(columns={"EA": "EA_1", "NEA": "NEA_1"})
        table = _extract_with_ld_proxy(snplist=list(variant_ids), common_sumstats=self.data, sumstats1=study1,
                                       vcf_path=self._panel(vcf), tabix=tabix, log=self.log, window_kb=window_kb, ld_threshold=ld_r2)
        if out is not None:
            write_table(table, out)
        return table

    @op(group="analysis", input="multi", n_inputs=2, output="table", needs=["SNPID", "CHR", "POS"],
        requires=["tool:plink2"], topic="cross_trait")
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
        fillldna: bool = True,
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

Locus LD comes from PLINK and one panel; loci are study 1's leads unless ``loci`` is given.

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
    Half-width of each locus (kb).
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
    Replace missing LD values with 0.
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
        from gwaslab.analysis.ld_matrix import _to_finemapping
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.analysis.coloc import _check_backend, _run_coloc_susie_backend

        self._require_n(2, "analysis.run_coloc_susie")
        ns = list(sample_sizes) if sample_sizes is not None else self.ns
        _check_backend(backend, r_args=(coloc_args, susie_args, d1_args, d2_args), ns=ns)
        work, tmp = _work_dir(out_dir)
        try:
            path, _file, _plink_log = _to_finemapping(
                self.data, study=self.group_name, bfile=bfile, pfile=pfile, vcf=self._panel(vcf), loci=loci, out=work,
                plink=plink, plink2=plink2, window_kb=window_kb, sig_level=sig_level, lead_window_kb=lead_window_kb,
                threads=threads, memory=memory, log=self.log, suffixes=self.suffixes)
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
        topic="cross_trait")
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
study 1 (or a SNPID in ``loci``); variants missing BETA or SE in either study are dropped.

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
        from gwaslab.analysis.coloc import _run_coloc_abf_python
        from gwaslab.common.errors import InputError
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.ops.signals import get_lead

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
        requires=["tool:R:TwoSampleMR"], topic="cross_trait")
    def run_two_sample_mr(
        self,
        *,
        instruments: Optional[Path] = None,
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
        r: str = "Rscript",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Two-sample Mendelian randomization with TwoSampleMR (R): study 1 exposure, study 2 outcome.

Parameters
----------
instruments : Path, optional
    Table of instruments with a SNPID column (e.g. from :meth:`clump_multi`); every
    variant of the wide table when omitted.
f_check : float
    Minimum F statistic of an instrument.
n_exposure : int, optional
    Sample size of the exposure, overriding N_1.
n_outcome : int, optional
    Sample size of the outcome, overriding N_2.
binary_exposure : bool
    The exposure is binary.
ncase_exposure : int, optional
    Cases of a binary exposure.
ncontrol_exposure : int, optional
    Controls of a binary exposure.
prevalence_exposure : float, optional
    Population prevalence of a binary exposure.
binary_outcome : bool
    The outcome is binary.
ncase_outcome : int, optional
    Cases of a binary outcome.
ncontrol_outcome : int, optional
    Controls of a binary outcome.
prevalence_outcome : float, optional
    Population prevalence of a binary outcome.
methods : list of str, optional
    TwoSampleMR method names; IVW, simple mode, weighted median, Egger, IVW-MRE and
    weighted mode when omitted.
r : str
    Rscript executable.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    Result file of each table (``mr``, ``heterogeneity``, ``pleiotropy``, ``singlesnp``,
    ``leaveoneout``, ``directionality``) that was written.
"""
        from gwaslab.io.formats.tabular import read_table
        from gwaslab.analysis.r.twosample_mr import _run_two_sample_mr

        self._require_n(2, "analysis.run_two_sample_mr")
        data = self.data
        if instruments is not None:
            ids = read_table(instruments)["SNPID"]
            data = data.loc[data["SNPID"].isin(set(ids)), :]
        files = _run_two_sample_mr(
            data, r=r, out="./" if out is None else str(out), f_check=f_check, exposure1=self.names[0],
            outcome2=self.names[1], n1=n_exposure, n2=n_outcome, binary1=binary_exposure, ncase1=ncase_exposure,
            ncontrol1=ncontrol_exposure, prevalence1=prevalence_exposure, binary2=binary_outcome,
            ncase2=ncase_outcome, ncontrol2=ncontrol_outcome, prevalence2=prevalence_outcome, methods=methods,
            log=self.log)
        return {k: Path(v) for k, v in (files or {}).items()}

    @op(group="analysis", input="multi", n_inputs=2, output="files", requires=["tool:R:CCGWAS"], topic="cross_trait")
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
        from gwaslab.analysis.r.ccgwas import _run_ccgwas
        from gwaslab.common.errors import UsageError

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

    @op(group="analysis", input="multi", n_inputs=2, output="table", requires=["tool:R:MESuSiE"], topic="finemap")
    def run_mesusie(
        self,
        *,
        filelist: Path,
        L: int = 10,
        fillldna: bool = True,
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
    :meth:`calculate_ld_matrix_multi`.
L : int
    Maximum number of causal effects per locus.
fillldna : bool
    Replace missing LD values with 0.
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
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.analysis.r.mesusie import _run_mesusie

        self._require_n(2, "analysis.run_mesusie")
        result = _run_mesusie(
            str(filelist), r=r, ns=list(sample_sizes) if sample_sizes is not None else self.ns, fillldna=fillldna,
            delete=delete, log=self.log, timeout=timeout, show_diagnostic=show_diagnostic, L=L,
            mesusie_kwargs=mesusie_args, out=None if out_dir is None else str(out_dir), reference_data=self.data,
            group_name=self.group_name, study_name=self.group_name)
        if out is not None:
            write_table(result, out)
        return result

    # ------------------------------------------------------------------ N-way
    @op(group="analysis", input="multi", n_inputs=">=2", output="files", needs=["SNPID", "CHR", "POS", "EA", "NEA"], topic="finemap")
    def calculate_ld_matrix_multi(
        self,
        *,
        bfile: Optional[List[str]] = None,
        pfile: Optional[List[str]] = None,
        vcf: Optional[List[str]] = None,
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
        """Write per-locus sumstats and one PLINK LD matrix per study for multi-study fine-mapping.

Parameters
----------
bfile : list of str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome), one per study or one
    for all; give one of ``bfile``, ``pfile`` and ``vcf``.
pfile : list of str, optional
    Reference genotypes in PLINK2 format, one per study or one for all.
vcf : list of str, optional
    Reference genotypes in VCF format, one per study or one for all; an ``"auto"`` entry is the study's 1000 Genomes panel.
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
    PLINK LD flag (``r`` or ``r2``, optionally with modifiers such as ``r square``).
exclude_hla : bool
    Skip loci in the HLA region.
extra_plink_option : str
    Extra PLINK options.
threads : int
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
overwrite : bool
    Overwrite converted reference files.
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
    empty when no locus was written.
"""
        from gwaslab.analysis.match_ldmatrix import tofinemapping_m
        require_human(self.species, "calculate_ld_matrix_multi", exclude_hla=exclude_hla)
        path, _file, _plink_log = tofinemapping_m(
            self.data, studies=self.names, group=self.group_name, bfile=_per_study(bfile, self.n, "bfile"),
            pfile=_per_study(pfile, self.n, "pfile"), vcf=_per_study(self._panels(vcf), self.n, "vcf"), loci=loci,
            out="./" if out is None else str(out), plink=plink, plink2=plink2, window_kb=window_kb,
            threads=threads, mode=mode, exclude_hla=exclude_hla,
            getlead_kwargs={"sig_level": sig_level, "window_kb": lead_window_kb}, memory=memory,
            overwrite=overwrite, log=self.log, suffixes=self.suffixes, extra_plink_option=extra_plink_option)
        return {} if path is None else {"filelist": Path(path)}

    @op(group="analysis", input="multi", n_inputs=">=2", output="table", requires=["tool:R:hyprcoloc"], topic="cross_trait")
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
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.analysis.r.hyprcoloc import _run_hyprcoloc
        from gwaslab.qc.fill import _get_multi_min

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

    @op(group="analysis", input="multi", n_inputs=">=2", output="files", requires=["tool:python"], topic="cross_trait")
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
"""
        from gwaslab.analysis.mtag import _run_mtag

        files = _run_mtag(self.data, python=python, mtag=mtag, study=self.group_name, special_flags=extra_args,
                          ld_ref_panel=ld_ref_panel, traits=self.names, out_prefix=out,
                          perfect_gencov=perfect_gencov, equal_h2=equal_h2, no_overlap=no_overlap, fdr=fdr,
                          n_min=n_min, nstudy=self.n, log=self.log)
        return {k: Path(v) for k, v in files.items()}

    @op(group="analysis", input="multi", n_inputs=">=2", output="table", topic="finemap")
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
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Multi-ancestry fine-mapping of all studies with MultiSuSiE RSS (Python) at each locus.

Parameters
----------
filelist : Path
    File list of per-locus sumstats and per-study LD matrices written by
    :meth:`calculate_ld_matrix_multi`.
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
    Sample size of each study; mean N_i when omitted.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    PIP and credible set of each variant per locus (GROUP, STUDY, LOCUS).
"""
        from gwaslab.analysis.multisusie import _run_multisusie_rss
        from gwaslab.io.formats.tabular import write_table

        with self.log.muted():
            result = _run_multisusie_rss(
                filepath=str(filelist), population_sizes=list(sample_sizes) if sample_sizes is not None else self.ns,
                rho=rho, L=L, scaled_prior_variance=scaled_prior_variance, max_iter=max_iter, tol=tol,
                coverage=coverage, min_abs_corr=min_abs_corr,
                single_population_mac_thresh=single_population_mac_thresh,
                multi_population_maf_thresh=multi_population_maf_thresh, log=self.log, reference_data=self.data, group_name=self.group_name, study_name=self.group_name)
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="multi", n_inputs=">=2", output="table", needs=["CHR", "POS"], topic="cross_trait")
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
        """Trans-ancestry meta-regression of all studies with MR-MEGA (Python reimplementation).

Effects are regressed on axes of genetic variation (MDS of allele-frequency distances
between studies). Needs BETA_i, SE_i, EAF_i and N_i, and more than ``num_pcs + 2``
studies.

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
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.extension.mrmega.mrmega import meta_regress_mrmega_python
        require_human(self.species, "MR-MEGA")
        result = meta_regress_mrmega_python(self.data, num_pcs=num_pcs, use_genomic_control=use_genomic_control,
                                            use_gco=use_gco, min_maf=min_maf, log=self.log)
        result = pd.DataFrame() if result is None else result
        if out is not None:
            write_table(result, out)
        return result
