"""FinemapMixin: LD matrix, SuSiE fine-mapping and clumping ``analysis`` ops; part of ``AnalysisMixin``."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab_agent.common.registry import op


def _save_susie_diagnostics(diagnostics: list, log: Any) -> None:
    """Draw and save the LD-consistency plot of each locus (python SuSiE backend)."""
    if not diagnostics:
        return
    from gwaslab_agent.viz.layout.save import save_figure
    from gwaslab_agent.viz.plots.susie_diagnostic import plot_susie_diagnostic

    for path, table, lam in diagnostics:
        with log.muted():
            fig = plot_susie_diagnostic(table, lam=lam, log=log)
        save_figure(fig, path)
        log.write(f"  -SuSiE diagnostic plot to: {path}")


class FinemapMixin:
    """LD, fine-mapping and clumping ``analysis`` ops; composed into ``AnalysisMixin``."""

    @op(group="analysis", input="sumstats", output="files", needs=["SNPID", "CHR", "POS", "EA", "NEA"], topic="finemap", cite=("plink2",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def calculate_ld_matrix(
        self,
        *,
        bfile: Optional[str] = None,
        pfile: Optional[str] = None,
        vcf: Optional[str] = None,
        bgen: Optional[str] = None,
        sample: Optional[str] = None,
        loci: Optional[list[str]] = None,
        loci_chrpos: Optional[list[str]] = None,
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
    ) -> dict[str, Path]:
        """Write per-locus sumstats and PLINK LD matrices for fine-mapping.

Parameters
----------
bfile : str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome); give one of
    ``bfile``, ``pfile``, ``vcf`` and ``bgen``.
pfile : str, optional
    Reference genotypes in PLINK2 format.
vcf : str, optional
    Reference genotypes in VCF format;
    ``"auto"``: the 1000 Genomes panel of the study's ancestry and build.
bgen : str, optional
    Reference genotypes in BGEN format.
sample : str, optional
    Sample file of ``bgen``.
loci : list of str, optional
    SNPIDs of the loci; lead variants (``sig_level``, ``lead_window_kb``) when omitted.
loci_chrpos : list of str, optional
    Loci as ``CHR:POS``.
window_kb : int
    Half-width ``w`` of each locus (kb); the locus is the half-open ``[POS - w, POS + w)``.
sig_level : float
    Significance level of the lead extraction.
lead_window_kb : int
    Window of the lead extraction (kb).
mode : str
    Export signed LD (``r``, required by SuSiE RSS) or squared LD (``r2``).
    Both matrix axes follow the exported locus summary statistics order. The legacy
    ``square`` and ``gz`` modifiers are also accepted.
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
    The file list of loci, sumstats and LD matrices (``filelist``); empty when no locus
    was written. The list is also kept for :meth:`run_susie_rss`.
"""
        vcf = self._panel(vcf)
        from gwaslab_agent.analysis.ld_matrix import _to_finemapping
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "calculate_ld_matrix", exclude_hla=exclude_hla)

        chrpos = None
        if loci_chrpos is not None:
            chrpos = [tuple(int(x) for x in item.split(":")) for item in loci_chrpos]
        path, file, plink_log = _to_finemapping(
            self.data, study=self.meta["gwaslab"]["study_name"], bfile=bfile, pfile=pfile, vcf=vcf, bgen=bgen,
            sample=sample, loci=loci, loci_chrpos=chrpos, out="./" if out is None else str(out),
            plink=plink, plink2=plink2, window_kb=window_kb, sig_level=sig_level, lead_window_kb=lead_window_kb,
            threads=threads, mode=mode, exclude_hla=exclude_hla, memory=memory, overwrite=overwrite,
            extra_plink_option=extra_plink_option, log=self.log, species=self.species, build=self.build)
        self.finemapping["path"], self.finemapping["file"], self.finemapping["plink_log"] = path, file, plink_log
        return {} if path is None else {"filelist": Path(path)}

    @op(group="analysis", input="sumstats", output="files", needs=["SNPID", "CHR", "POS", "EA", "NEA"], topic="finemap")
    def extract_ld_matrix(
        self,
        *,
        ld_map_path: str,
        ld_path: str,
        ld_fmt: Literal["npz", "txt"] = "npz",
        ld_statistic: Optional[Literal["r", "r2"]] = None,
        ld_if_square: bool = False,
        ld_if_add_T: bool = False,
        ld_map_rename_dic: Optional[dict[str, str]] = None,
        ld_map_kwargs: Optional[dict[str, Any]] = None,
        loci: Optional[list[str]] = None,
        window_kb: int = 1000,
        sig_level: float = 5e-8,
        lead_window_kb: int = 1000,
        exclude_hla: bool = False,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> dict[str, Path]:
        """Write per-locus sumstats and LD matrices extracted from precomputed LD files.

Parameters
----------
ld_map_path : str
    Variant map of the LD matrix (``@`` is the chromosome).
ld_path : str
    LD matrix file (``@`` is the chromosome).
ld_fmt : str
    LD matrix format.
ld_statistic : str, optional
    Statistic of the input LD matrix. For signed ``r``, the map's EA is the counted allele.
    Omit for legacy LD without a statistic declaration.
ld_if_square : bool
    Square the input correlations, producing ``r2``.
ld_if_add_T : bool
    Reflect one stored triangle while keeping its diagonal.
ld_map_rename_dic : dict, optional
    Rename map columns to SNPID, CHR, POS, EA and NEA.
ld_map_kwargs : dict, optional
    Extra ``pandas.read_csv`` arguments for the map.
loci : list of str, optional
    SNPIDs of the loci; lead variants (``sig_level``, ``lead_window_kb``) when omitted.
window_kb : int
    Half-width ``w`` of each locus (kb); the locus is the half-open ``[POS - w, POS + w)``.
sig_level : float
    Significance level of the lead extraction.
lead_window_kb : int
    Window of the lead extraction (kb).
exclude_hla : bool
    Skip loci in the HLA region.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    The file list of loci, sumstats and LD matrices (``filelist``); empty when no locus
    was written. The list is also kept for :meth:`run_susie_rss`.
"""
        from gwaslab_agent.analysis.ld_load import _to_finemapping_using_ld
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "extract_ld_matrix", exclude_hla=exclude_hla)

        path, file, plink_log = _to_finemapping_using_ld(
            self.data, study=self.meta["gwaslab"]["study_name"], ld_map_path=ld_map_path, ld_path=ld_path,
            ld_fmt=ld_fmt, ld_statistic=ld_statistic, ld_if_square=ld_if_square, ld_if_add_T=ld_if_add_T,
            ld_map_rename_dic=ld_map_rename_dic, ld_map_kwargs=ld_map_kwargs, loci=loci,
            out="./" if out is None else str(out), window_kb=window_kb, sig_level=sig_level,
            lead_window_kb=lead_window_kb, exclude_hla=exclude_hla, log=self.log,
            species=self.species, build=self.build)
        self.finemapping["path"], self.finemapping["file"], self.finemapping["plink_log"] = path, file, plink_log
        return {} if path is None else {"filelist": Path(path)}

    @op(group="analysis", input="sumstats", output="table", needs=["SNPID", "CHR", "POS"], topic="finemap", cite=("susie", "susie_rss"))
    def run_susie_rss(
        self,
        *,
        filelist: Optional[Path] = None,
        mode: Literal["bs", "z"] = "bs",
        L: int = 10,
        max_iter: int = 100,
        min_abs_corr: float = 0.5,
        refine: bool = False,
        sample_size: Optional[int] = None,
        fillldna: bool = False,
        backend: Literal["python", "R"] = "python",
        susie_kwargs: Optional[dict[str, Any]] = None,
        susie_args: str = "",
        delete: bool = False,
        out_dir: Optional[Path] = None,
        r: str = "Rscript",
        timeout: Optional[float] = None,
        show_diagnostic: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Fine-map each locus with SuSiE-RSS and collect PIPs and credible sets.

The default ``python`` backend is a numpy port of ``susieR::susie_rss`` and needs no R;
``backend="R"`` runs susieR itself through Rscript. Both give the same table.

Parameters
----------
filelist : Path, optional
    File list written by :meth:`calculate_ld_matrix` or :meth:`extract_ld_matrix`; the
    one from the last such call when omitted. LD must be signed r in summary-statistics
    order and coded to EA. Legacy files with missing LD declarations or order files
    issue a warning. Supplied declarations and order files are always checked.
mode : str
    ``bs`` uses BETA and SE; ``z`` uses Z.
L : int
    Maximum number of causal effects per locus.
max_iter : int
    Maximum IBSS iterations.
min_abs_corr : float
    Minimum absolute correlation within a credible set.
refine : bool
    Refine the SuSiE fit.
sample_size : int, optional
    Sample size; median N of each locus when omitted.
fillldna : bool
    Fill symmetric, off-diagonal LD NaN pairs with zero. Missing diagonal or one-sided entries raise an error.
backend : str
    ``python`` (built in) or ``R`` (susieR through Rscript).
susie_kwargs : dict, optional
    Extra ``susie_rss`` arguments for the python backend, such as ``{"coverage": 0.9}``.
susie_args : str
    Extra R arguments appended to the ``susie_rss`` call (R backend).
delete : bool
    Delete the per-locus result files after reading.
out_dir : Path, optional
    Directory of the per-locus result files (next to the inputs when omitted).
r : str
    Rscript executable (R backend).
timeout : float, optional
    Timeout of the R script in seconds (R backend).
show_diagnostic : bool
    Run the ``kriging_rss`` consistency diagnostic after LD input validation and save the
    plot of observed versus expected z next to each locus's PIP table. The Python backend
    also logs lambda and possible allele flips.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    PIP and credible set of each variant per locus; also stored in ``pipcs``.
"""
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.analysis.r.susie import _run_susie_rss
        from gwaslab_agent.analysis.susie import _run_susie_rss_python
        from gwaslab_agent.common.errors import InputError

        if filelist is None:
            filelist = self.finemapping.get("path")
        if filelist is None:
            raise InputError("run_susie_rss needs filelist (or calculate_ld_matrix / extract_ld_matrix first)")
        if backend == "R":
            self.pipcs = _run_susie_rss(self.data, filelist=str(filelist), r=r, mode=mode,
                                        out_dir=None if out_dir is None else str(out_dir), max_iter=max_iter,
                                        min_abs_corr=min_abs_corr, refine=refine, L=L, fillldna=fillldna,
                                        n=sample_size, delete=delete, susie_args=susie_args, timeout=timeout,
                                        show_diagnostic=show_diagnostic, log=self.log)
        elif backend == "python":
            if susie_args:
                raise InputError("susie_args is R code (backend='R'); pass susie_kwargs={...} to the python backend")
            diagnostics: list = []
            self.pipcs = _run_susie_rss_python(self.data, filelist=str(filelist), mode=mode,
                                               out_dir=None if out_dir is None else str(out_dir),
                                               max_iter=max_iter, min_abs_corr=min_abs_corr, refine=refine, L=L,
                                               fillldna=fillldna, n=sample_size, delete=delete,
                                               susie_kwargs=susie_kwargs, show_diagnostic=show_diagnostic,
                                               diagnostics=diagnostics, log=self.log)
            _save_susie_diagnostics(diagnostics, self.log)
        else:
            raise InputError(f"backend must be 'python' or 'R', got {backend!r}")
        self.finemapping["pipcs"] = self.pipcs
        if out is not None:
            write_table(self.pipcs, out)
        return self.pipcs

    @op(group="analysis", input="sumstats", output="table", topic="finemap")
    def get_cs_lead(
        self,
        *,
        pipcs: Optional[Path] = None,
        out: Optional[Path] = None,
    ) -> pd.DataFrame:
        """Return the variant with the highest PIP in each credible set.

Of variants with tied PIPs, the first row of the table is returned.

Parameters
----------
pipcs : Path, optional
    PIP and credible set table (as written by :meth:`run_susie_rss`); the stored
    ``pipcs`` when omitted.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).

Returns
-------
pandas.DataFrame
    One row per credible set (STUDY, LOCUS, CREDIBLE_SET_INDEX).
"""
        from gwaslab_agent.io.table import read_table, write_table
        from gwaslab_agent.analysis.r.susie import _get_cs_lead

        table = self.pipcs if pipcs is None else read_table(pipcs)
        missing = [c for c in ("STUDY", "LOCUS", "PIP", "CREDIBLE_SET_INDEX") if c not in getattr(table, "columns", ())]
        if missing:
            from gwaslab_agent.common.errors import InputError
            raise InputError(f"analysis.get_cs_lead needs a PIP and credible set table; missing {', '.join(missing)}",
                             hint_op="analysis.run_susie_rss")
        leads = _get_cs_lead(table)
        if out is not None:
            write_table(leads, out)
        return leads

    @op(group="analysis", input="sumstats", output="table", needs=["SNPID", "CHR", "POS"], topic="select", see_also="finemap", cite=("plink2",), cite_when={"kg_phase3": "a reference of \"auto\" (1000 Genomes panel) on GRCh37", "kg_30x": "a reference of \"auto\" (1000 Genomes panel) on GRCh38"})
    def clump(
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
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Clump significant variants by LD using PLINK 2 or the built-in backend.

Parameters
----------
bfile : str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome); give one of ``bfile``,
    ``pfile`` and ``vcf``.
pfile : str, optional
    Reference genotypes in PLINK2 format.
vcf : str, optional
    Reference genotypes in VCF format;
    ``"auto"``: the 1000 Genomes panel of the study's ancestry and build.
clump_p1 : float
    P threshold of index variants.
clump_p2 : float
    P threshold of clumped variants.
clump_r2 : float
    r2 threshold of clumping.
clump_kb : int
    Clumping window (kb).
scaled : bool
    Clump on MLOG10P instead of P.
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
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Index variants of the clumps (sumstats rows); also stored in ``clumps["clumps"]``,
    with the clump table in ``clumps["clumps_raw"]``.
"""
        import tempfile

        from gwaslab_agent.analysis.clumping import _clump
        from gwaslab_agent.common.registry import check_needs
        from gwaslab_agent.io.table import write_table

        check_needs(self, ["MLOG10P" if scaled else "P"], op_name="analysis.clump")
        vcf = self._panel(vcf)

        with tempfile.TemporaryDirectory() as tmp:
            self.clumps["clumps"], self.clumps["clumps_raw"], self.clumps["plink_log"] = _clump(
                self.data, vcf=vcf, scaled=scaled, out=str(Path(tmp) / "clumping_plink2"), overwrite=overwrite,
                bfile=bfile, pfile=pfile, threads=threads, memory=memory, clump_p1=clump_p1, clump_p2=clump_p2,
                clump_r2=clump_r2, clump_kb=clump_kb, delete=True, log=self.log, plink2=plink2,
                backend=backend, species=self.species, build=self.build)
        if out is not None:
            write_table(self.clumps["clumps"], out)
        return self.clumps["clumps"]
