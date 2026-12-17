"""GeneScoreMixin: gene-level and score ``analysis`` ops run with external tools (MAGMA, scDRS, PLINK2 PRS); part of ``AnalysisMixin``."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab_agent.common.registry import op




class GeneScoreMixin:
    """MAGMA, scDRS and PRS ``analysis`` ops; composed into ``AnalysisMixin``."""

    @op(group="analysis", input="sumstats", output="files", needs=["CHR", "POS", "P", "N"], requires=["tool:magma"], topic="annotation", cite=("magma",))
    def run_magma(
        self,
        *,
        ref_path: Path,
        gene_loc: Path,
        set_annot: Optional[Path] = None,
        id_to_use: str = "rsID",
        window_up_kb: int = 35,
        window_down_kb: int = 10,
        exclude_hla: bool = True,
        delete: bool = True,
        magma: str = "magma",
        build: Optional[str] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> dict[str, Path]:
        """Run MAGMA gene annotation, gene analysis and (optionally) gene-set analysis.

Parameters
----------
ref_path : Path
    PLINK prefix of the MAGMA LD reference.
gene_loc : Path
    MAGMA gene location file.
set_annot : Path, optional
    Gene-set annotation file; gene-set analysis is skipped when omitted.
id_to_use : str
    Variant ID column matched to the reference.
window_up_kb : int
    Upstream annotation window (kb).
window_down_kb : int
    Downstream annotation window (kb).
exclude_hla : bool
    Drop the HLA region first.
delete : bool
    Delete the intermediate P value file.
magma : str
    MAGMA executable.
build : str, optional
    Genome build; the sumstats build when omitted.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    MAGMA output files (``genes_annot``, ``genes_out``, ``genes_raw`` and ``gsa_out``).
"""
        from gwaslab_agent.analysis.magma import _run_magma
        from gwaslab_agent.schema.chromosomes import _HUMAN, canonical_species

        if exclude_hla and canonical_species(self.species) not in _HUMAN:
            self.log.warning("exclude_hla skipped: the HLA region (chr6) is human; species is {!r}".format(self.species))
            exclude_hla = False
        files = _run_magma(self.data, magma=magma, study=self.meta["gwaslab"]["study_name"],
                           exclude_hla=exclude_hla, window_up_kb=window_up_kb, window_down_kb=window_down_kb,
                           id_to_use=id_to_use, ref=str(ref_path), gene_loc=str(gene_loc),
                           set_annot=None if set_annot is None else str(set_annot),
                           out_dir=None if out is None else str(out), delete=delete,
                           build=self.build if build is None else build, log=self.log)
        return {key: Path(value) for key, value in files.items() if value is not None}

    @op(group="analysis", input="sumstats", output="files", requires=["tool:scdrs"], topic="annotation", cite=("scdrs",))
    def run_scdrs(
        self,
        *,
        h5ad_file: Path,
        zscore_file: Optional[Path] = None,
        out_file: Optional[Path] = None,
        out_folder: Optional[Path] = None,
        group_analysis: Optional[str] = None,
        gene_analysis: bool = False,
        gs_species: str = "human",
        h5ad_species: str = "human",
        flag_filter_data: bool = True,
        flag_raw_count: bool = True,
        munge_gs: bool = True,
        compute_score: bool = True,
        perform_downstream: bool = True,
        scdrs: str = "scdrs",
        python: str = "python",
        conda_env: Optional[str] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> dict[str, Path]:
        """Run scDRS (munge-gs, compute-score and downstream analyses) on MAGMA gene z-scores.

Parameters
----------
h5ad_file : Path
    Single-cell data (``.h5ad``).
zscore_file : Path, optional
    MAGMA gene z-score file of the trait.
out_file : Path, optional
    Gene set file written by munge-gs.
out_folder : Path, optional
    Folder of the compute-score results.
group_analysis : str, optional
    Cell annotation column of the group analysis.
gene_analysis : bool
    Run the gene analysis.
gs_species : str
    Species of the gene set.
h5ad_species : str
    Species of the single-cell data.
flag_filter_data : bool
    Filter cells and genes in compute-score.
flag_raw_count : bool
    The single-cell data holds raw counts.
munge_gs : bool
    Run munge-gs.
compute_score : bool
    Run compute-score.
perform_downstream : bool
    Run the downstream analyses.
scdrs : str
    scDRS executable.
python : str
    Python executable.
conda_env : str, optional
    Conda environment to run scDRS in.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    The gene set file (``gs_file``) and the compute-score folder (``out_folder``).
"""
        from gwaslab_agent.analysis.scdrs import _run_scdrs

        def _str(path):
            return None if path is None else str(path)

        files = _run_scdrs(self.data, scdrs=scdrs, python=python, study=self.meta["gwaslab"]["study_name"],
                           conda_env=conda_env, zscore_file=_str(zscore_file), out_file=_str(out_file),
                           h5ad_file=str(h5ad_file), out_folder=_str(out_folder), group_analysis=group_analysis,
                           gene_analysis=gene_analysis, gs_species=gs_species, h5ad_species=h5ad_species,
                           flag_filter_data=flag_filter_data, flag_raw_count=flag_raw_count, munge_gs=munge_gs,
                           compute_score=compute_score, perform_downstream=perform_downstream,
                           out_dir="./" if out is None else str(out), log=self.log)
        return {key: Path(value) for key, value in files.items() if value is not None}

    @op(group="analysis", input="sumstats", output="table", requires=["tool:plink2"], topic="prs", cite=("plink2",))
    def calculate_prs(
        self,
        *,
        bfile: Optional[str] = None,
        pfile: Optional[str] = None,
        vcf: Optional[str] = None,
        weights: Path | pd.DataFrame | None = None,
        id_to_use: Optional[str] = None,
        mode: Optional[str] = None,
        threads: int = 1,
        memory: Optional[int] = None,
        overwrite: bool = False,
        plink: str = "plink",
        plink2: str = "plink2",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Score target genotypes with PLINK2 using the effects in the sumstats.

Parameters
----------
bfile : str, optional
    Target genotypes in PLINK1 format (``@`` is the chromosome); give one of ``bfile``,
    ``pfile`` and ``vcf``.
pfile : str, optional
    Target genotypes in PLINK2 format.
vcf : str, optional
    Target genotypes in VCF format.
weights : Path or pandas.DataFrame, optional
    Score weights in GWASLab columns, such as the lead table from clump.
    Uses all rows of the study when omitted.
id_to_use : str, optional
    Variant ID column matched to the target IDs; CHR, POS and alleles when omitted.
mode : str, optional
    PLINK 2 scoring modifiers. The default uses BETA and mean imputation.
    Use ``se`` to propagate independent per-variant SE values.
threads : int
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
overwrite : bool
    Legacy option. VCF conversion uses a fresh temporary PGEN fileset.
plink : str
    Legacy option. PLINK 2 reads both BED and PGEN inputs.
plink2 : str
    PLINK 2 executable.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Per-sample score sums over chromosomes and SCORE1_AVG_recal.
"""
        import tempfile

        from gwaslab_agent.analysis.prs import _calculate_prs
        from gwaslab_agent.io.table import _read_table_with_ids, write_table

        if weights is None:
            weights = self.data
        elif not isinstance(weights, pd.DataFrame):
            ids = (id_to_use,) if id_to_use is not None else ()
            weights = _read_table_with_ids(weights, *ids)
        with tempfile.TemporaryDirectory() as tmp:
            scores = _calculate_prs(weights, bfile=bfile, pfile=pfile, vcf=vcf,
                                    species=self.species, build=self.build, out=tmp, id_to_use=id_to_use,
                                    threads=threads, memory=memory, mode=mode, plink2=plink2, log=self.log)
        if out is not None:
            write_table(scores, out)
        return scores
