"""AnalysisMixin: ``analysis`` ops of ``Sumstats`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from typing import TYPE_CHECKING
from gwaslab.common.registry import op
from typing import Optional
from typing import Any
from typing import Literal
from typing import Tuple
from pathlib import Path
import pandas as pd

if TYPE_CHECKING:
    pass


class AnalysisMixin:
    """``analysis`` ops; mixed into ``Sumstats``."""

    @op(group="analysis", input="sumstats", output="table", needs=["SNPID", "CHR", "POS", "EA", "NEA"])
    def get_proxy(
        self,
        *,
        snplist: list[str],
        ref_path: Path,
        window_kb: int = 500,
        ld_threshold: float = 0.8,
        include_all: bool = False,
        tabix: Optional[str] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Find LD proxies in the sumstats for a list of variants, using a reference VCF.

Parameters
----------
snplist : list of str
    SNPIDs to find proxies for.
ref_path : Path
    Reference genotype VCF (bgzipped and indexed).
window_kb : int
    Half-width (kb) of the region searched around each variant.
ld_threshold : float
    Minimum r2 between a proxy and the variant.
include_all : bool
    Also return reference variants in LD that are not in the sumstats.
tabix : str, optional
    tabix executable; found on PATH when omitted.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Proxies with RSQ and LD_REF_VARIANT, sorted by RSQ (descending).
"""
        from gwaslab.analysis.ld_proxy import _extract_ld_proxy
        from gwaslab.analysis.outputs import write_table

        proxies = _extract_ld_proxy(self.data, snplist=snplist, vcf_path=str(ref_path), tabix=tabix,
                                    window_kb=window_kb, ld_threshold=ld_threshold, include_all=include_all,
                                    log=self.log, verbose=verbose)
        if out is not None:
            write_table(proxies, out)
        return proxies

    @op(group="analysis", input="sumstats", output="value", needs=["CHR", "POS", "EA", "NEA", "EAF"])
    def infer_ancestry(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[Literal["1kg_hm3_hg19_eaf", "1kg_hm3_hg38_eaf"]] = None,
        build: Optional[str] = None,
        verbose: bool = True,
    ) -> str:
        """Infer the closest 1000 Genomes population from EAF by mean Fst.

Parameters
----------
ref_path : Path, optional
    Allele frequency table with CHR, POS, REF, ALT and one column per population.
ref_name : str, optional
    Registered allele frequency reference; with neither, the downloaded PAN panel is
    used when available, otherwise the bundled core panel.
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build of the sumstats.
verbose : bool
    Write progress to the log.

Returns
-------
str
    Closest (sub)population code, also stored in ``meta["gwaslab"]["inferred_ancestry"]``.
"""
        from gwaslab.analysis.infer_ancestry import _infer_ancestry

        if ref_path is not None and ref_name is not None:
            raise ValueError("give ref_path or ref_name, not both")
        ancestry_af = str(ref_path) if ref_path is not None else ref_name
        ancestry = _infer_ancestry(self.data, ancestry_af=ancestry_af,
                                   build=self.build if build is None else build,
                                   log=self.log, verbose=verbose)
        self.meta["gwaslab"]["inferred_ancestry"] = ancestry
        return ancestry

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS"])
    def get_novel(
        self,
        *,
        known_path: Optional[Path] = None,
        efo: Optional[list[str]] = None,
        only_novel: bool = False,
        if_get_lead: bool = True,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        novel_window_kb: int = 1000,
        group_key: Optional[str] = None,
        use_p: bool = False,
        anno: bool = False,
        wc_correction: bool = False,
        source: Literal["ensembl", "refseq"] = "ensembl",
        show_child_traits: bool = True,
        use_cache: bool = True,
        cache_dir: str = "./",
        size: int = 200,
        sort: Optional[str] = None,
        direction: Optional[Literal["asc", "desc"]] = None,
        catalog_query: Optional[dict[str, Any]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Mark lead variants as novel or known by distance to known loci.

Parameters
----------
known_path : Path, optional
    Whitespace-separated table of known loci with CHR and POS (optional SNPID, PUBMEDID,
    AUTHOR, EFOID and ``group_key``).
efo : list of str, optional
    EFO IDs, MONDO IDs or trait names whose GWAS Catalog associations are the known loci.
only_novel : bool
    Return only the novel variants.
if_get_lead : bool
    Extract lead variants first (``sig_level``, ``window_kb``); otherwise compare every row.
sig_level : float
    Significance level of the lead extraction (and of GWAS Catalog associations).
window_kb : int
    Window of the lead extraction (kb).
novel_window_kb : int
    A lead farther than this from every known locus is novel (kb).
group_key : str, optional
    Compare only within groups of this column (present in both tables).
use_p : bool
    Rank leads by P instead of MLOG10P.
anno : bool
    Annotate leads with the nearest gene.
wc_correction : bool
    Apply winner's curse correction to the leads.
source : str
    Gene annotation source for ``anno``.
show_child_traits : bool
    Include child traits of ``efo``.
use_cache : bool
    Use cached GWAS Catalog responses in ``cache_dir``.
cache_dir : str
    Directory of the GWAS Catalog cache.
size : int
    Page size of the GWAS Catalog download.
sort : str, optional
    GWAS Catalog sort field (local sort by P when omitted).
direction : str, optional
    Sort direction with ``sort``.
catalog_query : dict, optional
    Extra GWAS Catalog ``/v2/associations`` query parameters (for example
    ``{"extended_geneset": True}``).
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Leads with NOVEL, DISTANCE_TO_KNOWN, LOCATION_OF_KNOWN and the nearest known locus.
"""
        from gwaslab.analysis.novel import _get_novel
        from gwaslab.analysis.outputs import write_table

        output = _get_novel(self.data,
                            known=None if known_path is None else str(known_path),
                            efo=efo, only_novel=only_novel, if_get_lead=if_get_lead,
                            sig_level=sig_level, window_kb=window_kb, novel_window_kb=novel_window_kb,
                            group_key=group_key, use_p=use_p, anno=anno, wc_correction=wc_correction,
                            source=source, show_child_traits=show_child_traits, use_cache=use_cache,
                            cache_dir=cache_dir, size=size, sort=sort, direction=direction,
                            catalog_kwargs=catalog_query, build=self.build,
                            log=self.log, verbose=verbose)
        if out is not None:
            write_table(output, out)
        return output

    @op(group="analysis", input="sumstats", output="table", needs=["rsID"], requires=["network"])
    def get_associations(
        self,
        *,
        fetch_metadata: bool = False,
        fetch_traits: Optional[bool] = None,
        fetch_studies: Optional[bool] = None,
        fetch_variants: Optional[bool] = None,
        gcv2_columns: Optional[list[str]] = None,
        use_gcv2_format: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Look up the GWAS Catalog associations of the variants (by rsID, at most 100).

Parameters
----------
fetch_metadata : bool
    Also fetch traits, studies and variants (more API calls).
fetch_traits : bool, optional
    Fetch traits; follows ``fetch_metadata`` when omitted.
fetch_studies : bool, optional
    Fetch studies; follows ``fetch_metadata`` when omitted.
fetch_variants : bool, optional
    Fetch variants; follows ``fetch_metadata`` when omitted.
gcv2_columns : list of str, optional
    Columns kept in the GCV2 format.
use_gcv2_format : bool
    Return the GWASLab GCV2 format.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    One row per variant with its first association (empty when none). All associations
    are kept in ``self.associations``.
"""
        from gwaslab.analysis.outputs import write_table
        from gwaslab.analysis.phewas import _extract_associations

        associations_full, associations_summary = _extract_associations(
            self.data, fetch_metadata=fetch_metadata, fetch_traits=fetch_traits,
            fetch_studies=fetch_studies, fetch_variants=fetch_variants, gcv2_columns=gcv2_columns,
            use_gcv2_format=use_gcv2_format, log=self.log, verbose=verbose)
        self.associations = associations_full
        if associations_summary is None:
            associations_summary = pd.DataFrame()
        if out is not None:
            write_table(associations_summary, out)
        return associations_summary

    def _hapmap3_rows(self, *, build: Optional[str], match_allele: bool, how: str, verbose: bool) -> pd.DataFrame:
        """HapMap3 rows of the sumstats (a new frame; the sumstats are not changed)."""
        from gwaslab.ops.hapmap3 import get_hapmap3
        return get_hapmap3(self.data, build=self.build if build is None else build, verbose=verbose,
                           match_allele=match_allele, log=self.log)

    def _prevalences(self) -> Tuple[Optional[float], Optional[float]]:
        """Sample and population prevalence from the metadata (None when unknown)."""
        values = []
        for key in ("sample_prevalence", "population_prevalence"):
            value = self.meta["gwaslab"].get(key, "Unknown")
            values.append(None if value in ("Unknown", None) else float(value))
        if None in values:
            return None, None
        return values[0], values[1]

    @op(group="analysis", input="sumstats", output="files", needs=["CHR", "POS", "EA", "NEA", "BETA", "SE"])
    def run_prscs(
        self,
        *,
        ref_dir: Path,
        bim_prefix: str,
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
        how: Literal["inner", "left", "right"] = "inner",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> dict[str, Path]:
        """Estimate PRS-CS posterior effect sizes from the HapMap3 variants of the sumstats.

Parameters
----------
ref_dir : Path
    PRS-CS LD reference directory.
bim_prefix : str
    Prefix of the target PLINK ``.bim`` file.
n_gwas : int, optional
    GWAS sample size; median N when omitted.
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
    Random seed.
threads : int
    Threads (one chromosome per thread).
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
how : str
    Merge type of the HapMap3 match.
out : Path, optional
    Output directory (current directory when omitted).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    Posterior effect files by chromosome (``chr1`` ...).
"""
        from gwaslab.analysis.prscs import _run_prscs

        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, how=how, verbose=verbose)
        files = _run_prscs(insumstats, ref_dir=str(ref_dir), bim_prefix=bim_prefix, a=a, b=b, phi=phi,
                           n_gwas=n_gwas, n_iter=n_iter, n_burnin=n_burnin, thin=thin,
                           out_dir="./" if out is None else str(out), chrom=chromosomes, beta_std=beta_std,
                           write_psi=write_psi, write_pst=write_pst, seed=seed,
                           threads=threads, log=self.log)
        return {key: Path(value) for key, value in files.items()}

    @op(group="analysis", input="sumstats", output="files", needs=["CHR", "POS", "P", "N"], requires=["tool:magma"])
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
        from gwaslab.analysis.magma import _run_magma

        files = _run_magma(self.data, magma=magma, study=self.meta["gwaslab"]["study_name"],
                           exclude_hla=exclude_hla, window_up_kb=window_up_kb, window_down_kb=window_down_kb,
                           id_to_use=id_to_use, ref=str(ref_path), gene_loc=str(gene_loc),
                           set_annot=None if set_annot is None else str(set_annot),
                           out_dir=None if out is None else str(out), delete=delete,
                           build=self.build if build is None else build, log=self.log, verbose=verbose)
        return {key: Path(value) for key, value in files.items() if value is not None}

    @op(group="analysis", input="sumstats", output="files", requires=["tool:scdrs"])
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
        from gwaslab.analysis.scdrs import _run_scdrs

        def _str(path):
            return None if path is None else str(path)

        files = _run_scdrs(self.data, scdrs=scdrs, python=python, study=self.meta["gwaslab"]["study_name"],
                           conda_env=conda_env, zscore_file=_str(zscore_file), out_file=_str(out_file),
                           h5ad_file=str(h5ad_file), out_folder=_str(out_folder), group_analysis=group_analysis,
                           gene_analysis=gene_analysis, gs_species=gs_species, h5ad_species=h5ad_species,
                           flag_filter_data=flag_filter_data, flag_raw_count=flag_raw_count, munge_gs=munge_gs,
                           compute_score=compute_score, perform_downstream=perform_downstream,
                           out_dir="./" if out is None else str(out), log=self.log, verbose=verbose)
        return {key: Path(value) for key, value in files.items() if value is not None}

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"])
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
        how: Literal["inner", "left", "right"] = "right",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Estimate SNP heritability with LD score regression on the HapMap3 variants.

Parameters
----------
ref_ld_chr : str, optional
    Prefix of per-chromosome reference LD score files (``@`` is the chromosome).
w_ld_chr : str, optional
    Prefix of per-chromosome regression weight LD score files.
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
how : str
    Merge type of the HapMap3 match.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    h2, intercept, ratio and related statistics (one row); also stored in ``ldsc_h2``.
"""
        from gwaslab.analysis.ldsc import _estimate_h2_by_ldsc
        from gwaslab.analysis.outputs import write_table

        if samp_prev is None and pop_prev is None:
            samp_prev, pop_prev = self._prevalences()
        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, how=how, verbose=verbose)
        self.ldsc_h2, self.ldsc_h2_results = _estimate_h2_by_ldsc(
            insumstats, ref_ld_chr=ref_ld_chr, w_ld_chr=w_ld_chr, ref_ld=ref_ld, w_ld=w_ld,
            samp_prev=samp_prev, pop_prev=pop_prev, n_blocks=n_blocks, no_intercept=no_intercept,
            intercept_h2=intercept_h2, two_step=two_step, chisq_max=chisq_max, munge=munge,
            munge_info=munge_info, munge_maf=munge_maf, log=self.log, verbose=verbose)
        if out is not None:
            write_table(self.ldsc_h2, out)
        return self.ldsc_h2

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"])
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
        how: Literal["inner", "left", "right"] = "right",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Estimate genetic correlations with other traits by cross-trait LD score regression.

Parameters
----------
other_traits : list of str
    Other traits as GSF file paths (``Sumstats`` objects are also accepted in Python).
trait_names : list of str, optional
    Names of this trait followed by the other traits; study names when omitted.
ref_ld_chr : str, optional
    Prefix of per-chromosome reference LD score files.
w_ld_chr : str, optional
    Prefix of per-chromosome regression weight LD score files.
n_blocks : int
    Number of jackknife blocks.
get_hm3 : bool
    Restrict this trait to HapMap3 variants first.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
how : str
    Merge type of the HapMap3 match.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    rg, se and P for each other trait (this run); all runs accumulate in ``ldsc_rg``.
"""
        from gwaslab.analysis.ldsc import _estimate_rg_by_ldsc
        from gwaslab.analysis.outputs import write_table
        from gwaslab.sumstats.sumstats import Sumstats, load_gsf

        others = [other if isinstance(other, Sumstats) else load_gsf(other, verbose=False)
                  for other in other_traits]
        if trait_names is None:
            trait_names = [self.meta["gwaslab"]["study_name"]] + [o.meta["gwaslab"]["study_name"] for o in others]
        prevalences = [self._prevalences()] + [o._prevalences() for o in others]
        if get_hm3:
            insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, how=how, verbose=verbose)
        else:
            insumstats = self.data
        ldsc_rg = _estimate_rg_by_ldsc(insumstats, other_traits=[o.data for o in others], trait_names=trait_names,
                                       ref_ld_chr=ref_ld_chr, w_ld_chr=w_ld_chr,
                                       samp_prev=[s for s, _ in prevalences], pop_prev=[p for _, p in prevalences],
                                       n_blocks=n_blocks, log=self.log, verbose=verbose)
        self.ldsc_rg = pd.concat([self.ldsc_rg, ldsc_rg], ignore_index=True)
        if out is not None:
            write_table(ldsc_rg, out)
        return ldsc_rg

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"])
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
        how: Literal["inner", "left", "right"] = "right",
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
    Prefix of per-chromosome regression weight LD score files.
print_all_cts : bool
    Report every coefficient of multi-annotation cell types.
n_blocks : int
    Number of jackknife blocks.
build : str, optional
    Genome build of the HapMap3 match; the sumstats build when omitted.
match_allele : bool
    Require alleles to match HapMap3.
how : str
    Merge type of the HapMap3 match.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Coefficient, standard error and P per cell type; also stored in ``ldsc_h2_cts``.
"""
        from gwaslab.analysis.ldsc import _estimate_h2_cts_by_ldsc
        from gwaslab.analysis.outputs import write_table

        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, how=how, verbose=verbose)
        self.ldsc_h2_cts = _estimate_h2_cts_by_ldsc(insumstats, ref_ld_chr=ref_ld_chr, ref_ld_chr_cts=ref_ld_chr_cts,
                                                    w_ld_chr=w_ld_chr, print_all_cts=print_all_cts,
                                                    n_blocks=n_blocks, log=self.log, verbose=verbose)
        if out is not None:
            write_table(self.ldsc_h2_cts, out)
        return self.ldsc_h2_cts

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA"])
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
        how: Literal["inner", "left", "right"] = "right",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Partition heritability by functional annotation with stratified LD score regression.

Parameters
----------
ref_ld_chr : str
    Prefix of per-chromosome annotation LD score files.
w_ld_chr : str
    Prefix of per-chromosome regression weight LD score files.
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
how : str
    Merge type of the HapMap3 match.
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
        from gwaslab.analysis.ldsc import _estimate_partitioned_h2_by_ldsc
        from gwaslab.analysis.outputs import write_table

        if samp_prev is None and pop_prev is None:
            samp_prev, pop_prev = self._prevalences()
        insumstats = self._hapmap3_rows(build=build, match_allele=match_allele, how=how, verbose=verbose)
        self.ldsc_partitioned_h2_summary, self.ldsc_partitioned_h2_results = _estimate_partitioned_h2_by_ldsc(
            insumstats, ref_ld_chr=ref_ld_chr, w_ld_chr=w_ld_chr, frqfile_chr=frqfile_chr,
            overlap_annot=overlap_annot, samp_prev=samp_prev, pop_prev=pop_prev, n_blocks=n_blocks,
            log=self.log, verbose=verbose)
        results = self.ldsc_partitioned_h2_results
        if results is None:
            results = self.ldsc_partitioned_h2_summary
        if out is not None:
            write_table(results, out)
        return results

    @op(group="analysis", input="sumstats", output="files", needs=["SNPID", "CHR", "POS", "EA", "NEA"], requires=["tool:plink"])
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
    Reference genotypes in VCF format.
bgen : str, optional
    Reference genotypes in BGEN format.
sample : str, optional
    Sample file of ``bgen``.
loci : list of str, optional
    SNPIDs of the loci; lead variants (``sig_level``, ``lead_window_kb``) when omitted.
loci_chrpos : list of str, optional
    Loci as ``CHR:POS``.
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
    The file list of loci, sumstats and LD matrices (``filelist``); empty when no locus
    was written. The list is also kept for :meth:`run_susie_rss`.
"""
        from gwaslab.analysis.ld_matrix import _to_finemapping

        chrpos = None
        if loci_chrpos is not None:
            chrpos = [tuple(int(x) for x in item.split(":")) for item in loci_chrpos]
        path, file, plink_log = _to_finemapping(
            self.data, study=self.meta["gwaslab"]["study_name"], bfile=bfile, pfile=pfile, vcf=vcf, bgen=bgen,
            sample=sample, loci=loci, loci_chrpos=chrpos, out="./" if out is None else str(out),
            plink=plink, plink2=plink2, window_kb=window_kb, sig_level=sig_level, lead_window_kb=lead_window_kb,
            threads=threads, mode=mode, exclude_hla=exclude_hla, memory=memory, overwrite=overwrite,
            extra_plink_option=extra_plink_option, log=self.log, verbose=verbose)
        self.finemapping["path"], self.finemapping["file"], self.finemapping["plink_log"] = path, file, plink_log
        return {} if path is None else {"filelist": Path(path)}

    @op(group="analysis", input="sumstats", output="files", needs=["SNPID", "CHR", "POS", "EA", "NEA"])
    def extract_ld_matrix(
        self,
        *,
        ld_map_path: str,
        ld_path: str,
        ld_fmt: Literal["npz", "txt"] = "npz",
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
ld_if_square : bool
    The stored matrix is square (otherwise triangular).
ld_if_add_T : bool
    Add the transpose to make a triangular matrix full.
ld_map_rename_dic : dict, optional
    Rename map columns to SNPID, CHR, POS, EA and NEA.
ld_map_kwargs : dict, optional
    Extra ``pandas.read_csv`` arguments for the map.
loci : list of str, optional
    SNPIDs of the loci; lead variants (``sig_level``, ``lead_window_kb``) when omitted.
window_kb : int
    Half-width of each locus (kb).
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
        from gwaslab.analysis.ld_load import _to_finemapping_using_ld

        path, file, plink_log = _to_finemapping_using_ld(
            self.data, study=self.meta["gwaslab"]["study_name"], ld_map_path=ld_map_path, ld_path=ld_path,
            ld_fmt=ld_fmt, ld_if_square=ld_if_square, ld_if_add_T=ld_if_add_T,
            ld_map_rename_dic=ld_map_rename_dic, ld_map_kwargs=ld_map_kwargs, loci=loci,
            out="./" if out is None else str(out), window_kb=window_kb, sig_level=sig_level,
            lead_window_kb=lead_window_kb, exclude_hla=exclude_hla, log=self.log, verbose=verbose)
        self.finemapping["path"], self.finemapping["file"], self.finemapping["plink_log"] = path, file, plink_log
        return {} if path is None else {"filelist": Path(path)}

    @op(group="analysis", input="sumstats", output="table", needs=["SNPID", "CHR", "POS"], requires=["tool:R:susieR"])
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
        fillldna: bool = True,
        susie_args: str = "",
        delete: bool = False,
        out_dir: Optional[Path] = None,
        r: str = "Rscript",
        timeout: Optional[float] = None,
        show_diagnostic: bool = True,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Fine-map each locus with SuSiE (``susieR::susie_rss``) and collect PIPs and credible sets.

Parameters
----------
filelist : Path, optional
    File list written by :meth:`calculate_ld_matrix` or :meth:`extract_ld_matrix`; the
    one from the last such call when omitted.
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
    Replace missing LD values with 0.
susie_args : str
    Extra R arguments appended to the ``susie_rss`` call.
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
    PIP and credible set of each variant per locus; also stored in ``pipcs``.
"""
        from gwaslab.analysis.outputs import write_table
        from gwaslab.analysis.r.susie import _run_susie_rss
        from gwaslab.common.errors import InputError

        if filelist is None:
            filelist = self.finemapping.get("path")
        if filelist is None:
            raise InputError("run_susie_rss needs filelist (or calculate_ld_matrix / extract_ld_matrix first)")
        self.pipcs = _run_susie_rss(self.data, filelist=str(filelist), r=r, mode=mode,
                                    out_dir=None if out_dir is None else str(out_dir), max_iter=max_iter,
                                    min_abs_corr=min_abs_corr, refine=refine, L=L, fillldna=fillldna, n=sample_size,
                                    delete=delete, susie_args=susie_args, timeout=timeout,
                                    show_diagnostic=show_diagnostic, log=self.log, verbose=verbose)
        self.finemapping["pipcs"] = self.pipcs
        if out is not None:
            write_table(self.pipcs, out)
        return self.pipcs

    @op(group="analysis", input="sumstats", output="table")
    def get_cs_lead(
        self,
        *,
        pipcs: Optional[Path] = None,
        out: Optional[Path] = None,
    ) -> pd.DataFrame:
        """Return the variant with the highest PIP in each credible set.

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
        from gwaslab.analysis.outputs import read_table, write_table
        from gwaslab.analysis.r.susie import _get_cs_lead

        leads = _get_cs_lead(self.pipcs if pipcs is None else read_table(pipcs))
        if out is not None:
            write_table(leads, out)
        return leads

    @op(group="analysis", input="sumstats", output="table", needs=["SNPID", "CHR", "POS"], requires=["tool:plink2"])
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
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Clump significant variants by LD with PLINK2 (per chromosome).

Parameters
----------
bfile : str, optional
    Reference genotypes in PLINK1 format (``@`` is the chromosome); give one of ``bfile``,
    ``pfile`` and ``vcf``.
pfile : str, optional
    Reference genotypes in PLINK2 format.
vcf : str, optional
    Reference genotypes in VCF format.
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
    Index variants of the clumps (sumstats rows); also stored in ``clumps["clumps"]``,
    with the PLINK clump table in ``clumps["clumps_raw"]``.
"""
        import tempfile

        from gwaslab.analysis.clumping import _clump
        from gwaslab.analysis.outputs import write_table

        with tempfile.TemporaryDirectory() as tmp:
            self.clumps["clumps"], self.clumps["clumps_raw"], self.clumps["plink_log"] = _clump(
                self.data, vcf=vcf, scaled=scaled, out=str(Path(tmp) / "clumping_plink2"), overwrite=overwrite,
                bfile=bfile, pfile=pfile, threads=threads, memory=memory, clump_p1=clump_p1, clump_p2=clump_p2,
                clump_r2=clump_r2, clump_kb=clump_kb, delete=True, log=self.log, verbose=verbose, plink2=plink2)
        if out is not None:
            write_table(self.clumps["clumps"], out)
        return self.clumps["clumps"]

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA", "BETA"], requires=["tool:plink2"])
    def calculate_prs(
        self,
        *,
        bfile: Optional[str] = None,
        pfile: Optional[str] = None,
        vcf: Optional[str] = None,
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
id_to_use : str, optional
    Variant ID column matched to the target IDs; CHR, POS and alleles when omitted.
mode : str, optional
    Extra ``--score`` modifiers (for example ``center``).
threads : int
    PLINK threads.
memory : int, optional
    PLINK memory limit (MB).
overwrite : bool
    Overwrite converted target files.
plink : str
    PLINK 1.9 executable.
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

        from gwaslab.analysis.outputs import write_table
        from gwaslab.analysis.prs import _calculate_prs

        with tempfile.TemporaryDirectory() as tmp:
            scores = _calculate_prs(self.data, bfile=bfile, pfile=pfile, vcf=vcf,
                                    study=self.meta["gwaslab"]["study_name"], out=tmp, id_to_use=id_to_use,
                                    threads=threads, memory=memory, overwrite=overwrite, mode=mode,
                                    delete=True, plink=plink, plink2=plink2, log=self.log)
        if out is not None:
            write_table(scores, out)
        return scores
