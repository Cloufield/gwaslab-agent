"""VariantAnalysisMixin: ``analysis`` ops on variant sets (proxies, ancestry, novelty, GWAS Catalog associations); part of ``AnalysisMixin``."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab_agent.common.registry import op




class VariantAnalysisMixin:
    """Variant-set ``analysis`` ops; composed into ``AnalysisMixin``."""

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS", "EA", "NEA", "BETA", "SE"],
        topic="cross_trait", cite=("smr", "imhof1961", "kuonen1999"))
    def run_smr(
        self,
        *,
        qtl_build: str,
        qtl: Optional[Path] = None,
        besd: Optional[Path] = None,
        bfile: Optional[Path] = None,
        pfile: Optional[Path] = None,
        ld: Optional[Path] = None,
        heidi: bool = True,
        cis_window_kb: int = 2000,
        p_qtl_smr: float = 5e-8,
        p_qtl_heidi: float = 0.0015654,
        ld_lower_r2: float = 0.05,
        ld_upper_r2: float = 0.9,
        heidi_min_snps: int = 3,
        heidi_max_snps: int = 20,
        max_ld_snps: int = 500,
        diff_freq: float = 0.2,
        batch_size: int = 64,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Test cis molecular QTLs against a GWAS with single-instrument SMR and HEIDI.

Parameters
----------
qtl_build : str
    Genome build shared by the QTL, GWAS and LD coordinates.
qtl : Path, optional
    Molecular QTL long table in TSV, CSV or Parquet. Provide either qtl or besd.
besd : Path, optional
    Prefix of the molecular QTL .besd, .esi and .epi fileset.
bfile : Path, optional
    PLINK BED reference prefix. Choose one LD source when running HEIDI.
pfile : Path, optional
    PLINK PGEN reference prefix. Uses biallelic hardcalls.
ld : Path, optional
    GWASLab LD bundle with signed correlations and declared allele coding.
heidi : bool
    Test heterogeneity among cis-QTL instruments. Set false to run SMR alone.
cis_window_kb : int
    Inclusive cis window on either side of each probe position in kb.
p_qtl_smr : float
    Maximum two-sided QTL P value of the lead instrument.
p_qtl_heidi : float
    QTL P-value threshold for HEIDI candidate SNPs.
ld_lower_r2 : float
    Lower r-squared bound between the lead and each HEIDI candidate.
ld_upper_r2 : float
    Upper r-squared bound for pruning HEIDI candidates.
heidi_min_snps : int
    Minimum number of SNPs required for HEIDI, including its anchor.
heidi_max_snps : int
    Maximum number of SNPs used for HEIDI, including its anchor.
max_ld_snps : int
    Maximum number of candidate SNPs considered for HEIDI LD pruning.
diff_freq : float
    Maximum absolute difference between any pair of available effect-allele frequencies.
batch_size : int
    Maximum number of PLINK variants decoded per block.
out : Path, optional
    Write the result to TSV, CSV or Parquet.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    One row per tested probe, with BETA_SMR, SE_SMR, P_SMR and the HEIDI
    P value, SNP count and status. Effect signs use the QTL effect allele.
"""
        from gwaslab_agent.analysis.smr import SmrOptions, run_smr
        from gwaslab_agent.io.table import write_table

        options = SmrOptions(heidi, cis_window_kb, p_qtl_smr, p_qtl_heidi, ld_lower_r2, ld_upper_r2,
                             heidi_min_snps, heidi_max_snps, max_ld_snps, diff_freq, batch_size)
        result = run_smr(self.data, qtl=qtl, besd=besd, qtl_build=qtl_build,
                         bfile=bfile, pfile=pfile, ld=ld, options=options,
                         species=self.species, build=self.build, log=self.log)
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="sumstats", output="table", needs=["EA", "NEA", "EAF", "BETA", "SE", "N"],
        requires=["extra:pgenlib"], topic="select", cite=("cojo", "gcta"))
    def run_cojo(
        self,
        *,
        bfile: Optional[Path] = None,
        pfile: Optional[Path] = None,
        condition_on: Optional[list[str]] = None,
        cojo_slct: bool = False,
        sig_level: float = 5e-8,
        window_kb: int = 10_000,
        collinear: float = 0.9,
        diff_freq: float = 0.2,
        batch_size: int = 256,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Run conditional association or stepwise COJO on autosomal variants.

Parameters
----------
bfile : Path, optional
    PLINK BED reference prefix. Supply exactly one of bfile and pfile.
pfile : Path, optional
    PLINK PGEN reference prefix. Biallelic hardcalls are used for LD.
condition_on : list of str, optional
    PLINK reference SNP IDs to condition on. All must pass matching and filters.
cojo_slct : bool
    Select independent signals by stepwise conditional and joint analysis.
    Supply either this switch or condition_on.
sig_level : float
    P-value threshold for entering and staying in the stepwise model.
window_kb : int
    LD is set to zero between chromosomes and at distances of this many kb or more.
collinear : float
    Maximum multiple R² between a SNP and the conditioning set.
diff_freq : float
    Exclude variants whose study and reference effect-allele frequencies differ by
    this amount or more.
batch_size : int
    Maximum number of reference variants decoded per batch.
out : Path, optional
    Write the result table as TSV, compressed TSV or Parquet.
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Conditional estimates (BETA_COND, SE_COND, P_COND) for the remaining
    variants, or joint estimates (BETA_JOINT, SE_JOINT, P_JOINT) for selected
    variants. SNPID is the reference variant ID.
"""
        from gwaslab_agent.analysis.cojo import run_cojo
        from gwaslab_agent.io.table import write_table

        result = run_cojo(self.data, bfile=bfile, pfile=pfile, condition_on=condition_on,
                          cojo_slct=cojo_slct, sig_level=sig_level, window_kb=window_kb,
                          collinear=collinear, diff_freq=diff_freq, batch_size=batch_size,
                          species=self.species, build=self.build, log=self.log)
        if out is not None:
            write_table(result, out)
        return result

    @op(group="analysis", input="sumstats", output="table", needs=["SNPID", "CHR", "POS", "EA", "NEA"], requires=["extra:allel"], topic="select")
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
    Half-width ``w`` (kb): the inclusive region ``[POS - w, POS + w]``, start clipped at 1.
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
        from gwaslab_agent.analysis.ld_proxy import _extract_ld_proxy
        from gwaslab_agent.io.table import write_table

        proxies = _extract_ld_proxy(self.data, snplist=snplist, vcf_path=str(ref_path), tabix=tabix,
                                    window_kb=window_kb, ld_threshold=ld_threshold, include_all=include_all,
                                    log=self.log)
        if out is not None:
            write_table(proxies, out)
        return proxies

    @op(group="analysis", input="sumstats", output="value", needs=["CHR", "POS", "EA", "NEA", "EAF"], topic="harmonize", cite=("nei1973",), cite_when={"hapmap3": "the built-in or downloaded 1000 Genomes HapMap3 panel (default)", "kg_phase3": "that panel on GRCh37", "kg_30x": "that panel on GRCh38"})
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
        from gwaslab_agent.analysis.infer_ancestry import _infer_ancestry
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "infer_ancestry")

        if ref_path is not None and ref_name is not None:
            raise ValueError("give ref_path or ref_name, not both")
        ancestry_af = str(ref_path) if ref_path is not None else ref_name
        ancestry = _infer_ancestry(self.data, ancestry_af=ancestry_af,
                                   build=self.build if build is None else build,
                                   log=self.log)
        self.meta["gwaslab"]["inferred_ancestry"] = ancestry
        return ancestry

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS"], requires=["network:optional"], topic="annotation", see_also="select")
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
        from gwaslab_agent.analysis.novel import _get_novel
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.schema.chromosomes import require_human
        require_human(self.species, "get_novel", efo=efo, anno=anno)

        output = _get_novel(self.data,
                            known=None if known_path is None else str(known_path),
                            efo=efo, only_novel=only_novel, if_get_lead=if_get_lead,
                            sig_level=sig_level, window_kb=window_kb, novel_window_kb=novel_window_kb,
                            group_key=group_key, use_p=use_p, anno=anno, wc_correction=wc_correction,
                            source=source, show_child_traits=show_child_traits, use_cache=use_cache,
                            cache_dir=cache_dir, size=size, sort=sort, direction=direction,
                            catalog_kwargs=catalog_query, build=self.build,
                            log=self.log)
        if out is not None:
            write_table(output, out)
        return output

    @op(group="analysis", input="sumstats", output="table", needs=["rsID"], requires=["network"], topic="annotation", cite=("gwas_catalog",))
    def get_associations(
        self,
        *,
        fetch_metadata: bool = False,
        fetch_traits: Optional[bool] = None,
        fetch_studies: Optional[bool] = None,
        fetch_variants: Optional[bool] = None,
        gcv2_columns: Optional[list[str]] = None,
        use_gcv2_format: bool = True,
        alignment_evidence: Optional[Path] = None,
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
alignment_evidence : Path, optional
    TSV with verified GRCh38 study-specific allele, strand and model information.
    Aligned effects are only produced for rows that match this evidence.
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
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.analysis.phewas import _extract_associations

        associations_full, associations_summary = _extract_associations(
            self.data, fetch_metadata=fetch_metadata, fetch_traits=fetch_traits,
            fetch_studies=fetch_studies, fetch_variants=fetch_variants, gcv2_columns=gcv2_columns,
            use_gcv2_format=use_gcv2_format, alignment_evidence=alignment_evidence,
            build=self.build, log=self.log)
        self.associations = associations_full
        if associations_summary is None:
            associations_summary = pd.DataFrame()
        if out is not None:
            write_table(associations_summary, out)
        return associations_summary
