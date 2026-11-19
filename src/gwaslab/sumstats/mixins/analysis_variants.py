"""VariantAnalysisMixin: ``analysis`` ops on variant sets (proxies, ancestry, novelty, GWAS Catalog associations); part of ``AnalysisMixin``."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Literal, Optional, Tuple, Union  # noqa: F401  (annotations are resolved for the manifest)
from pathlib import Path  # noqa: F401

import pandas as pd  # noqa: F401

from gwaslab.common.registry import op




class VariantAnalysisMixin:
    """Variant-set ``analysis`` ops; composed into ``AnalysisMixin``."""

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
        from gwaslab.io.formats.tabular import write_table

        proxies = _extract_ld_proxy(self.data, snplist=snplist, vcf_path=str(ref_path), tabix=tabix,
                                    window_kb=window_kb, ld_threshold=ld_threshold, include_all=include_all,
                                    log=self.log)
        if out is not None:
            write_table(proxies, out)
        return proxies

    @op(group="analysis", input="sumstats", output="value", needs=["CHR", "POS", "EA", "NEA", "EAF"], topic="harmonize")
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
        from gwaslab.schema.chromosomes import require_human
        require_human(self.species, "infer_ancestry")

        if ref_path is not None and ref_name is not None:
            raise ValueError("give ref_path or ref_name, not both")
        ancestry_af = str(ref_path) if ref_path is not None else ref_name
        ancestry = _infer_ancestry(self.data, ancestry_af=ancestry_af,
                                   build=self.build if build is None else build,
                                   log=self.log)
        self.meta["gwaslab"]["inferred_ancestry"] = ancestry
        return ancestry

    @op(group="analysis", input="sumstats", output="table", needs=["CHR", "POS"], topic="annotation", see_also="select")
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
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.schema.chromosomes import require_human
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

    @op(group="analysis", input="sumstats", output="table", needs=["rsID"], requires=["network"], topic="annotation")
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
        from gwaslab.io.formats.tabular import write_table
        from gwaslab.analysis.phewas import _extract_associations

        associations_full, associations_summary = _extract_associations(
            self.data, fetch_metadata=fetch_metadata, fetch_traits=fetch_traits,
            fetch_studies=fetch_studies, fetch_variants=fetch_variants, gcv2_columns=gcv2_columns,
            use_gcv2_format=use_gcv2_format, log=self.log)
        self.associations = associations_full
        if associations_summary is None:
            associations_summary = pd.DataFrame()
        if out is not None:
            write_table(associations_summary, out)
        return associations_summary
