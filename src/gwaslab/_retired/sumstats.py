import pandas as pd
import numpy as np
import copy
from typing import TYPE_CHECKING, Optional, List, Any, Union

if TYPE_CHECKING:
    from gwaslab.common.log import Log

from gwaslab.sumstats.summary import summarize
from gwaslab.sumstats.summary import lookupstatus
from gwaslab._retired.load import preformatp
from gwaslab.io.sumstats.export import _to_format
from gwaslab.common.log import Log
from gwaslab.qc.fix_sumstats import _fix_ID
from gwaslab.qc.fix_sumstats import _flip_SNPID
from gwaslab.qc.fix_sumstats import _strip_SNPID
from gwaslab.qc.fix_sumstats import _remove_dup
from gwaslab.qc.fix_sumstats import _fix_chr
from gwaslab.qc.fix_sumstats import _fix_pos
from gwaslab.qc.fix_sumstats import _fix_allele
from gwaslab._retired.fix_sumstats import _fix_chrp
from gwaslab._retired.fix_sumstats import _fix_posp
from gwaslab.qc.fix_sumstats import _parallelize_normalize_allele
from gwaslab.qc.sanity_check import _sanity_check_stats

from gwaslab.harmonize.liftover import _liftover_variant
from gwaslab.qc.fix_sumstats import _flip_allele_stats
from gwaslab.qc.fix_sumstats import _sort_coordinate
from gwaslab.qc.fix_sumstats import _sort_column
from gwaslab.qc.build import _set_build
from gwaslab.qc.fix_sumstats import _process_build
from gwaslab.harmonize.harmonize import _parallelize_check_af
from gwaslab.harmonize.harmonize import _parallelize_infer_af
from gwaslab.harmonize.harmonize import _check_ref
from gwaslab.harmonize.harmonize import _parallelize_assign_rsid
from gwaslab.harmonize.harmonize import _parallelize_infer_strand
from gwaslab.harmonize.harmonize import _parallelize_rsid_to_chrpos
from gwaslab.harmonize.harmonize import _parallele_infer_af_with_maf
from gwaslab.ops.filter import _filter_values
from gwaslab.ops.filter import _filter_out
from gwaslab.ops.filter import _filter_in
from gwaslab.ops.filter import _filter_region_in
from gwaslab.ops.filter import _filter_region_out
from gwaslab.ops.filter import _filter_indel
from gwaslab.ops.filter import _filter_palindromic
from gwaslab.ops.filter import _filter_snp
from gwaslab.ops.filter import _filter_region
from gwaslab.ops.filter import _exclude_hla
from gwaslab.ops.filter import _search_variants
from gwaslab.ops.filter import _infer_build
from gwaslab.ops.filter import _sampling
from gwaslab.ops.filter import _get_flanking
from gwaslab.ops.filter import _get_flanking_by_chrpos
from gwaslab.ops.filter import _get_flanking_by_id
from gwaslab.ops.gc import _lambda_GC
from gwaslab.ops.h2 import _get_per_snp_r2
from gwaslab.ops.signals import _get_sig
from gwaslab.ops.density import _get_signal_density2
from gwaslab.ops.signals import _anno_gene
from gwaslab.analysis.novel import _get_novel
from gwaslab.ops.signals import _check_cis
from gwaslab.ops.signals import _check_novel_set
from gwaslab.qc.fill import _fill_data
from gwaslab.reference.hapmap3 import _get_hapmap3
from gwaslab.reference.common_data import get_chr_list
from gwaslab.reference.common_data import get_number_to_chr
from gwaslab.reference.common_data import get_chr_to_number
from gwaslab.reference.common_data import get_high_ld
from gwaslab.reference.common_data import get_format_dict
from gwaslab.reference.common_data import get_formats_list
from gwaslab.common.version import _show_version
from gwaslab.common.version import gwaslab_info
from gwaslab.sumstats.meta import _init_meta
from gwaslab.sumstats.meta import _append_meta_record
from gwaslab.sumstats.meta import _update_meta
from gwaslab.analysis.clumping import _clump
from gwaslab.analysis.ld_matrix import _to_finemapping
from gwaslab.analysis.ld_load import _to_finemapping_using_ld
from gwaslab.analysis.prs import _calculate_prs
from gwaslab.viz.plots.mqq import _mqqplot
from gwaslab.viz.plots.trumpet import _plot_trumpet
from gwaslab.viz.plots.compare_af import plotdaf
from gwaslab.analysis.r.susie import _run_susie_rss
from gwaslab.analysis.r.susie import _get_cs_lead
from gwaslab.qc.sanity_check import _check_data_consistency
from gwaslab.analysis.ldsc import _estimate_h2_by_ldsc
from gwaslab.analysis.ldsc import _estimate_rg_by_ldsc
from gwaslab.analysis.ldsc import _estimate_h2_cts_by_ldsc
from gwaslab.analysis.ldsc import _estimate_partitioned_h2_by_ldsc 
from gwaslab.analysis.ld_proxy import _extract_ld_proxy
from gwaslab.ops.abf_finemapping import _abf_finemapping
from gwaslab.ops.abf_finemapping import _make_cs
from gwaslab.io.formats.pipcs import _read_pipcs
from gwaslab.ops.ess import _get_ess
from gwaslab.viz.plots.credible_sets import _plot_cs
from gwaslab.harmonize.casting import _align_with_mold
from gwaslab.harmonize.casting import _merge_mold_with_sumstats_by_chrpos
import gc
from gwaslab.viz.plots.phe_heatmap import _gwheatmap
from gwaslab.analysis.prscs import _run_prscs

#20220309
class Sumstatsp():
    def __init__(
        self,
        sumstats: Union[str, pd.DataFrame, Any],
        fmt: Optional[str] = None,
        tab_fmt: str = "tsv",
        snpid: Optional[str] = None,
        rsid: Optional[str] = None,
        chrom: Optional[str] = None,
        pos: Optional[str] = None,
        ea: Optional[str] = None,
        nea: Optional[str] = None,
        ref: Optional[str] = None,
        alt: Optional[str] = None,
        eaf: Optional[str] = None,
        neaf: Optional[str] = None,
        maf: Optional[str] = None,
        n: Optional[str] = None,
        beta: Optional[str] = None,
        se: Optional[str] = None,
        chisq: Optional[str] = None,
        z: Optional[str] = None,
        f: Optional[str] = None,
        t: Optional[str] = None,
        p: Optional[str] = None,
        q: Optional[str] = None,
        mlog10p: Optional[str] = None,
        test: Optional[str] = None,
        info: Optional[str] = None,
        OR: Optional[str] = None,
        OR_95L: Optional[str] = None,
        OR_95U: Optional[str] = None,
        beta_95L: Optional[str] = None,
        beta_95U: Optional[str] = None,
        HR: Optional[str] = None,
        HR_95L: Optional[str] = None,
        HR_95U: Optional[str] = None,
        ncase: Optional[str] = None,
        ncontrol: Optional[str] = None,
        neff: Optional[str] = None,
        i2: Optional[str] = None,
        phet: Optional[str] = None,
        dof: Optional[str] = None,
        snpr2: Optional[str] = None,
        status: Optional[str] = None,
        other: List[str] = [],
        chrom_pat: Optional[str] = None,
        snpid_pat: Optional[str] = None,
        usekeys: Optional[List[str]] = None,
        direction: Optional[str] = None,
        verbose: bool = True,
        study: str = "Study_1",
        trait: str = "Trait_1",
        build: str = "99",
        species: str = "homo sapiens",
        build_infer: bool = False,
        **readargs: Any
    ) -> None:

        # basic attributes
        self.data = pd.DataFrame()
        self.log = Log()
        self.ldsc_h2 = None
        self.ldsc_h2_results = None
        self.ldsc_rg = pd.DataFrame()
        self.ldsc_h2_cts = None
        self.ldsc_partitioned_h2_summary = None
        self.ldsc_partitioned_h2_results = None
        # meta information
        self.meta = _init_meta() 
        self.build = build
        self.meta["gwaslab"]["study_name"] =  study
        self.meta["gwaslab"]["species"] = species
        
        # initialize attributes for clumping and finmapping
        #self.to_finemapping_file_path = ""
        #self.to_finemapping_file  = pd.DataFrame()
        #self.plink_log = ""

        # path / file / plink_log
        self.finemapping = dict()

        # clumps / clumps_raw / plink_log
        self.clumps = dict()
        
        #
        self.pipcs = pd.DataFrame()

        # print gwaslab version information
        _show_version(self.log, verbose=verbose)

        #preformat the data
        self.data  = preformatp(
          sumstats=sumstats,
          fmt=fmt,
          tab_fmt = tab_fmt,
          snpid=snpid,
          rsid=rsid,
          chrom=chrom,
          pos=pos,
          ea=ea,
          nea=nea,
          ref=ref,
          alt=alt,
          eaf=eaf,
          neaf=neaf,
          maf=maf,
          n=n,
          beta=beta,
          se=se,
          chisq=chisq,
          z=z,
          f=f,
          t=t,
          p=p,
          q=q,
          mlog10p=mlog10p,
          test=test,
          info=info,
          OR=OR,
          OR_95L=OR_95L,
          OR_95U=OR_95U,
          beta_95L=beta_95L,
          beta_95U=beta_95U,
          HR=HR,
          HR_95L=HR_95L,
          HR_95U=HR_95U,
          i2=i2,
          phet=phet,
          dof=dof,
          snpr2=snpr2,
          ncase=ncase,
          ncontrol=ncontrol,
          neff=neff,
          direction=direction,
          study=study,
          build=build,
          trait=trait,
          status=status,
          other=other,
          usekeys=usekeys,
          chrom_pat=chrom_pat,
          snpid_pat=snpid_pat,
          verbose=verbose,
          readargs=readargs,
          log=self.log)

        gc.collect()
    
    def fix_chr(self, **kwargs: Any) -> 'Sumstatsp':
        """Standardize chromosome notation and handle special chromosome cases (X, Y, MT).
        
        This method normalizes chromosome labels to a consistent format, extracts chromosome
        numbers from various formats (e.g., "chr1", "1", "chrX"), maps special chromosomes
        (X, Y, mitochondrial) to standardized numeric identifiers, and optionally removes
        invalid chromosome values.
        
Parameters
----------
chrom : str, default "CHR"
    Column name for chromosome.
status : str, default "STATUS"
    Column name for status.
add_prefix : str, optional, default ""
    Prefix to prepend to chromosome labels (e.g., "chr").
remove : bool, default False
    If True, remove records with invalid or unrecognized chromosome labels.
verbose : bool, default True
    If True, print progress or diagnostic messages.
Returns
-------
        Sumstatsp
            Returns self for method chaining.
"""
        from gwaslab.common.kwargs import remove_overlapping_kwargs
        kwargs = remove_overlapping_kwargs(kwargs, {"log"})
        self.data = _fix_chrp(self, log=self.log, **kwargs)
        return self
    
    def fix_pos(self, **kwargs: Any) -> 'Sumstatsp':
        """Standardize and validate genomic base-pair positions.
        
        This method checks that reported genomic positions fall within valid chromosomal bounds
        and optionally removes invalid entries. It handles string-formatted positions with
        thousands separators, converts positions to Int64 type, and filters out positions
        outside the specified range.
        
Parameters
----------
pos : str, default "POS"
    Column name for position.
status : str, default "STATUS"
    Column name for status.
remove : bool, default False
    If True, remove records with invalid or out-of-range positions.
verbose : bool, default True
    If True, print progress or diagnostic messages.
lower_limit : int, optional
    Minimum acceptable genomic position. Default is 0.
upper_limit : int, optional
    Maximum acceptable genomic position.
limit : int, default 250000000
    Default upper limit applied when `upper_limit` is not provided.
Returns
-------
        Sumstatsp
            Returns self for method chaining.
"""
        from gwaslab.common.kwargs import remove_overlapping_kwargs
        kwargs = remove_overlapping_kwargs(kwargs, {"log"})
        self.data = _fix_posp(self, log=self.log, **kwargs)
        return self   