import copy
import gc
import time
import warnings
from gwaslab.common.registry import op
from typing import TYPE_CHECKING, Optional, Union, Dict, Any, List, Tuple, Callable
from pathlib import Path
import numpy as np
import pandas as pd
from gwaslab.sumstats.doc_helpers import add_doc, suppress_display

if TYPE_CHECKING:
    from gwaslab.common.log import Log

# ----- Version / Metadata / Logging -----
from gwaslab.common.log import Log
from gwaslab.sumstats.summary import lookupstatus, summarize
from gwaslab.common.version import _show_version, gwaslab_info
from gwaslab.sumstats.meta import (
    _append_meta_record,
    _check_sumstats_qc_status,
    _init_meta,
    _set_harmonization_status,
    _set_qc_status,
    _update_step_status,
    _update_qc_step,
    _update_harmonize_step,
    _validate_meta,
)
from gwaslab.sumstats.meta import _update_meta
from gwaslab.qc.build import _set_build
from gwaslab.qc.pipeline import _run_qc_core
# ----- QC: Fix Sumstats -----
from gwaslab.qc.fix_sumstats import (
    _fix_allele,
    _fix_chr,
    _fix_ID,
    _fix_pos,
    _flip_allele_stats,
    _flip_SNPID,
    _parallelize_normalize_allele,
    _remove_dup,
    _sort_column,
    _sort_coordinate,
    _strip_SNPID,
    _process_build
)
from gwaslab.harmonize.liftover import _liftover_variant
from gwaslab.qc.sanity_check import (
    _sanity_check_stats,
    _check_data_consistency,
)
# ----- Harmonization -----
from gwaslab.harmonize.harmonize import (
    _check_ref,
    _parallelize_check_af,
    _parallelize_infer_af,
    _parallelize_infer_strand,
    _parallelize_assign_rsid,
    _prepare_rsid_overwrite,
    _parallelize_rsid_to_chrpos,
    _parallele_infer_af_with_maf,
)

from gwaslab.harmonize.casting import (
    _align_with_mold,
    _merge_mold_with_sumstats_by_chrpos,
)

# ----- Utility: Filtering -----
from gwaslab.ops.filter import (
    _filter_in,
    _filter_out,
    _filter_region_in,
    _filter_region_out,
    _filter_values,
    _infer_build,
    _sampling,
    _exclude_hla,
    _filter_indel,
    _filter_palindromic,
    _filter_region,
    _filter_snp,
    _get_flanking,
    _get_flanking_by_chrpos,
    _get_flanking_by_id,
    _get_region_start_and_end,
    _search_variants,
)

# ----- Utility: Calculation -----
from gwaslab.ops.gc import _lambda_GC
from gwaslab.ops.h2 import _get_per_snp_r2
from gwaslab.ops.ess import _get_ess
from gwaslab.ops.density import (
    _get_signal_density2,
)
from gwaslab.ops.signals import (
    _anno_gene,
    _get_sig,
    _get_top,
    _check_cis,
    _check_novel_set,
)
from gwaslab.analysis.novel import _get_novel
from gwaslab.qc.fill import _fill_data
from gwaslab.harmonize.run_plan import (
    detect_compute_profile,
    plan_harmonize_reference_steps,
)
from gwaslab.analysis.phewas import _extract_associations
from gwaslab.schema.chromosomes import Chromosomes
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper

# ----- Utility: LDSC / PRS / LD -----
from gwaslab.analysis.ld_matrix import _to_finemapping
from gwaslab.analysis.prs import _calculate_prs
from gwaslab.analysis.infer_ancestry import _infer_ancestry
from gwaslab.analysis.ld_proxy import _extract_ld_proxy
from gwaslab.analysis.ldsc import (
    _estimate_h2_by_ldsc,
    _estimate_h2_cts_by_ldsc,
    _estimate_partitioned_h2_by_ldsc,
    _estimate_rg_by_ldsc,
)
from gwaslab.analysis.clumping import _clump
from gwaslab.analysis.magma import _run_magma
from gwaslab.analysis.prscs import _run_prscs
from gwaslab.analysis.scdrs import _run_scdrs
from gwaslab.analysis.r.susie import _get_cs_lead, _run_susie_rss
from gwaslab.analysis.r.susie2 import _run_susie_rss as _run_susie_rss2

# ----- Utility: Fine-mapping ABF -----
from gwaslab.ops.abf_finemapping import _abf_finemapping, _make_cs

# ----- Base Data (Reference Panels / Common Data) -----
from gwaslab.reference.common_data import (
    get_format_dict,
    get_formats_list,
    get_high_ld,
)
from gwaslab.schema.chromosomes import (
    get_chr_list,
    get_chr_to_number,
    get_number_to_chr,
)
from gwaslab.ops.hapmap3 import _get_hapmap3
from gwaslab.common.paths import _path

# ----- Visualization -----
from gwaslab.viz.plots.density import _process_density
from gwaslab.viz.plots.qq import _plot_qq
from gwaslab.viz.plots.regional import _plot_regional
from gwaslab.viz.components.params import VizParamsManager, load_viz_config
from typing import Literal
from gwaslab.sumstats.viz_support import save_if_missing, style_params, viz_op_doc
from gwaslab.viz.components.panel import Panel

# ----- Downstream Analysis -----
from gwaslab.sumstats.results import DownstreamResultManager

# ----- IO: Reading / Writing -----
from gwaslab.analysis.ld_load import _to_finemapping_using_ld
from gwaslab.io.sumstats.load import _preformat
from gwaslab.io.sumstats.pipcs import _read_pipcs
from gwaslab.io.sumstats.export import _to_format
from gwaslab.analysis.validate_ssf import validate_ssf_output
from gwaslab.io.sumstats.pickle import _offload, _reload, dump_pickle
from gwaslab.io.sumstats.gsf import write_gsf
from gwaslab.io.sumstats.gsf import read_gsf
from gwaslab.common.kwargs import remove_overlapping_kwargs
from gwaslab.ops.ld import _get_ld_matrix_from_vcf
from gwaslab.common.input_type import _get_id_column
from gwaslab.harmonize.assign_rsid import _assign_rsid
from gwaslab.harmonize.infer_af import _infer_strand_with_annotation
from gwaslab.harmonize.assign_rsid import _annotate_sumstats
from gwaslab.harmonize.check_af import _check_af_with_annotation, _infer_af_with_annotation, _infer_af_with_maf_annotation
from datetime import datetime

# ----- Internal Helper Functions -----

#20220309
class Sumstats():
    
    @add_doc(_preformat)
    def __init__(self,
             sumstats: Optional[Union[str, pd.DataFrame]] = None,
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
             other: Optional[List[str]] = None,
             exclude: Optional[List[str]] = None,
             include: Optional[List[str]] = None,
             chrom_pat: Optional[str] = None,
             snpid_pat: Optional[str] = None,
             direction: Optional[str] = None,
             verbose: bool = True,
             study: str = "Study_1",
             trait: str = "Trait_1",
             build: str = "99",
             species: str = "homo sapiens",
             readargs: Optional[Dict[str, Any]] = None,
             **kwreadargs: Any) -> None:
        
        self.log = Log()
        # Store reference to Sumstats object in log for shape tracking
        self.log._sumstats_obj = self
        # Store verbose as attribute for use in other methods
        self.verbose = verbose
        # print gwaslab version information
        _show_version(self.log, verbose=verbose)

        # basic attributes
        self.data = pd.DataFrame()
        
        
        # Track shape for logging optimization (skip logging if shape unchanged)
        self._last_shape = None
        
        #preformat the data
        self.data  = _preformat(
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
          exclude=exclude,
          include=include,
          chrom_pat=chrom_pat,
          snpid_pat=snpid_pat,
          verbose=verbose,
          log=self.log, 
          readargs=readargs,
          **kwreadargs)

        # meta information
        self.meta = _init_meta() 
        self.meta["gwaslab"]["study_name"] = study
        self.meta["gwaslab"]["species"] = species

        # set build (using setter to ensure consistency)
        self.build = build
        self.viz_params = VizParamsManager()
        load_viz_config(self.viz_params)

        self.id = id(self)
        self.tmp_path = _path(pid=self.id, log = self.log, verbose=False)
        
        # Initialize downstream analysis result manager
        self.downstream = DownstreamResultManager()
        
        # Initialize Chromosomes instance based on species
        self.chromosomes = Chromosomes(species=species)
        
        # Initialize ChromosomeMapper instance
        # Build is already set above via the setter, so use the processed build value
        self.mapper = ChromosomeMapper(
            species=species,
            build=self._build,
            log=self.log,
            verbose=verbose
        )
        
        # Auto-detect and build sumstats layer if data is available
        self._update_mapper_from_data()
        
        # initialize attributes for clumping and finmapping
        #self.to_finemapping_file_path = ""
        #self.to_finemapping_file  = pd.DataFrame()
        #self.plink_log = ""

        # path / file / plink_log        
    
    @property
    def build(self) -> str:
        if self._build in ("Unknown", "99"):
            self.log.warning(
                "Build is unknown. Run .infer_build() or .set_build() explicitly.",
                verbose=True,
            )
        return self._build

    @build.setter
    def build(self, value: Union[str, int]) -> None:
        from gwaslab.qc.build import _sync_build
        _sync_build(
            self,
            value,
            update_status=False,
            source="setter",
            log=self.log,
            verbose=False,
        )
    
    def _update_mapper_from_data(self, chrom_col: str = "CHR"):
        """Auto-detect chromosome format from data and rebuild sumstats layer in mapper.
        
        This method should be called whenever the chromosome column is modified
        (e.g., after fix_chr, after loading new data, etc.).
        
Parameters
----------
chrom_col : str, default "CHR"
    Column name for chromosome data in self.data.
"""
        if not hasattr(self, 'data') or self.data.empty:
            return
        
        if not hasattr(self, 'mapper'):
            return
        
        if chrom_col not in self.data.columns:
            return
        
        try:
            # Detect format and build sumstats layer
            self.mapper.detect_sumstats_format(self.data[chrom_col])
        except Exception as e:
            if self.verbose:
                self.log.warning(f"Could not auto-detect chromosome format: {e}")
    
    # ============================================================================
    # Downstream Analysis Result Properties (backward compatibility)
    # ============================================================================
    
    @property
    def ldsc_h2(self) -> Optional[pd.DataFrame]:
        """LDSC heritability summary DataFrame (backward compatibility).
"""
        return self.downstream.ldsc_h2
    
    @ldsc_h2.setter
    def ldsc_h2(self, value: Optional[pd.DataFrame]) -> None:
        """Set LDSC heritability summary DataFrame (backward compatibility).
"""
        self.downstream.ldsc_h2 = value
    
    @property
    def ldsc_h2_results(self) -> Optional[Any]:
        """Detailed LDSC heritability results (backward compatibility).
"""
        return self.downstream.ldsc_h2_results
    
    @ldsc_h2_results.setter
    def ldsc_h2_results(self, value: Optional[Any]) -> None:
        """Set detailed LDSC heritability results (backward compatibility).
"""
        self.downstream.ldsc_h2_results = value
    
    @property
    def ldsc_rg(self) -> pd.DataFrame:
        """LDSC genetic correlation results (backward compatibility).
"""
        return self.downstream.ldsc_rg
    
    @ldsc_rg.setter
    def ldsc_rg(self, value: pd.DataFrame) -> None:
        """Set LDSC genetic correlation results (backward compatibility).
"""
        self.downstream.ldsc_rg = value
    
    @property
    def ldsc_h2_cts(self) -> Optional[Any]:
        """LDSC cell-type-specific heritability results (backward compatibility).
"""
        return self.downstream.ldsc_h2_cts
    
    @ldsc_h2_cts.setter
    def ldsc_h2_cts(self, value: Optional[Any]) -> None:
        """Set LDSC cell-type-specific heritability results (backward compatibility).
"""
        self.downstream.ldsc_h2_cts = value
    
    @property
    def ldsc_partitioned_h2_summary(self) -> Optional[Any]:
        """LDSC partitioned heritability summary (backward compatibility).
"""
        return self.downstream.ldsc_partitioned_h2_summary
    
    @ldsc_partitioned_h2_summary.setter
    def ldsc_partitioned_h2_summary(self, value: Optional[Any]) -> None:
        """Set LDSC partitioned heritability summary (backward compatibility).
"""
        self.downstream.ldsc_partitioned_h2_summary = value
    
    @property
    def ldsc_partitioned_h2_results(self) -> Optional[Any]:
        """Detailed LDSC partitioned heritability results (backward compatibility).
"""
        return self.downstream.ldsc_partitioned_h2_results
    
    @ldsc_partitioned_h2_results.setter
    def ldsc_partitioned_h2_results(self, value: Optional[Any]) -> None:
        """Set detailed LDSC partitioned heritability results (backward compatibility).
"""
        self.downstream.ldsc_partitioned_h2_results = value
    
    @property
    def finemapping(self) -> Dict[str, Any]:
        """Finemapping results dictionary (backward compatibility).
"""
        return self.downstream.finemapping
    
    @finemapping.setter
    def finemapping(self, value: Dict[str, Any]) -> None:
        """Set finemapping results dictionary (backward compatibility).
"""
        self.downstream.finemapping = value
    
    @property
    def clumps(self) -> Dict[str, Any]:
        """Clumping results dictionary (backward compatibility).
"""
        return self.downstream.clumps
    
    @clumps.setter
    def clumps(self, value: Dict[str, Any]) -> None:
        """Set clumping results dictionary (backward compatibility).
"""
        self.downstream.clumps = value
    
    @property
    def pipcs(self) -> pd.DataFrame:
        """PIPCS results (backward compatibility).
"""
        return self.downstream.pipcs
    
    @pipcs.setter
    def pipcs(self, value: pd.DataFrame) -> None:
        """Set PIPCS results (backward compatibility).
"""
        self.downstream.pipcs = value

    def _apply_viz_params(self, func: Callable[..., Any], kwargs: Dict[str, Any], key: Optional[str] = None, mode: Optional[str] = None) -> Dict[str, Any]:
        plot_key = key or func.__name__
        user_keys = set(kwargs.keys()) | set(self.viz_params.get(plot_key, mode).keys())
        params = self.viz_params.merge(plot_key, kwargs, mode=mode)
        return self.viz_params.filter(
            func,
            params,
            key=plot_key,
            mode=mode,
            log=self.log,
            verbose=kwargs.get("verbose", True),
            user_keys=user_keys,
        )

    def _fill_build(self, params: Dict[str, Any], build: Optional[str] = None) -> Dict[str, Any]:
        """Prefer call-time build= over viz-params, then object build.

        self.build is read only when neither the named argument nor params
        provide a value, so plot_mqq(build="19") does not warn when the
        object build is still unknown.
        """
        if build is not None:
            params["build"] = build
        elif params.get("build") is None:
            params["build"] = self.build
        return params

    def __getitem__(self, index: Any) -> Any:
        return self.data[index]
        
    def __setitem__(self, index: Any, value: Any) -> None:
        self.data[index] = value

    def __len__(self) -> int:
        return len(self.data)
        
    def __getattr__(self, name: str) -> Any:
        # Use object.__getattribute__ to access self.data directly without triggering __getattr__ again
        # This prevents infinite recursion during pickle loading when self.data might not be initialized yet
        try:
            data = object.__getattribute__(self, 'data')
            return getattr(data, name)
        except AttributeError:
            raise AttributeError(f"'{type(self).__name__}' object has no attribute '{name}'")
    
    def __deepcopy__(self, memo: Dict[int, Any]) -> 'Sumstats':
        """Custom deepcopy implementation to properly copy Sumstats objects.
"""
        cls = self.__class__
        result = cls.__new__(cls)
        memo[id(self)] = result
        for k, v in self.__dict__.items():
            setattr(result, k, copy.deepcopy(v, memo))
        return result
    
    def copy(self) -> 'Sumstats':
        """Return a deep copy of the Sumstats object.
"""
        return copy.deepcopy(self)
#### healper #################################################################################
    @add_doc(_update_meta)
    def update_meta(self, verbose: bool = True, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs, {"log", "verbose", "object"})
        self.meta = _update_meta(self.meta, self.data, log=self.log, verbose=verbose, **kwargs)
    
    @add_doc(summarize)
    def summary(self) -> Any:
        return summarize(self)
    
    @op(group="qc", input="sumstats", output="table")
    @add_doc(lookupstatus)
    def lookup_status(self, status: str = "STATUS") -> Any:
        return lookupstatus(self.data[status])
    
    @op(group="qc", input="sumstats", output="sumstats")
    @add_doc(_set_build)
    def set_build(self, build: Union[str, int], verbose: bool = True) -> None:
        self.data, processed_build = _set_build(self, build=build, log=self.log,verbose=verbose)
        # Update self.build to ensure consistency (setter will also update meta)
        self.build = processed_build
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_infer_build)
    @add_doc(_infer_build)
    def infer_build(self, verbose: bool = True, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs,{"log","verbose"})
        # _infer_build now handles updating self.build and self.meta internally
        self.data = _infer_build(self,log=self.log,verbose=verbose,**kwargs)

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"], params_from=_liftover_variant)
    @add_doc(_liftover_variant)
    def liftover(self, to_build: Optional[str] = None, from_build: Optional[str] = None, chain_path: Optional[str] = None, **kwargs: Any) -> None:
        if from_build is None:
            from_build = self.build
        kwargs = remove_overlapping_kwargs(kwargs, {"from_build", "to_build", "chain_path", "log"})
        self.data = _liftover_variant(self, from_build=from_build, to_build=to_build, chain_path=chain_path, log=self.log, **kwargs)


# QC ######################################################################################
    #clean the sumstats with one line
    @op(group="qc", input="sumstats", output="sumstats")
    def basic_check(self,
                    remove=False,
                    remove_dup=False,
                    threads=1,
                    fix_id_kwargs={},
                    remove_dup_kwargs={},
                    fix_chr_kwargs={},
                    fix_pos_kwargs={},
                    fix_allele_kwargs={},
                    sanity_check_stats_kwargs={},
                    consistency_check_kwargs={},
                    normalize=True,
                    normalize_allele_kwargs={},
                    verbose=True):
        """All-in-one function for Sumstats quality control (QC), which is a wrapper of separate functions including:
        `fix_id` for SNPID and rsID check, `fix_chr` for chromosome notation (CHR) check,
        `fix_pos` for basepair position (POS) check, `fix_allele` for allele notation (EA and NEA) check,
        `check_sanity` for statistics sanity check and datatype check (BETA, SE, P and so forth),
        `check_data_consistency` for checking if convitable data are consistent (e.g., if the calculated BETA/SE is close to the original Z),
        `normalize_allele` for indel normalization, `remove_dup` for removal of multi-allelic variants, indels, and duplicated variants,
        `sort_coordinate` for sorting the genomic coordinates, and `sort_column` for sorting the order of columns in the dataframe.

        For a detailed description of all checks performed, see the documentation in docs/QC&Filtering.md.

Parameters
----------
remove : bool, default False
    Whether to remove bad quality variants detected in _fix_chr, _fix_pos, and _fix_allele.
remove_dup : bool, default False
    Whether to remove duplicated or multi-allelic variants using remove_dup.
threads : int, default 1
    Number of threads to use for parallel processing.
fix_id_kwargs : dict, default {}
    Keyword arguments passed to `fix_id`.
remove_dup_kwargs : dict, default {}
    Keyword arguments passed to `remove_dup`.
fix_chr_kwargs : dict, default {}
    Keyword arguments passed to `fix_chr`.
fix_pos_kwargs : dict, default {}
    Keyword arguments passed to `fix_pos`.
fix_allele_kwargs : dict, default {}
    Keyword arguments passed to `fix_allele`.
sanity_check_stats_kwargs : dict, default {}
    Keyword arguments passed to `check_sanity`.
consistency_check_kwargs : dict, default {}
    Keyword arguments passed to `check_data_consistency`.
normalize : bool, default True
    Whether to perform indel normalization.
normalize_allele_kwargs : dict, default {}
    Keyword arguments passed to `normalize_allele`.
verbose : bool, default True
    Whether to print progress information.
Returns
-------
Sumstats
    ``self`` after QC.

Examples
--------
>>> mysumstats = gl.Sumstats("sumstats.txt.gz", fmt="plink2")
>>> mysumstats.basic_check()
"""
        saved_kwargs = {**locals()}
        qc_report = _run_qc_core(
            self,
            remove=remove,
            remove_dup=remove_dup,
            normalize=normalize,
            threads=threads,
            include_consistency=True,
            verbose=verbose,
            fix_id_kwargs=fix_id_kwargs,
            fix_chr_kwargs=fix_chr_kwargs,
            fix_pos_kwargs=fix_pos_kwargs,
            fix_allele_kwargs=fix_allele_kwargs,
            sanity_check_stats_kwargs=sanity_check_stats_kwargs,
            consistency_check_kwargs=consistency_check_kwargs,
            normalize_allele_kwargs=normalize_allele_kwargs,
            remove_dup_kwargs=remove_dup_kwargs,
        )
        _set_qc_status(self, saved_kwargs, qc_report=qc_report)
        self.update_meta(verbose=verbose)
        return self
        
    
    @op(group="harmonize", input="sumstats", output="sumstats")
    def harmonize(self,
              basic_check=True,
              ref_seq=None,
              ref_rsid_tsv=None,
              ref_rsid_vcf=None,
              ref_infer=None,
              ref_alt_freq=None,
              ref_maf_threshold = 0.4,
              maf_threshold=0.40,
              threads=1,
              extract_threads=None,
              remove=False,
              check_ref_kwargs={},
              remove_dup_kwargs={},
              assign_rsid_kwargs={},
              infer_strand_kwargs={},
              flip_allele_stats_kwargs={},
              liftover_kwargs={},
              fix_id_kwargs={},
              fix_chr_kwargs={},
              fix_pos_kwargs={},
              fix_allele_kwargs={},
              sanity_check_stats_kwargs={},
              normalize_allele_kwargs={},
              verbose=True,
              sweep_mode=False,
              ):
        """Standard pipeline for harmonizing sumstats including:
        1. Basic check and standardization using fix_id, fix_chr, fix_pos, fix_allele, check_sanity, normalize_allele, sort_coordinate, and sort_column.
        2. Reference-based annotation and flipping using check_ref, flip_allele_stats, infer_strand, and assign_rsid.
        3. Optional duplicate removal with removedup and final sorting via sort_coordinate and sort_column.
        For infer_strand, and assign_rsid, check_ref with ref_seq is required.

Parameters
----------
basic_check : bool, default True
    Whether to run basic QC pipeline (``fix_id``, ``fix_chr``, ``fix_pos``, etc.).
ref_seq : str, optional
    Full path to reference sequence file in FASTA format for allele flipping.
ref_rsid_tsv : str, optional
    Full path to rsID TSV reference file.
ref_rsid_vcf : str, optional
    Full path to rsID VCF/BCF reference file.
ref_infer : str, optional
    Full path to reference VCF/BCF file for strand inference.
ref_alt_freq : str, optional
    Allele frequency field name in VCF/BCF INFO for strand inference.
ref_maf_threshold : float, default 0.4
    MAF threshold (reference VCF/BCF) for strand inference.
maf_threshold : float, default 0.4
    MAF threshold (sumstats) for strand inference.
threads : int, default 1
    Number of threads for parallel processing.
extract_threads : int, optional
    Worker count for VCF/BCF lookup extraction during ``infer_strand2`` and
    ``assign_rsid2`` sweep mode. Defaults to 1 inside extract (memory-safe).
remove : bool, default False
    Whether to remove bad variants during QC.
check_ref_kwargs : dict, default {}
    Arguments passed to ``check_ref``.
remove_dup_kwargs : dict, default {}
    Arguments passed to ``remove_dup``.
assign_rsid_kwargs : dict, default {}
    Arguments passed to ``assign_rsid``.
infer_strand_kwargs : dict, default {}
    Arguments passed to ``infer_strand``.
flip_allele_stats_kwargs : dict, default {}
    Arguments passed to ``flip_allele_stats``.
liftover_kwargs : dict, default {}
    Reserved for liftover integration; not applied in the current harmonize pipeline.
fix_id_kwargs : dict, default {}
    Arguments passed to ``fix_id``.
fix_chr_kwargs : dict, default {}
    Arguments passed to ``fix_chr``.
fix_pos_kwargs : dict, default {}
    Arguments passed to ``fix_pos``.
fix_allele_kwargs : dict, default {}
    Arguments passed to ``fix_allele``.
sanity_check_stats_kwargs : dict, default {}
    Arguments passed to ``check_sanity``.
normalize_allele_kwargs : dict, default {}
    Arguments passed to ``normalize_allele``.
verbose : bool, default True
    Whether to print progress information.
sweep_mode : bool, default False
    If False, use lookup (per-variant) mode. If True, use sweep mode (fast for large datasets).
Returns
-------
Sumstats
    The Sumstats object (``self``).

Examples
--------
>>> mysumstats.harmonize(ref_seq=gl.get_path("fasta38"), ref_infer=gl.get_path("1kg_eur_vcf"))
"""
        saved_kwargs = {**locals()}
        # prepare status helpers

        if basic_check is True:
            qc_report = _run_qc_core(
                self,
                remove=remove,
                remove_dup=False,
                normalize=True,
                threads=threads,
                include_consistency=True,
                verbose=verbose,
                fix_id_kwargs=fix_id_kwargs,
                fix_chr_kwargs=fix_chr_kwargs,
                fix_pos_kwargs=fix_pos_kwargs,
                fix_allele_kwargs=fix_allele_kwargs,
                sanity_check_stats_kwargs=sanity_check_stats_kwargs,
                consistency_check_kwargs={},
                normalize_allele_kwargs=normalize_allele_kwargs,
                remove_dup_kwargs=remove_dup_kwargs,
            )
            _set_qc_status(self, saved_kwargs, qc_report=qc_report)
            gc.collect()
        
        #####################################################
        # Reference harmonization run plan (before heavy I/O)
        if ref_seq is not None or ref_infer is not None or ref_rsid_tsv is not None or ref_rsid_vcf is not None:
            cpu_tier = (
                assign_rsid_kwargs.get("cpu_tier")
                or infer_strand_kwargs.get("cpu_tier")
                or check_ref_kwargs.get("cpu_tier")
            )
            storage_profile = (
                assign_rsid_kwargs.get("storage_profile")
                or infer_strand_kwargs.get("storage_profile")
                or check_ref_kwargs.get("storage_profile")
            )
            n_rows = len(self.data)
            chrom_col = "CHR"
            n_chr = int(self.data[chrom_col].nunique()) if chrom_col in self.data.columns else 22

            self.log.log_compute_profile(
                detect_compute_profile(cpu_tier=cpu_tier), verbose=verbose
            )
            _plan_extract = extract_threads
            if _plan_extract is None:
                _plan_extract = infer_strand_kwargs.get("extract_threads") or assign_rsid_kwargs.get("extract_threads")
            _target_infer = n_rows if (sweep_mode and ref_infer is not None) else max(1, n_rows // 10)
            ref_plan = plan_harmonize_reference_steps(
                ref_seq=ref_seq,
                ref_infer=ref_infer,
                ref_rsid_vcf=ref_rsid_vcf,
                ref_rsid_tsv=ref_rsid_tsv,
                sweep_mode=sweep_mode,
                threads=threads,
                extract_threads=_plan_extract,
                sumstats_rows=n_rows,
                target_infer=_target_infer,
                target_rsid=n_rows,
                variants_check_ref=n_rows,
                chroms_in_sumstats=n_chr,
                cpu_tier=cpu_tier,
                storage_profile=storage_profile,
            )
            self.log.log_run_plan(ref_plan, verbose=verbose)
            check_ref_kwargs.setdefault("log_run_plan", False)
            infer_strand_kwargs.setdefault("log_run_plan", False)
            assign_rsid_kwargs.setdefault("log_run_plan", False)

        if extract_threads is not None:
            infer_strand_kwargs.setdefault("extract_threads", extract_threads)
            assign_rsid_kwargs.setdefault("extract_threads", extract_threads)

        #####################################################
        #part 2 : annotating and flipping
        if ref_seq is not None:
            check_ref_kwargs = remove_overlapping_kwargs(check_ref_kwargs,{"log", "ref_seq"})
            self.data = _check_ref(self,ref_seq,log=self.log,**check_ref_kwargs)
            # Metadata and harmonization status are already set by _check_ref
            flip_allele_stats_kwargs = remove_overlapping_kwargs(flip_allele_stats_kwargs,{"log","verbose"})
            self.data = _flip_allele_stats(self,log=self.log,verbose=verbose,**flip_allele_stats_kwargs)
            # Harmonization status is already set by _flip_allele_stats
            
            gc.collect()
            
        if ref_infer is not None: 
            _inf_extract = infer_strand_kwargs.get("extract_threads", extract_threads)
            infer_strand_kwargs = remove_overlapping_kwargs(infer_strand_kwargs,{"log","verbose","ref_infer","ref_alt_freq","maf_threshold","ref_maf_threshold","threads","extract_threads","path","assign_cols","log_run_plan","cpu_tier","storage_profile"})
            if sweep_mode:
                self.data = _infer_strand_with_annotation(self, 
                                                        path = ref_infer, 
                                                        assign_cols = ref_alt_freq, 
                                                        threads=threads,
                                                        extract_threads=_inf_extract,
                                                        maf_threshold=maf_threshold,
                                                        ref_maf_threshold=ref_maf_threshold,
                                                        log=self.log,
                                                        verbose=verbose,
                                                        **infer_strand_kwargs)
            else:
                self.data= _parallelize_infer_strand(self,ref_infer = ref_infer,ref_alt_freq=ref_alt_freq,
                                                maf_threshold=maf_threshold, ref_maf_threshold=ref_maf_threshold,
                                                  threads=threads,log=self.log,verbose=verbose,**infer_strand_kwargs)

            # Metadata and harmonization status are already set by _parallelize_infer_strand or _infer_strand_with_annotation
            
            flip_allele_stats_kwargs = remove_overlapping_kwargs(flip_allele_stats_kwargs,{"log","verbose"})
            self.data =_flip_allele_stats(self,log=self.log,verbose=verbose,**flip_allele_stats_kwargs)
            # Harmonization status is already set by _flip_allele_stats
            
            gc.collect()
            
        if (ref_seq is not None or ref_infer is not None) and (ref_rsid_tsv is not None or ref_rsid_vcf is not None):

            self.data = _fix_ID(self, log=self.log, verbose=verbose, **{"fixid":True, "fixsep":True, "overwrite":True})

            gc.collect()
        
        #####################################################
        
        if ref_rsid_tsv is not None or ref_rsid_vcf is not None:
            assign_rsid_step_kwargs = {**assign_rsid_kwargs, "overwrite": "empty"}
            self.data = _prepare_rsid_overwrite(
                self.data,
                overwrite=assign_rsid_kwargs.get("overwrite", "empty"),
                log=self.log,
                verbose=verbose,
            )
        
        if ref_rsid_tsv is not None:
            assign_rsid_step_kwargs = remove_overlapping_kwargs(assign_rsid_step_kwargs,{"ref_mode","path","threads","extract_threads","log","verbose","log_run_plan","cpu_tier","storage_profile"})
            self.data = _parallelize_assign_rsid(self,path=ref_rsid_tsv,ref_mode="tsv",
                                                 threads=threads,log=self.log,verbose=verbose,**assign_rsid_step_kwargs)

            # Metadata and harmonization status are already set by _parallelize_assign_rsid
            gc.collect()

        if ref_rsid_vcf is not None:
            _rsid_extract = assign_rsid_step_kwargs.get("extract_threads", extract_threads)
            assign_rsid_step_kwargs = remove_overlapping_kwargs(assign_rsid_step_kwargs,{"ref_mode","path","threads","extract_threads","log","verbose","log_run_plan","cpu_tier","storage_profile"})

            if sweep_mode:
                self.data = _assign_rsid(self, path = ref_rsid_vcf, threads=threads, extract_threads=_rsid_extract, log=self.log,verbose=verbose,**assign_rsid_step_kwargs)
            else:
                self.data = _parallelize_assign_rsid(self,path=ref_rsid_vcf,ref_mode="vcf",
                                                     threads=threads,log=self.log,verbose=verbose,**assign_rsid_step_kwargs)   

            # Metadata and harmonization status are already set by _assign_rsid or _parallelize_assign_rsid
            gc.collect()
        
        ######################################################    
        if remove is True:
            remove_dup_kwargs = remove_overlapping_kwargs(remove_dup_kwargs,{"log","verbose"})
            self.data = _remove_dup(self,log=self.log,verbose=verbose,**remove_dup_kwargs)
        ################################################ 
        
        self.data = _sort_coordinate(self,log=self.log,verbose=verbose)
        
        self.data = _sort_column(self,log=self.log,verbose=verbose)
        gc.collect()
        # is_sorted is already set by _sort_column, just set is_harmonised
        self.meta["is_harmonised"] = True

        _set_harmonization_status(self, saved_kwargs)
        return self
    
    @op(group="harmonize", input="sumstats", output="sumstats")
    def align_with_template(self, template, **kwargs):
        """Align summary statistics to a template mold by CHR/POS.

        Merges ``template`` with ``self``, aligns columns to the mold schema,
        and flips allele statistics when orientations disagree.

        Parameters
        ----------
        template : Sumstats or pandas.DataFrame
            Reference mold with target column layout and allele orientation.

        Returns
        -------
        None
            Updates ``self.data`` in place.
        """
        ## merge
        molded_sumstats, sumstats1 = _merge_mold_with_sumstats_by_chrpos(mold=template, 
                                            sumstats_or_dataframe=self,
                                            log=self.log,
                                            suffixes=("_MOLD",""),
                                            return_not_matched_mold = True)
        ## align
        aligned_data = _align_with_mold(molded_sumstats)
        # Assign aligned data back to self.data
        self.data = aligned_data

        ## flip
        self.data =_flip_allele_stats(self, log=self.log)
    
    @add_doc(_check_sumstats_qc_status)
    def check_sumstats_qc_status(self) -> Any:
        return _check_sumstats_qc_status(self)

    @add_doc(_validate_meta)
    def validate_meta(self) -> Dict[str, Any]:
        return _validate_meta(self)

    ############################################################################################################
    #customizable API to build your own QC pipeline
    @op(group="qc", input="sumstats", output="sumstats", params_from=_fix_ID)
    @add_doc(_fix_ID)
    def fix_id(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _fix_ID(self,log=self.log,**kwargs)
        return self
    @op(group="qc", input="sumstats", output="sumstats", produces=["SNPID"], params_from=_flip_SNPID)
    @add_doc(_flip_SNPID)
    def flip_snpid(self, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _flip_SNPID(self,log=self.log,**kwargs)
    @op(group="qc", input="sumstats", output="sumstats", produces=["SNPID"], params_from=_strip_SNPID)
    @add_doc(_strip_SNPID)
    def strip_snpid(self, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _strip_SNPID(self,log=self.log,**kwargs)
    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR"], produces=["CHR"], params_from=_fix_chr)
    @add_doc(_fix_chr)
    def fix_chr(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _fix_chr(self,log=self.log,**kwargs)
        # Auto-detect and rebuild mapper after chromosome column is modified
        self._update_mapper_from_data()
        return self
    @op(group="qc", input="sumstats", output="sumstats", produces=["POS"], params_from=_fix_pos)
    @add_doc(_fix_pos)
    def fix_pos(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _fix_pos(self,log=self.log,**kwargs)
        return self
    @op(group="qc", input="sumstats", output="sumstats", produces=["EA", "NEA"], params_from=_fix_allele)
    @add_doc(_fix_allele)
    def fix_allele(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _fix_allele(self,log=self.log,**kwargs)
        return self
    @op(group="qc", input="sumstats", output="sumstats", params_from=_remove_dup)
    @add_doc(_remove_dup)
    def remove_dup(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _remove_dup(self,log=self.log,**kwargs)
        return self
    @op(group="qc", input="sumstats", output="sumstats", params_from=_sanity_check_stats)
    @add_doc(_sanity_check_stats)
    def check_sanity(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _sanity_check_stats(self,log=self.log,**kwargs)
        return self
    @op(group="qc", input="sumstats", output="sumstats", params_from=_check_data_consistency)
    @add_doc(_check_data_consistency)
    def check_data_consistency(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        _check_data_consistency(self,log=self.log,**kwargs)
        return self
    def check_id(self, **kwargs: Any) -> None:
        """Validate variant identifiers (not yet implemented)."""
        pass
    @op(group="harmonize", input="sumstats", output="sumstats", params_from=_check_ref)
    @add_doc(_check_ref)
    def check_ref(self, ref_seq: Any, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log","ref_seq"})
        self.data = _check_ref(self,ref_seq,log=self.log,**kwargs)
        # Harmonization status is already set by _check_ref
        return self
    @op(group="harmonize", input="sumstats", output="sumstats", params_from=_parallelize_infer_strand)
    @add_doc(_parallelize_infer_strand)
    def infer_strand(self, ref_infer: Any, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log","ref_infer"})
        self.data = _parallelize_infer_strand(self,ref_infer=ref_infer,log=self.log,**kwargs)
        # Harmonization status is already set by _parallelize_infer_strand
        return self
    
    @op(group="qc", input="sumstats", output="sumstats", params_from=_flip_allele_stats)
    @add_doc(_flip_allele_stats)
    def flip_allele_stats(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _flip_allele_stats(self,log=self.log,**kwargs)
        # Harmonization status is already set by _flip_allele_stats
        return self
    @op(group="qc", input="sumstats", output="sumstats", produces=["EA", "NEA"], params_from=_parallelize_normalize_allele)
    @add_doc(_parallelize_normalize_allele)
    def normalize_allele(self, **kwargs: Any) -> 'Sumstats':
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _parallelize_normalize_allele(self,log=self.log,**kwargs)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", params_from=_annotate_sumstats)
    @add_doc(_annotate_sumstats)
    def annotate_sumstats(self, **kwargs: Any) -> None:
        self.data = _annotate_sumstats(self,**kwargs)
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["rsID"], params_from=_assign_rsid)
    @add_doc(_assign_rsid)
    def assign_rsid2(self,**kwargs):
        self.data = _assign_rsid(self,**kwargs)
        # Harmonization status is already set by _assign_rsid
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", params_from=_infer_strand_with_annotation)
    @add_doc(_infer_strand_with_annotation)
    def infer_strand2(self,**kwargs):
        self.data = _infer_strand_with_annotation(self,**kwargs)

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["rsID"], params_from=_parallelize_assign_rsid)
    @add_doc(_parallelize_assign_rsid)
    def assign_rsid(self,
                    ref_rsid_tsv=None,
                    ref_rsid_vcf=None,
                    **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"ref_mode","path","log"})
        if ref_rsid_tsv is not None or ref_rsid_vcf is not None:
            overwrite = kwargs.get("overwrite", "empty")
            self.data = _prepare_rsid_overwrite(
                self.data,
                overwrite=overwrite,
                log=self.log,
                verbose=kwargs.get("verbose", True),
            )
            kwargs = {**kwargs, "overwrite": "empty"}
        if ref_rsid_tsv is not None:
            self.data = _parallelize_assign_rsid(self,path=ref_rsid_tsv,ref_mode="tsv",log=self.log,**kwargs)
            # Metadata and harmonization status are already set by _parallelize_assign_rsid
        if ref_rsid_vcf is not None:
            self.data = _parallelize_assign_rsid(self,path=ref_rsid_vcf,ref_mode="vcf",log=self.log,**kwargs)   
            # Metadata and harmonization status are already set by _parallelize_assign_rsid
        return self
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"], params_from=_parallelize_rsid_to_chrpos)
    @add_doc(_parallelize_rsid_to_chrpos)
    def rsid_to_chrpos(self,**kwargs):
        warnings.warn(
            "Sumstats.rsid_to_chrpos is deprecated since 4.2.3. Use Sumstats.rsid_to_chrpos2 instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _parallelize_rsid_to_chrpos(self,log=self.log,**kwargs)
        return self
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"], params_from=_parallelize_rsid_to_chrpos)
    @add_doc(_parallelize_rsid_to_chrpos)
    def rsid_to_chrpos2(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _parallelize_rsid_to_chrpos(self,log=self.log,**kwargs)
        return self

    ############################################################################################################
    @op(group="qc", input="sumstats", output="sumstats", params_from=_sort_coordinate)
    @add_doc(_sort_coordinate)
    def sort_coordinate(self,**sort_kwargs):
        sort_kwargs = remove_overlapping_kwargs(sort_kwargs,{"log"})
        self.data = _sort_coordinate(self,log=self.log,**sort_kwargs)
        # is_sorted is already set by _sort_coordinate
        return self

    @op(group="qc", input="sumstats", output="sumstats", params_from=_sort_column)
    @add_doc(_sort_column)
    def sort_column(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _sort_column(self,log=self.log,**kwargs)
        return self
    
    ############################################################################################################
    @op(group="qc", input="sumstats", output="sumstats", params_from=_fill_data)
    @add_doc(_fill_data)
    def fill_data(self, verbose: bool = True, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs,{"log","verbose"})
        self.data = _fill_data(self, verbose=verbose, log=self.log, **kwargs)
        self.data = _sort_column(self, verbose=verbose, log=self.log)

# utilities ############################################################################################################
    # filter series ######################################################################
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_region)
    @add_doc(_filter_region)
    def filter_region(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_region(new_Sumstats_object, **kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_region(self, **kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_get_flanking)
    @add_doc(_get_flanking)
    def filter_flanking(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _get_flanking(new_Sumstats_object, **kwargs)
            return new_Sumstats_object
        else:
            self.data = _get_flanking(self, **kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_get_flanking_by_chrpos)
    @add_doc(_get_flanking_by_chrpos)
    def filter_flanking_by_chrpos(self, chrpos: Tuple[int, int], inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _get_flanking_by_chrpos(new_Sumstats_object, chrpos, **kwargs)
            return new_Sumstats_object
        else:
            self.data = _get_flanking_by_chrpos(self, chrpos,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_get_flanking_by_id)
    @add_doc(_get_flanking_by_id)
    def filter_flanking_by_id(self, snpid: str, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _get_flanking_by_id(new_Sumstats_object, snpid, **kwargs)
            return new_Sumstats_object
        else:
            self.data = _get_flanking_by_id(self, snpid, **kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_values)
    @add_doc(_filter_values)
    def filter_value(self, expr: str, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log","expr"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            _filter_values(new_Sumstats_object,expr,log=new_Sumstats_object.log, **kwargs)
            return new_Sumstats_object
        else:
            _filter_values(self, expr,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_out)
    @add_doc(_filter_out)
    def filter_out(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            _filter_out(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            _filter_out(self,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_in)
    @add_doc(_filter_in)
    def filter_in(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            _filter_in(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            _filter_in(self,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_region_in)
    @add_doc(_filter_region_in)
    def filter_region_in(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_region_in(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_region_in(self,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_region_out)
    @add_doc(_filter_region_out)
    def filter_region_out(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_region_out(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_region_out(self,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_palindromic)
    @add_doc(_filter_palindromic)
    def filter_palindromic(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_palindromic(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_palindromic(self,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_snp)
    @add_doc(_filter_snp)
    def filter_snp(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_snp(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_snp(self,log=self.log,**kwargs)
            return None
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_filter_indel)
    @add_doc(_filter_indel)
    def filter_indel(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _filter_indel(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            self.data = _filter_indel(self,log=self.log,**kwargs)
            return None
    
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_exclude_hla)
    @add_doc(_exclude_hla)
    def exclude_hla(self, inplace: bool = False, **kwargs: Any) -> Optional['Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _exclude_hla(new_Sumstats_object,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
        else:
            self.data = _exclude_hla(self,log=self.log,**kwargs)
            return None

    @op(group="ops", input="sumstats", output="sumstats", params_from=_search_variants)
    @add_doc(_search_variants)
    def search(self, inplace=False, **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if inplace is False:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _search_variants(new_Sumstats_object,
                                                        log=new_Sumstats_object.log,
                                                        **kwargs)
            return new_Sumstats_object
        else:
            self.data = _search_variants(self,log=self.log,**kwargs)
    
    @op(group="analysis", input="sumstats", output="table", params_from=_extract_ld_proxy)
    @add_doc(_extract_ld_proxy)
    def get_proxy(self,snplist, **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","snplist"})
        proxy_variants = _extract_ld_proxy(common_sumstats = self,
                                                            snplist=snplist,
                                                            log=self.log,
                                                            **kwargs)
        return proxy_variants
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_sampling)
    @add_doc(_sampling)
    def random_variants(self,inplace=False,n=1,p=None,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","n","p"})
        if inplace is True:
            self.data = _sampling(self,n=n,p=p,log=self.log,**kwargs)
        else:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _sampling(new_Sumstats_object,n=n,p=p,log=new_Sumstats_object.log,**kwargs)
            return new_Sumstats_object
    
    @op(group="ops", input="sumstats", output="sumstats", params_from=_get_hapmap3)
    @add_doc(_get_hapmap3)
    def filter_hapmap3(self, inplace=False, **kwargs ):
        kwargs = remove_overlapping_kwargs(kwargs,{"build","log"})
        if inplace is True:
            self.data = _get_hapmap3(self, build=self.build,log=self.log, **kwargs)
        else:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = _get_hapmap3(new_Sumstats_object, build=self.build,log=self.log, **kwargs)
            return new_Sumstats_object
    
    @add_doc(_get_region_start_and_end)
    def get_region_start_and_end(self,**kwargs):
        return _get_region_start_and_end(**kwargs)

    ######################################################################
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["DAF"], params_from=_parallelize_check_af)
    @add_doc(_parallelize_check_af)
    def check_af(self,ref_infer,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","ref_infer"})
        self.data = _parallelize_check_af(self,ref_infer=ref_infer,log=self.log,**kwargs)
        # Metadata is already set by _parallelize_check_af
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["DAF"], params_from=_check_af_with_annotation)
    @add_doc(_check_af_with_annotation)
    def check_af2(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _check_af_with_annotation(self,**kwargs)
        # Metadata is already set by _check_af_with_annotation
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["EAF"], params_from=_parallelize_infer_af)
    @add_doc(_parallelize_infer_af)
    def infer_af(self,ref_infer,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","ref_infer"})
        self.data = _parallelize_infer_af(self,ref_infer=ref_infer,log=self.log,**kwargs)
        # Metadata is already set by _parallelize_infer_af
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["EAF"], params_from=_infer_af_with_annotation)
    @add_doc(_infer_af_with_annotation)
    def infer_af2(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _infer_af_with_annotation(self,**kwargs)
        # Metadata is already set by _infer_af_with_annotation
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["EAF"], params_from=_parallele_infer_af_with_maf)
    @add_doc(_parallele_infer_af_with_maf)
    def infer_eaf_from_maf(self,ref_infer,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","ref_infer"})
        self.data = _parallele_infer_af_with_maf(self,ref_infer=ref_infer,log=self.log,**kwargs)
        # Metadata is already set by _parallele_infer_af_with_maf
    
    @op(group="harmonize", input="sumstats", output="sumstats", produces=["EAF"], params_from=_infer_af_with_maf_annotation)
    @add_doc(_infer_af_with_maf_annotation)
    def infer_eaf_from_maf2(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        self.data = _infer_af_with_maf_annotation(self,**kwargs)
        # Metadata is already set by _infer_af_with_maf_annotation    
    
    @op(group="viz", input="sumstats", output="figure", needs=["EAF"])
    @viz_op_doc("plot_daf", replaced={"threshold": "daf_threshold"})
    @suppress_display
    def plot_daf(
        self,
        *,
        daf_threshold: float = 0.16,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Compare effect allele frequencies with reference allele frequencies (DAF plot).

Parameters
----------
daf_threshold : float
    Absolute allele-frequency difference above which a variant is marked as an outlier.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    EAF against RAF scatter and the allele-frequency distributions.
"""
        from gwaslab.viz.plots.compare_af import plotdaf

        params = style_params("viz.plot_daf", style_overrides, {"threshold": daf_threshold, "verbose": verbose},
                              renamed={"threshold": "daf_threshold"}, out=out)
        fig = plotdaf(self.data, log=self.log, **self._apply_viz_params(plotdaf, params, key="plot_daf"))
        save_if_missing(fig, out)
        return fig

    @op(group="analysis", input="sumstats", output="value", params_from=_infer_ancestry)
    @add_doc(_infer_ancestry)
    def infer_ancestry(self, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs,{"build","log"})
        self.meta["gwaslab"]["inferred_ancestry"] = _infer_ancestry(self,
                                                                    build=self.build, 
                                                                    log=self.log,
                                                                    **kwargs)
        return self.meta["gwaslab"]["inferred_ancestry"]

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_gwheatmap", replaced={"cis_windowsizekb": "cis_window_kb"})
    @suppress_display
    def plot_gwheatmap(
        self,
        *,
        cis_window_kb: int = 100,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Genome-wide heatmap of association positions against target-gene positions.

Parameters
----------
cis_window_kb : int
    Window around the target gene, in kb, within which an association counts as cis.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The heatmap; Manhattan-style keywords go to ``mqq_kwargs`` in ``style_overrides``.
"""
        from gwaslab.viz.plots.phe_heatmap import _gwheatmap

        params = style_params("viz.plot_gwheatmap", style_overrides,
                              {"cis_windowsizekb": cis_window_kb, "verbose": verbose},
                              renamed={"cis_windowsizekb": "cis_window_kb"}, out=out)
        fig = _gwheatmap(self.data, log=self.log,
                         **self._apply_viz_params(_gwheatmap, params, key="plot_gwheatmap"))
        save_if_missing(fig, out)
        return fig

    def _mqq_figure(
        self,
        op_name: str,
        key: str,
        mode: str,
        style_overrides: Optional[Dict[str, Any]],
        values: Dict[str, Any],
        out: Optional[Path],
        renamed: Optional[Dict[str, str]] = None,
        registry_mode: Optional[str] = None,
    ) -> "Figure":
        """Shared body of the Manhattan/QQ/regional/density ops (one ``_mqqplot`` call)."""
        from gwaslab.viz.plots.mqq import _mqqplot

        params = style_params(op_name, style_overrides, {**values, "mode": mode}, renamed=renamed, out=out)
        params = self._fill_build(self._apply_viz_params(_mqqplot, params, key=key, mode=registry_mode),
                                  values.get("build"))
        params["mode"] = mode
        qc_performed = self.meta.get("gwaslab", {}).get("basic_check", {}).get("performed", False)
        fig = _mqqplot(self.data, log=self.log, qc_performed=bool(qc_performed), **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_mqq", replaced={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"})
    @suppress_display
    def plot_mqq(
        self,
        *,
        mode: Literal["mqq", "qqm", "m", "qq", "r", "b"] = "mqq",
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Combined Manhattan and QQ plot.

Parameters
----------
mode : {"mqq", "qqm", "m", "qq", "r", "b"}
    Layout: Manhattan + QQ (``mqq``, ``qqm``), Manhattan (``m``), QQ (``qq``), regional
    (``r``) or SNP density (``b``). Prefer ``plot_manhattan``, ``plot_qq``, ``plot_region``
    and ``plot_snp_density`` for single layouts.
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Genome-wide significance threshold on the P scale.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
window_kb : int
    Window, in kb, used to define independent lead variants for annotation.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The plot.
"""
        values = {"build": build, "sig_level": sig_level, "anno": anno, "highlight": highlight,
                  "highlight_windowkb": highlight_window_kb, "windowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_mqq", "plot_mqq", mode, style_overrides, values, out,
                                renamed={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"},
                                registry_mode=mode)

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_manhattan", replaced={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"}, fixed=("mode",))
    @suppress_display
    def plot_manhattan(
        self,
        *,
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Genome-wide Manhattan plot.

Parameters
----------
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Genome-wide significance threshold on the P scale.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
window_kb : int
    Window, in kb, used to define independent lead variants for annotation.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The Manhattan plot.
"""
        values = {"build": build, "sig_level": sig_level, "anno": anno, "highlight": highlight,
                  "highlight_windowkb": highlight_window_kb, "windowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_manhattan", "plot_manhattan", "m", style_overrides, values, out,
                                renamed={"windowsizekb": "window_kb", "highlight_windowkb": "highlight_window_kb"})

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_snp_density", "b", replaced={"bwindowsizekb": "window_kb"}, fixed=("mode",))
    @suppress_display
    def plot_snp_density(
        self,
        *,
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        window_kb: int = 100,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Brisbane plot: density of significant variants along the genome.

Parameters
----------
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Significance threshold on the P scale for the variants that are counted.
window_kb : int
    Window, in kb, around each variant in which significant variants are counted.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The density plot.
"""
        values = {"build": build, "sig_level": sig_level, "bwindowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_snp_density", "plot_snp_density", "b", style_overrides, values, out,
                                renamed={"bwindowsizekb": "window_kb"}, registry_mode="b")

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_qq", "qq", fixed=("mode",))
    @suppress_display
    def plot_qq(
        self,
        *,
        stratified: bool = False,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Quantile-quantile plot of the association P values.

Parameters
----------
stratified : bool
    Draw one curve per minor-allele-frequency bin (needs ``EAF``).
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The QQ plot.
"""
        values = {"stratified": stratified, "verbose": verbose}
        return self._mqq_figure("viz.plot_qq", "plot_qq", "qq", style_overrides, values, out,
                                registry_mode="qq")

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_region", "r", replaced={"windowsizekb": "window_kb"}, fixed=("mode",))
    @suppress_display
    def plot_region(
        self,
        *,
        region: str,
        build: Optional[str] = None,
        vcf_path: Optional[Path] = None,
        sig_level: float = 5e-8,
        anno: Optional[str] = None,
        window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Regional association plot with optional LD, recombination and gene tracks.

Parameters
----------
region : str
    Genomic region, ``CHR:START-END`` (also ``CHR:POS:FLANK`` or ``VARIANT_ID:FLANK``).
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
vcf_path : Path, optional
    Reference-panel VCF used to colour variants by LD with the lead variant.
sig_level : float
    Genome-wide significance threshold on the P scale.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
window_kb : int
    Window, in kb, used to define independent lead variants for annotation.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The regional plot.
"""
        values = {"region": region, "build": build, "vcf_path": None if vcf_path is None else str(vcf_path),
                  "sig_level": sig_level, "anno": anno, "windowsizekb": window_kb, "verbose": verbose}
        return self._mqq_figure("viz.plot_region", "plot_region", "r", style_overrides, values, out,
                                renamed={"windowsizekb": "window_kb"}, registry_mode="r")

    @op(group="viz", input="sumstats", output="figure", needs=["BETA", "EAF"])
    @viz_op_doc("plot_trumpet", replaced={"highlight_windowkb": "highlight_window_kb"})
    @suppress_display
    def plot_trumpet(
        self,
        *,
        mode: Literal["q", "b"] = "q",
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        ncase: Optional[int] = None,
        ncontrol: Optional[int] = None,
        prevalence: Optional[float] = None,
        anno: Optional[str] = None,
        highlight: Optional[List[str]] = None,
        highlight_window_kb: int = 500,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Trumpet plot: effect size against allele frequency with power curves.

Parameters
----------
mode : {"q", "b"}
    Quantitative (``q``) or binary (``b``) trait.
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Significance threshold on the P scale for plotted variants and power curves.
ncase : int, optional
    Number of cases (binary traits).
ncontrol : int, optional
    Number of controls (binary traits).
prevalence : float, optional
    Disease prevalence (binary traits); estimated from ``ncase`` and ``ncontrol`` if not
    given.
anno : str, optional
    Label variants: a column name for the label text, or ``GENENAME`` for the nearest
    gene.
highlight : list of str, optional
    Variant IDs whose loci are highlighted.
highlight_window_kb : int
    Window around each highlighted variant, in kb.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The trumpet plot.
"""
        from gwaslab.viz.plots.trumpet import _plot_trumpet

        values = {"mode": mode, "build": build, "sig_level": sig_level, "ncase": ncase, "ncontrol": ncontrol,
                  "prevalence": prevalence, "anno": anno, "highlight": highlight,
                  "highlight_windowkb": highlight_window_kb, "verbose": verbose}
        params = style_params("viz.plot_trumpet", style_overrides, values,
                              renamed={"highlight_windowkb": "highlight_window_kb"}, out=out)
        params = self._fill_build(self._apply_viz_params(_plot_trumpet, params, key="plot_trumpet", mode=mode), build)
        fig = _plot_trumpet(self.data, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS"])
    @viz_op_doc("plot_phenogram", replaced={"windowsizekb": "window_kb", "anno_sig_level": "sig_level"})
    @suppress_display
    def plot_phenogram(
        self,
        *,
        build: Optional[str] = None,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        anno: Optional[str] = None,
        cytoband_path: Optional[Path] = None,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Karyotype-style phenogram of lead variants on cytobands.

Parameters
----------
build : str, optional
    Genome build (``19`` or ``38``); defaults to the build in meta.
sig_level : float
    Significance threshold on the P scale for lead variants.
window_kb : int
    Window, in kb, used to define independent lead variants.
anno : str, optional
    Label lead variants: a column name for the label text, or ``GENENAME`` for the
    nearest gene.
cytoband_path : Path, optional
    Cytoband table; defaults to the bundled table for ``build``.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The phenogram.
"""
        from gwaslab.viz.plots.phenogram import _plot_phenogram

        values = {"build": build, "anno_sig_level": sig_level, "windowsizekb": window_kb, "anno": anno,
                  "cytoband_path": None if cytoband_path is None else str(cytoband_path), "verbose": verbose}
        params = style_params("viz.plot_phenogram", style_overrides, values,
                              renamed={"windowsizekb": "window_kb", "anno_sig_level": "sig_level"}, out=out)
        params = self._fill_build(self._apply_viz_params(_plot_phenogram, params, key="plot_phenogram"), build)
        fig = _plot_phenogram(self.data, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure", needs=["CHR", "POS", "EA", "NEA"])
    @viz_op_doc("plot_ld_block")
    @suppress_display
    def plot_ld_block(
        self,
        *,
        region: str,
        vcf_path: Path,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """LD heatmap (rotated triangle) of the variants in a region.

Parameters
----------
region : str
    Genomic region, ``CHR:START-END``.
vcf_path : Path
    Reference-panel VCF from which LD is computed.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The LD block plot.
"""
        from gwaslab.qc.normalize_args import _normalize_region
        from gwaslab.viz.plots.ld_block import plot_ld_block as _plot_ld_block

        region_tuple = _normalize_region(region, log=self.log, verbose=False)
        values = {"region": region_tuple, "vcf_path": str(vcf_path), "verbose": verbose}
        params = style_params("viz.plot_ld_block", style_overrides, values, out=out)
        params = self._apply_viz_params(_plot_ld_block, params, key="plot_ld_block")
        params["sumstats"] = self.data
        fig = _plot_ld_block(log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    def Panel(self, panel_type: str, **kwargs: Any) -> Panel:
        """Create a Panel object with this Sumstats object's data.
        
        Works like the Panel class constructor, but automatically passes self.data
        to the sumstats parameter for panel types that require it (e.g., "region", "ld_block").
        
Parameters
----------
panel_type : str
    Type of panel ("track", "arc", "ld_block", "region")
    **kwargs
    Panel-specific parameters
Returns
-------
        Panel
            Panel object that can be used with plot_panels
        
Examples
--------
        >>> mysumstats = gl.Sumstats("data.txt.gz")
        >>> panel1 = mysumstats.Panel("region", region=(1, 1000000, 2000000), vcf_path="ld.vcf.gz")
        >>> panel2 = mysumstats.Panel("track", track_path="genes.gtf", region=(1, 1000000, 2000000))
        >>> gl.plot_panels([panel1, panel2])
"""
        # Automatically pass self.data to sumstats for panel types that need it
        if panel_type in ["region", "ld_block"]:
            kwargs["insumstats"] = self.data
        return Panel(panel_type, **kwargs)

    @op(group="viz", input="sumstats", output="figure", needs=["BETA", "SE"])
    @viz_op_doc("plot_effect")
    @suppress_display
    def plot_effect(
        self,
        *,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Forest-style plot of variant effect sizes, with optional EAF and SNPR2 panels.

Parameters
----------
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The effect-size plot.
"""
        from gwaslab.viz.plots.effect import _plot_effect

        params = style_params("viz.plot_effect", style_overrides, {"verbose": verbose}, out=out)
        fig = _plot_effect(self.data, log=self.log, **self._apply_viz_params(_plot_effect, params, key="plot_effect"))
        save_if_missing(fig, out)
        return fig

    @op(group="ops", input="sumstats", output="table", params_from=_get_sig)
    @add_doc(_get_sig)
    def get_lead(self, gls: bool = False, build: Optional[str] = None, **kwargs: Any) -> Union[pd.DataFrame, 'Sumstats']:
        kwargs = remove_overlapping_kwargs(kwargs,{"log","build"})
        output = _get_sig(self,
                        log=self.log,
                        build=build if build is not None else self.build,
                        **kwargs)
        
        # return sumstats object    
        if gls == True:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = output
            gc.collect()
            return new_Sumstats_object
        return output
    
    @op(group="ops", input="sumstats", output="table", params_from=_get_top)
    @add_doc(_get_top)
    def get_top(self, gls=False, build=None, **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","build"})
        output = _get_top(self,
                        log=self.log,
                        build=build if build is not None else self.build,
                        **kwargs)
        if gls == True:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = output
            gc.collect()
            return new_Sumstats_object
        return output
    
    @op(group="viz", input="sumstats", output="files")
    def report(
        self,
        *,
        out: Path,
        basic_check_kwargs: Optional[Dict[str, Any]] = None,
        harmonize_kwargs: Optional[Dict[str, Any]] = None,
        get_lead_kwargs: Optional[Dict[str, Any]] = None,
        mqq_plot_kwargs: Optional[Dict[str, Any]] = None,
        regional_plot_kwargs: Optional[Dict[str, Any]] = None,
        output_kwargs: Optional[Dict[str, Any]] = None,
        report_title: str = "GWAS Quality Control Report",
        verbose: bool = True,
    ) -> Dict[str, Path]:
        """Run basic QC, lead extraction and plots, and write an HTML (or PDF) QC report.

Parameters
----------
out : Path
    Report file (``.html``, or ``.pdf`` when ``weasyprint`` is installed). Plots go to
    ``<stem>_plots/`` next to it.
basic_check_kwargs : dict, optional
    Keyword arguments for ``basic_check``.
harmonize_kwargs : dict, optional
    Keyword arguments for ``harmonize``; harmonization runs only when given.
get_lead_kwargs : dict, optional
    Keyword arguments for ``get_lead``.
mqq_plot_kwargs : dict, optional
    Keyword arguments for ``plot_mqq``; keys that are not op parameters go to its
    ``style_overrides``.
regional_plot_kwargs : dict, optional
    Keyword arguments for ``plot_region`` (one plot per lead variant); keys that are not
    op parameters go to its ``style_overrides``.
output_kwargs : dict, optional
    Keyword arguments for ``to_format`` (must include ``path``); the sumstats are written
    only when given.
report_title : str
    Title of the report.
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    ``report`` (the written report), ``plots`` (plot directory) and, when written,
    ``regional_plot_errors`` and ``sumstats``.
"""
        from gwaslab.sumstats.report import generate_qc_report

        return generate_qc_report(
            self,
            output_path=out,
            basic_check_kwargs=basic_check_kwargs,
            harmonize_kwargs=harmonize_kwargs,
            get_lead_kwargs=get_lead_kwargs,
            mqq_plot_kwargs=mqq_plot_kwargs,
            regional_plot_kwargs=regional_plot_kwargs,
            output_kwargs=output_kwargs,
            report_title=report_title,
            verbose=verbose,
        )

    @op(group="ops", input="sumstats", output="sumstats", produces=["DENSITY"])
    @add_doc(_get_signal_density2)
    def get_density(self, sig_list=None, windowsizekb=100, **kwargs):
        self.data = _get_signal_density2(
            self,
            bwindowsizekb=windowsizekb,
            sig_sumstats=sig_list if isinstance(sig_list, pd.DataFrame) else None,
            log=self.log
        )

    @op(group="analysis", input="sumstats", output="table", params_from=_get_novel)
    @add_doc(_get_novel)
    def get_novel(self, **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","build"})
        output = _get_novel(self,
                           build=self.build,
                           log=self.log,
                           **kwargs)
        return output
    
    @op(group="analysis", input="sumstats", output="table", requires=["network"], params_from=_extract_associations)
    @add_doc(_extract_associations)
    def get_associations(self, **kwargs):
        associations_full,associations_summary  = _extract_associations(self,**kwargs)
        self.associations = associations_full
        return associations_summary
    
    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_associations")
    @suppress_display
    def plot_associations(
        self,
        *,
        associations: Path,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Heatmap of GWAS Catalog associations of the lead variants across traits.

Parameters
----------
associations : Path
    Tab-separated association table (GCV2 columns) written from ``get_associations``.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The association heatmap.
"""
        from gwaslab.viz.plots.associations import _plot_associations

        table = pd.read_csv(associations, sep="\t")
        params = style_params("viz.plot_associations", style_overrides, {"verbose": verbose}, out=out)
        fig = _plot_associations(table, log=self.log,
                                 **self._apply_viz_params(_plot_associations, params, key="plot_associations"))
        save_if_missing(fig, out)
        return fig

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_sankey")
    @suppress_display
    def plot_sankey(
        self,
        *,
        columns: List[str],
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Sankey diagram of variant flows across ordered categorical stages.

Parameters
----------
columns : list of str
    Ordered stages: presets ``MAF``, ``P``, ``BETA``, ``STATUS`` or categorical column
    names.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The Sankey diagram.
"""
        from gwaslab.viz.plots.sankey import plot_sankey as _plot_sankey

        params = style_params("viz.plot_sankey", style_overrides, {"columns": list(columns), "verbose": verbose},
                              out=out)
        params = self._apply_viz_params(_plot_sankey, params, key="plot_sankey")
        params["columns"] = list(columns)
        fig = _plot_sankey(self.data, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

    @op(group="ops", input="sumstats", output="table", params_from=_check_cis)
    def check_cis(self, gls=False, **kwargs):
        """Test whether lead variants fall within known cis-regulatory windows.

        Parameters
        ----------
        gls : bool, default False
            If True, return a new Sumstats object with annotated results.

        Returns
        -------
        pandas.DataFrame or Sumstats
            Cis-window test results, or a Sumstats wrapper when ``gls=True``.
        """
        output = _check_cis(self,
                           log=self.log,
                           **kwargs)
        
        # return sumstats object   
        if gls == True:
            new_Sumstats_object = copy.deepcopy(self)
            new_Sumstats_object.data = output
            gc.collect()
            return new_Sumstats_object
        return output
    
    @op(group="ops", input="sumstats", output="table", params_from=_check_novel_set)
    def check_novel_set(self, **kwargs):
        """Compare variant sets against a reference catalog of known associations.

        Returns
        -------
        pandas.DataFrame
            Overlap summary between sumstats variants and the reference set.
        """
        output = _check_novel_set(self,
                           log=self.log,
                           **kwargs)
        # return sumstats object    
        return output

    @op(group="ops", input="sumstats", output="table", params_from=_check_novel_set)
    def check_cs_overlap(self, **kwargs):
        """Compare credible-set variants against a reference known-association set.

        Uses ``self.pipcs`` as the variant source.

        Returns
        -------
        pandas.DataFrame
            Overlap summary for credible-set SNPs.
        """
        output = _check_novel_set(self.pipcs,
                           log=self.log,
                           **kwargs)
        # return sumstats object    
        return output

    @op(group="ops", input="sumstats", output="table", params_from=_anno_gene)
    def anno_gene(self, **kwargs):
        """Annotate variants with nearest gene names from Ensembl or a custom GTF.

        Returns
        -------
        pandas.DataFrame
            Input table with gene annotation columns added.
        """
        output = _anno_gene(self,
                           log=self.log,
                           **kwargs)
        return output
    
    @op(group="ops", input="sumstats", output="sumstats", produces=["SNPR2", "F"], params_from=_get_per_snp_r2)
    @add_doc(_get_per_snp_r2)
    def get_per_snp_r2(self,**kwargs):
        self.data = _get_per_snp_r2(self, beta="BETA", af="EAF", n="N", log=self.log, **kwargs)
        #add data inplace
    
    @op(group="ops", input="sumstats", output="sumstats", produces=["N_EFF"], params_from=_get_ess)
    @add_doc(_get_ess)
    def get_ess(self, **kwargs):
        self.data = _get_ess(self, log=self.log, **kwargs)
    
    @op(group="ops", input="sumstats", output="value", params_from=_lambda_GC)
    @add_doc(_lambda_GC)
    def get_gc(self, mode=None, **kwargs):
        output = _lambda_GC(self, mode=mode, log=self.log, **kwargs)
        self.meta["Genomic inflation factor"] = output
        return output
        
    @op(group="ops", input="sumstats", output="table", params_from=_abf_finemapping)
    def abf_finemapping(self, region=None, chrpos=None, snpid=None,**kwargs):
        """Run approximate Bayes factor (ABF) fine-mapping in a locus window.

        Parameters
        ----------
        region : tuple, optional
            Locus as ``(chrom, start, end)``.
        chrpos : tuple, optional
            Center variant as ``(chrom, pos)``; flanking window from kwargs.
        snpid : str, optional
            Center variant by ID; flanking window from kwargs.

        Returns
        -------
        region_data : pandas.DataFrame
            Variants in the locus with ABF and PIP columns.
        credible_sets : pandas.DataFrame
            Variants comprising the 95% credible set.
        """
        region_data = _abf_finemapping(self.data.copy(),region=region,chrpos=chrpos,snpid=snpid,log=self.log, **kwargs)
        credible_sets = _make_cs(region_data,threshold=0.95,log=self.log)
        return region_data, credible_sets
        
    @op(group="ops", input="sumstats", output="table", params_from=_get_ld_matrix_from_vcf)
    def get_ld_matrix_from_vcf(self, **kwargs):
        return _get_ld_matrix_from_vcf(self.data.copy(), log=self.log, **kwargs)
######################################################################################################
    @op(group="analysis", input="sumstats", output="files", params_from=_run_prscs)
    def run_prscs(self, build=None, verbose=True, match_allele=True, how="inner", **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log"})
        if build is None:
            build = self.build
        # Create a temporary copy for hapmap3 filtering
        temp_sumstats = copy.deepcopy(self)
        temp_sumstats.data = self.data.copy()
        insumstats = _get_hapmap3(temp_sumstats, build=build, verbose=verbose , match_allele=match_allele, how=how )
        _run_prscs(sst_file = insumstats[["rsID","CHR","POS","EA","NEA","BETA","SE"]], 
                   log=self.log, 
                   **kwargs)
    
    @op(group="analysis", input="sumstats", output="files", requires=["tool:magma"], params_from=_run_magma)
    def run_magma(self, build=None, verbose=True, **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"study","build","verbose","log"})
        _run_magma(self, 
                   study=self.meta["gwaslab"]["study_name"], 
                   build=build, verbose=verbose, log=self.log, **kwargs)
        
    @op(group="analysis", input="sumstats", output="files", requires=["tool:scdrs"], params_from=_run_scdrs)
    def run_scdrs(self, build=None, verbose=True, **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"study","build","verbose","log"})
        _run_scdrs(self,
                   study=self.meta["gwaslab"]["study_name"], 
                   build=build, 
                   verbose=verbose, log=self.log, **kwargs)
## LDSC ##############################################################################################
    @op(group="analysis", input="sumstats", output="table", params_from=_estimate_h2_by_ldsc)
    @add_doc(_estimate_h2_by_ldsc)
    def estimate_h2_by_ldsc(self, build=None, verbose=True, match_allele=True, how="right", **kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"insumstats","meta","log","verbose"})
        if build is None:
            build = self.build
        # Create a temporary copy for hapmap3 filtering
        temp_sumstats = copy.deepcopy(self)
        temp_sumstats.data = self.data.copy()
        insumstats = _get_hapmap3(temp_sumstats, build=build, verbose=verbose , match_allele=match_allele, how=how )
        self.ldsc_h2, self.ldsc_h2_results = _estimate_h2_by_ldsc(insumstats=insumstats, 
                                                                  meta=self.meta,
                                                                  log=self.log, 
                                                                  verbose=verbose, 
                                                                  **kwargs)
        return self.ldsc_h2_results
    
    @op(group="analysis", input="sumstats", output="table", params_from=_estimate_rg_by_ldsc)
    @add_doc(_estimate_rg_by_ldsc)
    def estimate_rg_by_ldsc(self, build=None, verbose=True, match_allele=True, how="right", get_hm3=True,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"insumstats","meta","log","verbose"})
        if build is None:
            build = self.build
        if get_hm3==True:
            # Create a temporary copy for hapmap3 filtering
            temp_sumstats = copy.deepcopy(self)
            temp_sumstats.data = self.data.copy()
            insumstats = _get_hapmap3(temp_sumstats, build=build, verbose=verbose , match_allele=match_allele, how=how )
        else:
            insumstats = self.data
        ldsc_rg = _estimate_rg_by_ldsc(insumstats=insumstats,
                                             meta=self.meta,
                                             log=self.log, 
                                             verbose=verbose, 
                                             **kwargs)
        self.ldsc_rg = pd.concat([self.ldsc_rg, ldsc_rg],ignore_index=True)
        return self.ldsc_rg
    
    @op(group="analysis", input="sumstats", output="table", params_from=_estimate_h2_cts_by_ldsc)
    @add_doc(_estimate_h2_cts_by_ldsc)
    def estimate_h2_cts_by_ldsc(self, build=None, verbose=True, match_allele=True, how="right",**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"insumstats","log","verbose"})
        if build is None:
            build = self.build
        # Create a temporary copy for hapmap3 filtering
        temp_sumstats = copy.deepcopy(self)
        temp_sumstats.data = self.data.copy()
        insumstats = _get_hapmap3(temp_sumstats, build=build, verbose=verbose , match_allele=match_allele, how=how )
        self.ldsc_h2_cts  = _estimate_h2_cts_by_ldsc(insumstats=insumstats, 
                                                     log=self.log,
                                                       verbose=verbose, 
                                                       **kwargs)
        return self.ldsc_h2_cts
    
    @op(group="analysis", input="sumstats", output="table", params_from=_estimate_partitioned_h2_by_ldsc)
    @add_doc(_estimate_partitioned_h2_by_ldsc)
    def estimate_partitioned_h2_by_ldsc(self, build=None, verbose=True, match_allele=True, how="right",**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"insumstats","meta","log","verbose"})
        if build is None:
            build = self.build
        # Create a temporary copy for hapmap3 filtering
        temp_sumstats = copy.deepcopy(self)
        temp_sumstats.data = self.data.copy()
        insumstats = _get_hapmap3(temp_sumstats, build=build, verbose=verbose , match_allele=match_allele, how=how )
        self.ldsc_partitioned_h2_summary, self.ldsc_partitioned_h2_results  = _estimate_partitioned_h2_by_ldsc(insumstats=insumstats, 
                                                                                                               meta=self.meta,
                                                                                                               log=self.log, 
                                                                                                               verbose=verbose, 
                                                                                                               **kwargs)
        return self.ldsc_partitioned_h2_results
# external ################################################################################################
    
    @op(group="analysis", input="sumstats", output="files", requires=["tool:plink"], params_from=_to_finemapping)
    def calculate_ld_matrix(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"study"})
        self.finemapping["path"],self.finemapping["file"],self.finemapping["plink_log"]= _to_finemapping(self, study = self.meta["gwaslab"]["study_name"],**kwargs)
        #self.to_finemapping_file_path, self.to_finemapping_file, self.plink_log  = tofinemapping(self.data,study = self.meta["gwaslab"]["study_name"],**kwargs)
    
    @op(group="analysis", input="sumstats", output="files", params_from=_to_finemapping_using_ld)
    def extract_ld_matrix(self,**kwargs):
        self.finemapping["path"],self.finemapping["file"],self.finemapping["plink_log"]= _to_finemapping_using_ld(self,study = self.meta["gwaslab"]["study_name"],**kwargs)

    @op(group="analysis", input="sumstats", output="table", requires=["tool:R:susieR"], params_from=_run_susie_rss)
    def run_susie_rss(self,**kwargs):
        self.pipcs=_run_susie_rss(self, self.finemapping["path"], **kwargs)
        self.finemapping["pipcs"] = self.pipcs
        #self.pipcs=_run_susie_rss(self.to_finemapping_file_path,**kwargs)
    
    @op(group="analysis", input="sumstats", output="table", requires=["tool:R:susieR"], params_from=_run_susie_rss2)
    def run_susie_rss2(self,**kwargs):
        """Run finemapping using SuSieR from command line using the RScriptRunner framework.
        
        This is an improved version that uses the centralized RScriptRunner for better
        error handling, timeout support, and robust execution.
        
Parameters
            **kwargs: Arguments passed to _run_susie_rss2, including:
                - r: Path to Rscript executable (default: "Rscript")
                - mode: Mode for susie_rss ("z" or "bs", default: "bs")
                - out: Output directory (default: None)
                - max_iter: Maximum iterations (default: 100)
                - min_abs_corr: Minimum absolute correlation (default: 0.5)
                - refine: Refine parameter (default: "FALSE")
                - L: Number of effects (default: 10)
                - fillldna: Fill NA values in LD matrix (default: True)
                - n: Sample size (default: None)
                - delete: Delete output files after reading (default: False)
                - susie_kwargs: Additional kwargs for susie_rss (default: "")
                - timeout: Timeout for R script execution in seconds (default: None)
                - verbose: Verbose logging (default: True)
                - show_diagnostic: Display diagnostic image using matplotlib if found (default: True)
        
Returns
            None (results stored in self.pipcs and self.finemapping["pipcs"])
"""
        kwargs = remove_overlapping_kwargs(kwargs, {"log"})
        verbose = kwargs.pop("verbose", self.verbose)
        self.pipcs=_run_susie_rss2(self, self.finemapping["path"], log=self.log, verbose=verbose, **kwargs)
        self.finemapping["pipcs"] = self.pipcs
    
    @op(group="analysis", input="sumstats", output="table")
    def get_cs_lead(self,**kwargs):
        return _get_cs_lead(self.pipcs,**kwargs)
    
    @op(group="analysis", input="sumstats", output="table", requires=["tool:plink2"], params_from=_clump)
    @add_doc(_clump)
    def clump(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","study"})
        self.clumps["clumps"], self.clumps["clumps_raw"], self.clumps["plink_log"] = _clump(self, 
                                                                                            log=self.log, 
                                                                                            study = self.meta["gwaslab"]["study_name"], 
                                                                                            **kwargs)

    @op(group="analysis", input="sumstats", output="table", requires=["tool:plink2"], params_from=_calculate_prs)
    def calculate_prs(self,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"log","study"})
        combined_results_summary = _calculate_prs(self, log=self.log, study = self.meta["gwaslab"]["study_name"], **kwargs)
        return combined_results_summary



# loading aux data
    @op(group="io", input="sumstats", output="table", params_from=_read_pipcs)
    def read_pipcs(self,prefix,**kwargs):
        kwargs = remove_overlapping_kwargs(kwargs,{"study"})
        # Create a temporary Sumstats object with just the needed columns
        temp_data = self.data[["SNPID","CHR","POS"]].copy()
        self.pipcs = _read_pipcs(temp_data,prefix, study= self.meta["gwaslab"]["study_name"], **kwargs)
        self.finemapping["pipcs"] = self.pipcs

    @op(group="viz", input="sumstats", output="figure")
    @viz_op_doc("plot_pipcs")
    @suppress_display
    def plot_pipcs(
        self,
        *,
        pipcs: Path,
        region: Optional[str] = None,
        locus: Optional[str] = None,
        out: Optional[Path] = None,
        style_overrides: Optional[Dict[str, Any]] = None,
        verbose: bool = True,
    ) -> "Figure":
        """Regional plot of fine-mapping PIPs coloured by credible set.

Parameters
----------
pipcs : Path
    Tab-separated PIP and credible-set table (``CHR``, ``POS``, ``PIP``,
    ``CREDIBLE_SET_INDEX``, optionally ``LOCUS``) written from ``read_pipcs``.
region : str, optional
    Genomic region, ``CHR:START-END``.
locus : str, optional
    Value of the ``LOCUS`` column to plot; its span is the region when ``region`` is not
    given.
out : Path, optional
    Write the figure to this file (format from the extension).
style_overrides : dict, optional
    Transitional (until the viz rebuild): v4 keyword arguments of the plot, listed under
    Other Parameters. Keys that are parameters of this op are rejected.
verbose : bool
    Write progress to the log.

Returns
-------
matplotlib.figure.Figure
    The credible-set plot.
"""
        from gwaslab.qc.normalize_args import _normalize_region
        from gwaslab.viz.plots.credible_sets import _plot_cs

        table = pd.read_csv(pipcs, sep="\t")
        region_tuple = None if region is None else _normalize_region(region, log=self.log, verbose=False)
        params = style_params("viz.plot_pipcs", style_overrides, {"verbose": verbose}, out=out)
        params = self._apply_viz_params(_plot_cs, params, key="plot_pipcs")
        fig = _plot_cs(table, region=region_tuple, locus=locus, log=self.log, **params)
        save_if_missing(fig, out)
        return fig

# to_format ###############################################################################################       
    @op(group="io", input="sumstats", output="files", params_from=_to_format)
    @add_doc(_to_format)
    def to_format(self, path, build=None, verbose=True, gwas_ssf_path=None, **kwargs):
        if build is None:
            build = self.build
        kwargs = remove_overlapping_kwargs(kwargs,{"log","verbose","meta","build","path"})
        output_file = _to_format(self, path, log=self.log, verbose=verbose, meta=self.meta, build=build, **kwargs)
        if kwargs.get("fmt", "gwaslab") == "ssf":
            validate_ssf_output(output_file, gwas_ssf_path=gwas_ssf_path, log=self.log, verbose=verbose)

    def to_pickle(self, path="~/mysumstats.pickle", overwrite=False):
        dump_pickle(self, path=path, overwrite=overwrite)

    @op(group="io", input="sumstats", output="files")
    @add_doc(write_gsf)
    def to_gsf(self, path, partition_cols=None, compression="zstd", verbose=True):
        write_gsf(
            self,
            path=path,
            meta=self.meta,
            partition_cols=partition_cols,
            compression=compression,
            log=self.log,
            verbose=verbose
        )

######################################################################################
    def offload(self):
        _offload(self.data, self.tmp_path, self.log)
        del self.data
        gc.collect()

    @op(group="viz", input="sumstats", output="table")
    def view_sumstats(self, *, expr: Optional[str] = None, out: Optional[Path] = None) -> pd.DataFrame:
        """Return the sumstats table, optionally filtered by a query expression.

Parameters
----------
expr : str, optional
    ``pandas.DataFrame.query`` expression, for example ``"P < 5e-8"``.
out : Path, optional
    Write the table to this file (``.parquet``, otherwise tab-separated; ``.gz`` compresses).

Returns
-------
pandas.DataFrame
    The rows matching ``expr`` (all rows when ``expr`` is not given).
"""
        from gwaslab.viz.report.view_sumstats import _view_sumstats

        table = _view_sumstats(self.data, expr=expr)
        if out is not None:
            if str(out).endswith(".parquet"):
                table.to_parquet(out, index=False)
            else:
                table.to_csv(out, sep="\t", index=False)
        return table

    @add_doc(_reload)
    def reload(self, delete_files=None):
        self.data = _reload(self.tmp_path, self.log, delete_files=delete_files)


def load_gsf(
    path: Union[str, Path],
    columns: Optional[List[str]] = None,
    filters: Optional[str] = None,
    verbose: bool = True
) -> 'Sumstats':
    """Load GWAS sumstats from GSF (GWASLab Standard Format) file.
    
Parameters
----------
path : str or Path
    Path to .gsf file or directory (for partitioned)
columns : list of str, optional
    Columns to read (None = all columns)
filters : str, optional
    Filter string for predicate pushdown. Supports:
    - Operators: ==, !=, <, <=, >, >=, in
    - Logical operators: & (AND), | (OR)
    Examples
    "P < 5e-8"
    "CHR == 1"
    "P < 5e-8 & CHR == 1"
    "CHR in [1, 2, 3]"
    "P < 5e-8 | P > 0.99"
verbose : bool, default True
    Print progress messages
Returns
-------
Sumstats
    GWASLab Sumstats object
        
Examples
--------
    >>> mysumstats = gl.load_gsf("sumstats.gsf")
    >>> mysumstats = gl.load_gsf("sumstats.gsf", columns=["CHR", "POS", "BETA", "P"])
    >>> mysumstats = gl.load_gsf("sumstats.gsf", filters="CHR == 1")
    >>> mysumstats = gl.load_gsf("sumstats.gsf", filters="P < 5e-8 & CHR == 1")
    >>> mysumstats = gl.load_gsf("sumstats.gsf", filters="CHR in [1, 2, 3]")
"""
    df, meta = read_gsf(path, columns=columns, filters=filters, verbose=verbose)

    # Reconstruct Sumstats object exactly as it would be normally
    # Bypass _preformat since data is already in GWASLab format
    sumstats_obj = object.__new__(Sumstats)
    
    # Initialize log first (required for other initializations)
    sumstats_obj.log = Log()
    sumstats_obj.log._sumstats_obj = sumstats_obj
    
    # Set data directly (already in correct format)
    sumstats_obj.data = df
    sumstats_obj._last_shape = None
    
    # Set metadata (use saved metadata or initialize new)
    if meta is not None:
        sumstats_obj.meta = meta
    else:
        sumstats_obj.meta = _init_meta()
    
    # Set build from metadata if available
    if "gwaslab" in sumstats_obj.meta and "genome_build" in sumstats_obj.meta["gwaslab"]:
        sumstats_obj._build = sumstats_obj.meta["gwaslab"]["genome_build"]
    else:
        sumstats_obj._build = "99"
    
    # Initialize visualization parameters
    sumstats_obj.viz_params = VizParamsManager()
    load_viz_config(sumstats_obj.viz_params)
    
    # Set object ID and temp path
    sumstats_obj.id = id(sumstats_obj)
    sumstats_obj.tmp_path = _path(pid=sumstats_obj.id, log=sumstats_obj.log, verbose=False)
    
    # Initialize downstream analysis result manager
    sumstats_obj.downstream = DownstreamResultManager()
    
    # Show version info if verbose
    if verbose:
        _show_version(sumstats_obj.log, verbose=verbose)
        sumstats_obj.log.write("Loaded GSF file (bypassed _preformat - data already in GWASLab format)", verbose=verbose)
    
    return sumstats_obj
