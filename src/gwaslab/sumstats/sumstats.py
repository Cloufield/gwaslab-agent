import copy
import gc
import time
import warnings
from gwaslab.common.registry import op
from typing import TYPE_CHECKING, Optional, Union, Dict, Any, List, Literal, Tuple, Callable
from pathlib import Path
import numpy as np
import pandas as pd
from gwaslab.sumstats.doc_helpers import add_doc, add_viz_doc, suppress_display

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
from gwaslab.harmonize.liftover import _liftover_variant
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
from gwaslab.harmonize.run_plan import (
    detect_compute_profile,
    plan_harmonize_reference_steps,
)
from gwaslab.viz.report.view_sumstats import _view_sumstats
from gwaslab.viz.report.report import generate_qc_report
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
from gwaslab.viz.plots.associations import _plot_associations
from gwaslab.viz.plots.compare_af import plotdaf
from gwaslab.viz.plots.credible_sets import _plot_cs
from gwaslab.viz.plots.density import _process_density
from gwaslab.viz.plots.effect import _plot_effect
from gwaslab.viz.plots.mqq import _mqqplot
from gwaslab.viz.plots.phe_heatmap import _gwheatmap
from gwaslab.viz.plots.phenogram import _plot_phenogram
from gwaslab.viz.plots.sankey import plot_sankey
from gwaslab.viz.plots.qq import _plot_qq
from gwaslab.viz.plots.regional import _plot_regional
from gwaslab.viz.plots.trumpet import _plot_trumpet
from gwaslab.viz.plots.ld_block import plot_ld_block as _plot_ld_block
from gwaslab.viz.components.params import VizParamsManager, load_viz_config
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
        from gwaslab.sumstats.meta import _sync_build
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
    
    @op(group="qc", input="sumstats", output="table", needs=["STATUS"])
    def lookup_status(self) -> pd.DataFrame:
        """Explain the STATUS codes present in the data, with variant counts.

Returns
-------
pd.DataFrame
    One row per STATUS code (index) with the meaning of each digit and the number and
    percentage of variants.
"""
        from gwaslab.sumstats.summary import lookupstatus
        return lookupstatus(self.data["STATUS"])

    @op(group="qc", input="sumstats", output="sumstats")
    def set_build(self, *, build: str, verbose: bool = True) -> "Sumstats":
        """Set the genome build of the sumstats.

        Normalises ``build``, writes it into STATUS digits 1-2 and records it in the metadata.

Parameters
----------
build : str
    Genome build, e.g. "19", "38", "hg19", "GRCh38".
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.build import set_build
        from gwaslab.sumstats.meta import _sync_build
        species = self.meta["gwaslab"].get("species", "homo sapiens")
        self.data = set_build(self.data, build=build, species=species, log=self.log, verbose=verbose)
        _sync_build(self, build, update_status=False, source="set_build", log=self.log, verbose=False)
        return self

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
    def basic_check(
        self,
        *,
        remove: bool = False,
        remove_dup: bool = False,
        normalize: bool = True,
        threads: int = 1,
        verbose: bool = True,
    ) -> "Sumstats":
        """Run the standard QC: IDs, CHR, POS, alleles, statistics, indels, duplicates, sorting.

        Runs ``fix_id``, ``fix_chr``, ``fix_pos``, ``fix_allele``, ``check_sanity``,
        ``check_data_consistency``, ``normalize_allele`` (optional), ``remove_dup`` (optional),
        ``sort_coordinate`` and ``sort_column`` with their defaults. Call the single ops for
        other settings. See docs/QC&Filtering.md for the checks performed.

Parameters
----------
remove : bool
    Remove variants with bad CHR, POS or alleles.
remove_dup : bool
    Remove duplicated and multiallelic variants.
normalize : bool
    Normalize indels.
threads : int
    Number of processes for indel normalization.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.

Examples
--------
>>> mysumstats = gl.Sumstats("sumstats.txt.gz", fmt="plink2")
>>> mysumstats.basic_check()
"""
        from gwaslab.qc.pipeline import _run_qc_core
        self.data, qc_report = _run_qc_core(
            self.data,
            chromosomes=getattr(self, "chromosomes", None),
            remove=remove,
            remove_dup=remove_dup,
            normalize=normalize,
            threads=threads,
            include_consistency=True,
            log=self.log,
            verbose=verbose,
        )
        self._update_mapper_from_data()
        self.meta["is_sorted"] = True
        _set_qc_status(
            self,
            {"remove": remove, "remove_dup": remove_dup, "normalize": normalize, "threads": threads, "verbose": verbose},
            qc_report=qc_report,
        )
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
        from gwaslab.qc.fix_sumstats import fix_id, flip_allele_stats, sort_column, sort_coordinate
        from gwaslab.qc.fix_sumstats import remove_dup as remove_dup_variants
        from gwaslab.qc.pipeline import _run_qc_core

        if basic_check is True:
            self.data, qc_report = _run_qc_core(
                self.data,
                chromosomes=getattr(self, "chromosomes", None),
                log=self.log,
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
            self._update_mapper_from_data()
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
            self.data = flip_allele_stats(self.data,log=self.log,verbose=verbose,**flip_allele_stats_kwargs)
            _update_harmonize_step(self, "flip_allele_stats", flip_allele_stats_kwargs, True)
            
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
            self.data = flip_allele_stats(self.data,log=self.log,verbose=verbose,**flip_allele_stats_kwargs)
            _update_harmonize_step(self, "flip_allele_stats", flip_allele_stats_kwargs, True)
            
            gc.collect()
            
        if (ref_seq is not None or ref_infer is not None) and (ref_rsid_tsv is not None or ref_rsid_vcf is not None):

            self.data = fix_id(self.data, log=self.log, verbose=verbose, fixid=True, fixsep=True, overwrite=True)
            _update_qc_step(self, "id", {"fixid": True, "fixsep": True, "overwrite": True}, True)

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
            self.data = remove_dup_variants(self.data,log=self.log,verbose=verbose,**remove_dup_kwargs)
            _update_qc_step(self, "remove_dup", remove_dup_kwargs, True)
        ################################################

        self.data = sort_coordinate(self.data,log=self.log,verbose=verbose)

        self.data = sort_column(self.data,log=self.log,verbose=verbose)
        gc.collect()
        self.meta["is_sorted"] = True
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
        from gwaslab.qc.fix_sumstats import flip_allele_stats
        self.data = flip_allele_stats(self.data, log=self.log)
        _update_harmonize_step(self, "flip_allele_stats", {}, True)
    
    @add_doc(_check_sumstats_qc_status)
    def check_sumstats_qc_status(self) -> Any:
        return _check_sumstats_qc_status(self)

    @add_doc(_validate_meta)
    def validate_meta(self) -> Dict[str, Any]:
        return _validate_meta(self)

    ############################################################################################################
    #customizable API to build your own QC pipeline
    @op(group="qc", input="sumstats", output="sumstats", produces=["SNPID"])
    def fix_id(
        self,
        *,
        fixprefix: bool = False,
        fixchrpos: bool = False,
        fixid: bool = False,
        fixeanea: bool = False,
        fixeanea_flip: bool = False,
        fixsep: bool = False,
        reversea: bool = False,
        overwrite: bool = False,
        forcefixid: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Check SNPID and rsID formats; optionally fill CHR, POS, EA, NEA from them or rebuild SNPID.

Parameters
----------
fixprefix : bool
    Remove the 'chr' prefix in SNPID.
fixchrpos : bool
    Fill CHR and POS from SNPID (or from CHR:POS:NEA:EA values in rsID).
fixid : bool
    Build SNPID from CHR, POS, NEA and EA.
fixeanea : bool
    Fill EA and NEA from SNPID.
fixeanea_flip : bool
    With fixeanea, read SNPID as CHR:POS:EA:NEA instead of CHR:POS:NEA:EA.
fixsep : bool
    Replace '_' and '-' separators in SNPID with ':'.
reversea : bool
    Swap the two alleles in SNPID.
overwrite : bool
    Overwrite existing values instead of filling only missing ones.
forcefixid : bool
    With fixid, build SNPID regardless of the allele STATUS digits.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import fix_id
        params = {"fixprefix": fixprefix, "fixchrpos": fixchrpos, "fixid": fixid, "fixeanea": fixeanea,
                  "fixeanea_flip": fixeanea_flip, "fixsep": fixsep, "reversea": reversea,
                  "overwrite": overwrite, "forcefixid": forcefixid}
        self.data = fix_id(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "id", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["SNPID"], produces=["SNPID"])
    def flip_snpid(self, *, verbose: bool = True) -> "Sumstats":
        """Swap the two alleles in SNPIDs (CHR:POS:A1:A2 to CHR:POS:A2:A1) without touching EA, NEA or statistics.

Parameters
----------
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import flip_snpid
        self.data = flip_snpid(self.data, log=self.log, verbose=verbose)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["SNPID"], produces=["SNPID"])
    def strip_snpid(self, *, verbose: bool = True) -> "Sumstats":
        """Strip extra parts from SNPIDs, keeping CHR:POS:REF:ALT.

        SNPIDs of the form ``(xxx:)CHR:POS:REF:ALT(:xxx)`` become ``CHR:POS:REF:ALT``; other
        SNPIDs are left unchanged.

Parameters
----------
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import strip_snpid
        self.data = strip_snpid(self.data, log=self.log, verbose=verbose)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR"], produces=["CHR"])
    def fix_chr(self, *, remove: bool = False, verbose: bool = True) -> "Sumstats":
        """Standardise chromosome notation to integers (X, Y and MT to the species codes).

Parameters
----------
remove : bool
    Remove variants with unrecognised chromosomes.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import fix_chr
        self.data = fix_chr(self.data, chromosomes=getattr(self, "chromosomes", None), remove=remove,
                            log=self.log, verbose=verbose)
        # Auto-detect and rebuild mapper after chromosome column is modified
        self._update_mapper_from_data()
        _update_qc_step(self, "chr", {"remove": remove}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["POS"], produces=["POS"])
    def fix_pos(
        self,
        *,
        remove: bool = False,
        lower_limit: int = 0,
        upper_limit: int = 250000000,
        verbose: bool = True,
    ) -> "Sumstats":
        """Convert base-pair positions to integers and remove positions out of bounds.

Parameters
----------
remove : bool
    Also remove variants whose POS is missing or not a number.
lower_limit : int
    Positions less than or equal to this value are removed.
upper_limit : int
    Positions greater than or equal to this value are removed.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import fix_pos
        params = {"remove": remove, "lower_limit": lower_limit, "upper_limit": upper_limit}
        self.data = fix_pos(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "pos", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["EA", "NEA"], produces=["EA", "NEA"])
    def fix_allele(self, *, remove: bool = False, verbose: bool = True) -> "Sumstats":
        """Upper-case EA and NEA, check they contain only A/C/T/G and classify variants in STATUS.

Parameters
----------
remove : bool
    Remove variants with invalid or missing alleles, or with EA equal to NEA.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import fix_allele
        self.data = fix_allele(self.data, remove=remove, log=self.log, verbose=verbose)
        _update_qc_step(self, "allele", {"remove": remove}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats")
    def remove_dup(
        self,
        *,
        mode: str = "dm",
        keep: Literal["first", "last", "none"] = "first",
        keep_col: Optional[str] = "P",
        remove_na: bool = False,
        keep_ascend: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Remove duplicated or multiallelic variants, keeping the best record of each group.

Parameters
----------
mode : str
    Deduplication rules, any combination of: 'd' (SNPID, rsID and CHR/POS/EA/NEA),
    's' (SNPID), 'r' (rsID), 'c' (CHR, POS, EA, NEA), 'm' (multiallelic: same CHR and POS),
    'n' (also remove rows with NA in the columns used).
keep : {'first', 'last', 'none'}
    Which record of a duplicated group to keep; 'none' removes all of them.
keep_col : str, optional
    Column to sort by before removing duplicates (P by default); none keeps the order.
remove_na : bool
    Remove rows with NA in the columns used for deduplication.
keep_ascend : bool
    Sort ``keep_col`` in ascending order.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import remove_dup
        params = {"mode": mode, "keep": keep, "keep_col": keep_col, "remove_na": remove_na, "keep_ascend": keep_ascend}
        self.data = remove_dup(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "remove_dup", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats")
    def check_sanity(
        self,
        *,
        cols: Optional[List[str]] = None,
        ranges: Optional[Dict[str, List[float]]] = None,
        float_tolerance: float = 1e-7,
        verbose: bool = True,
    ) -> "Sumstats":
        """Remove variants whose statistics (P, BETA, SE, EAF, N, ...) are out of their valid ranges.

Parameters
----------
cols : list of str, optional
    Columns to check; by default P, MLOG10P, INFO, Z, BETA, SE, EAF, CHISQ, F, N, N_CASE,
    N_CONTROL, OR, OR_95L, OR_95U, HR, HR_95L, HR_95U and STATUS.
ranges : dict of str to list of float, optional
    Valid range per column as ``[low, high]``, e.g. ``{"P": [1e-300, 1]}``; other columns
    use the ranges of the reserved-header table.
float_tolerance : float
    Tolerance added to both ends of the ranges of floating-point columns.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.sanity_check import check_sanity
        params = {"cols": cols, "ranges": ranges, "float_tolerance": float_tolerance}
        self.data = check_sanity(self.data, log=self.log, verbose=verbose, **params)
        _update_qc_step(self, "sanity", params, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats")
    def check_data_consistency(
        self,
        *,
        rtol: float = 1e-3,
        atol: float = 1e-3,
        equal_nan: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Log inconsistencies between P, MLOG10P, BETA/SE and N, N_CASE, N_CONTROL; the data is not changed.

Parameters
----------
rtol : float
    Relative tolerance; for P values, the accepted fold change is 1 + rtol.
atol : float
    Absolute tolerance.
equal_nan : bool
    Treat a pair of NaN values as consistent.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.sanity_check import check_data_consistency
        check_data_consistency(self.data, rtol=rtol, atol=atol, equal_nan=equal_nan, log=self.log, verbose=verbose)
        _update_qc_step(self, "consistency", {"rtol": rtol, "atol": atol, "equal_nan": equal_nan}, True)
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
    
    @op(group="qc", input="sumstats", output="sumstats", needs=["STATUS"])
    def flip_allele_stats(self, *, verbose: bool = True) -> "Sumstats":
        """Apply the allele flips recorded in STATUS digit 7: swap EA/NEA and flip BETA, Z, EAF, OR and related statistics.

Parameters
----------
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import flip_allele_stats
        self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
        _update_harmonize_step(self, "flip_allele_stats", {}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats", needs=["POS", "EA", "NEA"], produces=["EA", "NEA"])
    def normalize_allele(self, *, chunk: int = 3000000, threads: int = 1, verbose: bool = True) -> "Sumstats":
        """Normalize indels by parsimony and left alignment (trim alleles shared by EA and NEA, shift POS).

Parameters
----------
chunk : int
    Number of variants per chunk for parallel processing.
threads : int
    Number of processes.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import normalize_allele
        self.data = normalize_allele(self.data, chunk=chunk, threads=threads, log=self.log, verbose=verbose)
        _update_qc_step(self, "normalize", {"chunk": chunk, "threads": threads}, True)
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
    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR", "POS"])
    def sort_coordinate(self, *, reindex: bool = True, verbose: bool = True) -> "Sumstats":
        """Sort variants by chromosome and base-pair position.

Parameters
----------
reindex : bool
    Reset the row index after sorting.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import sort_coordinate
        self.data = sort_coordinate(self.data, reindex=reindex, log=self.log, verbose=verbose)
        self.meta["is_sorted"] = True
        _update_qc_step(self, "sort_coord", {"reindex": reindex}, True)
        return self

    @op(group="qc", input="sumstats", output="sumstats")
    def sort_column(self, *, order: Optional[List[str]] = None, verbose: bool = True) -> "Sumstats":
        """Reorder columns into the standard GWASLab order; other columns follow at the end.

Parameters
----------
order : list of str, optional
    Column order to use instead of the default reserved-header order.
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.
"""
        from gwaslab.qc.fix_sumstats import sort_column
        self.data = sort_column(self.data, order=order, log=self.log, verbose=verbose)
        _update_qc_step(self, "sort_column", {"order": order}, True)
        return self

    ############################################################################################################
    @op(group="qc", input="sumstats", output="sumstats",
        produces=["OR", "OR_95L", "OR_95U", "BETA", "SE", "P", "Z", "CHISQ", "MLOG10P", "MAF",
                  "P_MANTISSA", "P_EXPONENT", "EAF"])
    def fill_data(
        self,
        *,
        cols: List[str],
        ref_path: Optional[Path] = None,
        ref_alt_freq: str = "AF",
        overwrite: bool = False,
        only_sig: bool = False,
        sig_level: float = 5e-8,
        verbose: bool = True,
    ) -> "Sumstats":
        """Derive missing statistics columns (BETA, SE, Z, P, MLOG10P, OR, CHISQ, MAF, EAF, ...) from those present.

        Fills in several rounds, so that a newly filled column can feed the next one.
        CHISQ conversions use the DOF column when present. EAF is inferred from MAF with
        a reference VCF given in ``ref_path``.

Parameters
----------
cols : list of str
    Columns to fill: OR, OR_95L, OR_95U, BETA, SE, P, Z, CHISQ, MLOG10P, MAF, SIG,
    P_MANTISSA, P_EXPONENT, EAF.
ref_path : Path, optional
    Reference VCF/BCF (indexed) with ALT allele frequencies in INFO; needed for EAF.
ref_alt_freq : str
    INFO field of ``ref_path`` holding the ALT allele frequency.
overwrite : bool
    Recompute columns that already exist.
only_sig : bool
    When P is recomputed from CHISQ with ``overwrite``, only update significant variants.
sig_level : float
    Significance threshold on the P scale (for SIG and ``only_sig``).
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    ``self``.

Examples
--------
>>> mysumstats.fill_data(cols=["MLOG10P", "Z"])
"""
        from gwaslab.qc.fill import fill_data
        from gwaslab.qc.fix_sumstats import sort_column
        self.data = fill_data(self.data, cols=cols, ref_path=ref_path, ref_alt_freq=ref_alt_freq,
                              mapper=getattr(self, "mapper", None), overwrite=overwrite, only_sig=only_sig,
                              sig_level=sig_level, log=self.log, verbose=verbose)
        self.data = sort_column(self.data, log=self.log, verbose=verbose)
        return self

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
    
    @op(group="viz", input="sumstats", output="figure", params_from=plotdaf)
    @add_viz_doc(plotdaf, "plot_daf", None)
    @suppress_display
    def plot_daf(self, **kwargs: Any) -> Tuple[Any, Any]:
        fig, outliers = plotdaf(self, **self._apply_viz_params(plotdaf, kwargs, key="plot_daf"))
        return fig, outliers
    
    @op(group="analysis", input="sumstats", output="value", params_from=_infer_ancestry)
    @add_doc(_infer_ancestry)
    def infer_ancestry(self, **kwargs: Any) -> None:
        kwargs = remove_overlapping_kwargs(kwargs,{"build","log"})
        self.meta["gwaslab"]["inferred_ancestry"] = _infer_ancestry(self,
                                                                    build=self.build, 
                                                                    log=self.log,
                                                                    **kwargs)
        return self.meta["gwaslab"]["inferred_ancestry"]

    @op(group="viz", input="sumstats", output="figure", params_from=_gwheatmap)
    @add_viz_doc(
        _gwheatmap,
        "plot_gwheatmap",
        None,
        summary="Genome-wide association heatmap across traits or loci. Additional Manhattan-style kwargs are forwarded via ``mqq_kwargs`` inside the implementation.",
    )
    @suppress_display
    def plot_gwheatmap(self, **kwargs: Any) -> Any:
        params = self._apply_viz_params(_gwheatmap, kwargs, key="plot_gwheatmap")
        fig = _gwheatmap(self, **params)
        return fig
    
    @op(group="viz", input="sumstats", output="figure", params_from=_mqqplot)
    @add_viz_doc(
        _mqqplot,
        "plot_mqq",
        None,
        summary="Combined Manhattan–QQ plot by default; set ``mode`` for other layouts. For mode-specific parameter lists use ``plot_manhattan()``, ``plot_qq()``, ``plot_region()``, or ``plot_snp_density()``.",
    )
    @suppress_display
    def plot_mqq(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        mode = kwargs.get("mode", None)
        params = self._fill_build(self._apply_viz_params(_mqqplot, kwargs, key="plot_mqq", mode=mode), build)
        plot, log = _mqqplot(self, **params)
        return plot
    
    @op(group="viz", input="sumstats", output="figure", params_from=_mqqplot)
    @add_viz_doc(_mqqplot, "plot_manhattan", None, summary="Genome-wide Manhattan plot (``mode='m'``).")
    @suppress_display
    def plot_manhattan(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        params = self._fill_build(self._apply_viz_params(_mqqplot, kwargs, key="plot_manhattan"), build)
        plot, log = _mqqplot(self, **params)
        return plot
    
    @op(group="viz", input="sumstats", output="figure", params_from=_mqqplot)
    @add_viz_doc(_mqqplot, "plot_snp_density", "b", summary="Brisbane-style SNP density plot.")
    @suppress_display
    def plot_snp_density(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        params = self._fill_build(self._apply_viz_params(_mqqplot, kwargs, key="plot_snp_density", mode="b"), build)
        plot, log = _mqqplot(self, **{**params, "mode": "b"})
        return plot
    
    @op(group="viz", input="sumstats", output="figure", params_from=_mqqplot)
    @add_viz_doc(_mqqplot, "plot_qq", "qq", summary="Quantile–quantile plot.")
    @suppress_display
    def plot_qq(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        params = self._fill_build(self._apply_viz_params(_mqqplot, kwargs, key="plot_qq", mode="qq"), build)
        plot, log = _mqqplot(self, **{**params, "mode": "qq"})
        return plot
    
    @op(group="viz", input="sumstats", output="figure", params_from=_mqqplot)
    @add_viz_doc(_mqqplot, "plot_region", "r", summary="Regional association plot with optional LD, recombination, and gene tracks.")
    @suppress_display
    def plot_region(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        params = self._fill_build(self._apply_viz_params(_mqqplot, kwargs, key="plot_region", mode="r"), build)
        plot, log = _mqqplot(self, **{**params, "mode": "r"})
        return plot

    @op(group="viz", input="sumstats", output="figure", params_from=_plot_trumpet)
    @add_viz_doc(
        _plot_trumpet,
        "plot_trumpet",
        None,
        summary="Trumpet plot for quantitative (mode='q') or binary (mode='b') traits. Binary-only parameters: prevalence, ncase, ncontrol, or_to_rr.",
    )
    @suppress_display
    def plot_trumpet(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        trumpet_mode = "b" if kwargs.get("mode") == "b" else "q"
        params = self._fill_build(
            self._apply_viz_params(_plot_trumpet, kwargs, key="plot_trumpet", mode=trumpet_mode),
            build,
        )
        fig = _plot_trumpet(self, **params)
        return fig

    @op(group="viz", input="sumstats", output="figure", params_from=_plot_phenogram)
    @add_viz_doc(_plot_phenogram, "plot_phenogram", None)
    @suppress_display
    def plot_phenogram(self, build: Optional[str] = None, **kwargs: Any) -> Any:
        params = self._fill_build(self._apply_viz_params(_plot_phenogram, kwargs, key="plot_phenogram"), build)
        fig = _plot_phenogram(self, **params)
        return fig

    @op(group="viz", input="sumstats", output="figure", params_from=_plot_ld_block)
    @add_viz_doc(_plot_ld_block, "plot_ld_block", None)
    @suppress_display
    def plot_ld_block(self, **kwargs: Any) -> Any:
        params = self._apply_viz_params(_plot_ld_block, kwargs, key="plot_ld_block")
        # If vcf_path and region are provided, automatically use self as sumstats
        if params.get("vcf_path") is not None and params.get("region") is not None:
            params["sumstats"] = self
        fig, ax = _plot_ld_block(**params)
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

    @op(group="viz", input="sumstats", output="figure", params_from=_plot_effect)
    @add_viz_doc(_plot_effect, "plot_effect", None)
    def plot_effect(self, **kwargs: Any) -> None:
        _plot_effect(self, **self._apply_viz_params(_plot_effect, kwargs, key="plot_effect"))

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
    
    @op(group="viz", input="sumstats", output="files", params_from=generate_qc_report)
    @add_doc(generate_qc_report)
    def report(self, output_path="gwas_qc_report.html", **kwargs):
        # Extract specific kwargs for generate_qc_report
        basic_check_kwargs = kwargs.pop("basic_check_kwargs", None)
        harmonize_kwargs = kwargs.pop("harmonize_kwargs", None)
        get_lead_kwargs = kwargs.pop("get_lead_kwargs", None)
        mqq_plot_kwargs = kwargs.pop("mqq_plot_kwargs", None)
        regional_plot_kwargs = kwargs.pop("regional_plot_kwargs", None)
        output_kwargs = kwargs.pop("output_kwargs", None)
        report_title = kwargs.pop("report_title", "GWAS Quality Control Report")
        verbose = kwargs.pop("verbose", True)
        
        # Pass remaining kwargs to appropriate functions if needed
        if basic_check_kwargs is None:
            basic_check_kwargs = {}
        if get_lead_kwargs is None:
            get_lead_kwargs = {}
        if mqq_plot_kwargs is None:
            mqq_plot_kwargs = {}
        if regional_plot_kwargs is None:
            regional_plot_kwargs = {}
        
        # Generate the report
        return generate_qc_report(
            sumstats=self,
            output_path=output_path,
            basic_check_kwargs=basic_check_kwargs,
            harmonize_kwargs=harmonize_kwargs,
            get_lead_kwargs=get_lead_kwargs,
            mqq_plot_kwargs=mqq_plot_kwargs,
            regional_plot_kwargs=regional_plot_kwargs,
            output_kwargs=output_kwargs,
            report_title=report_title,
            verbose=verbose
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
    
    @op(group="viz", input="sumstats", output="figure", params_from=_plot_associations)
    @add_viz_doc(_plot_associations, "plot_associations", None)
    def plot_associations(self,**kwargs):
        return _plot_associations(self.associations, **self._apply_viz_params(_plot_associations, kwargs, key="plot_associations"))

    @op(group="viz", input="sumstats", output="figure", params_from=plot_sankey)
    @add_viz_doc(
        plot_sankey,
        "plot_sankey",
        None,
        summary="Sankey diagram across ordered categorical stages. Pass stage names via ``columns`` (list of column or preset names).",
    )
    @suppress_display
    def plot_sankey(self, **kwargs: Any) -> Any:
        if "columns" not in kwargs:
            raise TypeError("plot_sankey() missing required argument: columns")
        columns = kwargs.pop("columns")
        params = self._apply_viz_params(plot_sankey, kwargs, key="plot_sankey")
        return plot_sankey(self, columns, **params)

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

    @op(group="viz", input="sumstats", output="figure", params_from=_plot_cs)
    @add_viz_doc(_plot_cs, "plot_pipcs", None)
    def plot_pipcs(self, region=None, locus=None, **kwargs):
        _plot_cs(self.pipcs, region=region, locus=locus, **self._apply_viz_params(_plot_cs, kwargs, key="plot_pipcs"))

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
    @add_doc(_view_sumstats)
    def view_sumstats(self, expr=None):
        return _view_sumstats(self, expr=expr)
    
    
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
