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
from gwaslab.qc.sanity_check import (
    _sanity_check_stats,
    _check_data_consistency,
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
from gwaslab.sumstats.pickle import _offload, _reload, dump_pickle
from gwaslab.io.sumstats.gsf import read_gsf
from gwaslab.common.kwargs import remove_overlapping_kwargs
from gwaslab.ops.ld import _get_ld_matrix_from_vcf
from gwaslab.common.input_type import _get_id_column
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

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"])
    def liftover(
        self,
        *,
        to_build: str,
        from_build: Optional[str] = None,
        chain_path: Optional[Path] = None,
        remove: bool = True,
        filter_by_status: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Convert CHR and POS to another genome build with a UCSC chain file.

Parameters
----------
to_build : str
    Target genome build ("19", "38", "13", "T2T").
from_build : str, optional
    Source genome build; the object's build when omitted.
chain_path : Path, optional
    UCSC chain file; the bundled chain for ``from_build`` → ``to_build`` when omitted.
remove : bool
    Remove variants that do not map to the target build.
filter_by_status : bool
    Lift only variants whose STATUS marks CHR and POS as valid.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.liftover import _liftover_variant
        from gwaslab.sumstats.meta import _update_harmonize_step

        if from_build is None:
            from_build = self.build
        self.data = _liftover_variant(
            self.data,
            from_build=from_build,
            to_build=to_build,
            chain_path=chain_path,
            remove=remove,
            filter_by_status=filter_by_status,
            mapper=self.mapper,
            log=self.log,
            verbose=verbose,
        )
        self.build = to_build
        self.meta["is_sorted"] = False
        self.meta["is_harmonised"] = False
        params = {"from_build": from_build, "to_build": to_build, "remove": remove,
                  "chain_path": None if chain_path is None else str(chain_path)}
        _update_harmonize_step(self, "liftover", params, True)
        self._update_mapper_from_data()
        return self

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
    def harmonize(
        self,
        *,
        basic_check: bool = True,
        ref_seq: Optional[Path] = None,
        ref_infer: Optional[Path] = None,
        ref_rsid_vcf: Optional[Path] = None,
        ref_alt_freq: str = "AF",
        ref_maf_threshold: float = 0.4,
        maf_threshold: float = 0.4,
        daf_tolerance: float = 0.2,
        overwrite: Literal["empty", "invalid", "all"] = "empty",
        threads: int = 1,
        extract_threads: Optional[int] = None,
        remove: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Run the standard harmonization pipeline against reference files.

        Steps: the basic check (optional); ``check_ref`` and allele flipping with ``ref_seq``;
        strand inference and flipping with ``ref_infer``; rsID assignment with
        ``ref_rsid_vcf``; duplicate removal when ``remove``; sorting.

Parameters
----------
basic_check : bool
    Run the basic QC pipeline first (fix_id, fix_chr, fix_pos, fix_allele, check_sanity,
    normalize_allele, sorting).
ref_seq : Path, optional
    Reference genome FASTA for allele alignment and flipping.
ref_infer : Path, optional
    Reference VCF/BCF with allele frequencies for strand inference (needs bcftools).
ref_rsid_vcf : Path, optional
    Reference VCF/BCF with rsIDs (needs bcftools).
ref_alt_freq : str
    INFO field with the ALT allele frequency in ``ref_infer``.
ref_maf_threshold : float
    Palindromic SNPs and indels with reference MAF above this are not inferred.
maf_threshold : float
    Palindromic SNPs and indels with sumstats MAF above this are not inferred.
daf_tolerance : float
    Maximum allele-frequency difference accepted for strand inference.
overwrite : {"empty", "invalid", "all"}
    Which existing rsIDs are replaced: missing only, non-``rs`` values, or all.
threads : int
    Number of threads.
extract_threads : int, optional
    Worker count for VCF/BCF lookup extraction (1 when omitted).
remove : bool
    Remove bad and duplicated variants.
verbose : bool
    Write progress to the log.

Examples
--------
>>> mysumstats.harmonize(ref_seq=gl.get_path("ucsc_genome_hg19"), ref_infer=gl.get_path("1kg_eas_hg19"))
"""
        saved_kwargs = {k: (str(v) if isinstance(v, Path) else v) for k, v in locals().items() if k != "self"}
        from gwaslab.harmonize.assign_rsid import _assign_rsid
        from gwaslab.harmonize.harmonize import _check_ref, _prepare_rsid_overwrite
        from gwaslab.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab.harmonize.run_plan import detect_compute_profile, plan_harmonize_reference_steps
        from gwaslab.sumstats.meta import _append_meta_record

        refs = self.meta["gwaslab"]["references"]
        if basic_check is True:
            qc_report = _run_qc_core(
                self,
                remove=remove,
                remove_dup=False,
                normalize=True,
                threads=threads,
                include_consistency=True,
                verbose=verbose,
            )
            _set_qc_status(self, saved_kwargs, qc_report=qc_report)
            gc.collect()

        # reference run plan (before heavy I/O)
        if ref_seq is not None or ref_infer is not None or ref_rsid_vcf is not None:
            n_rows = len(self.data)
            n_chr = int(self.data["CHR"].nunique()) if "CHR" in self.data.columns else 22
            self.log.log_compute_profile(detect_compute_profile(), verbose=verbose)
            ref_plan = plan_harmonize_reference_steps(
                ref_seq=None if ref_seq is None else str(ref_seq),
                ref_infer=None if ref_infer is None else str(ref_infer),
                ref_rsid_vcf=None if ref_rsid_vcf is None else str(ref_rsid_vcf),
                threads=threads,
                extract_threads=extract_threads,
                sumstats_rows=n_rows,
                target_infer=n_rows,
                target_rsid=n_rows,
                variants_check_ref=n_rows,
                chroms_in_sumstats=n_chr,
            )
            self.log.log_run_plan(ref_plan, verbose=verbose)

        if ref_seq is not None:
            self.data = _check_ref(self.data, ref_seq=ref_seq, mapper=self.mapper,
                                   log=self.log, verbose=verbose, log_run_plan=False)
            refs["ref_seq"] = _append_meta_record(refs.get("ref_seq", "Unknown"), str(ref_seq))
            self.data = _flip_allele_stats(self, log=self.log, verbose=verbose)
            gc.collect()

        if ref_infer is not None:
            self.data = _infer_strand_with_annotation(
                self.data,
                path=ref_infer,
                assign_cols=(ref_alt_freq,),
                mapper=self.mapper,
                threads=threads,
                extract_threads=extract_threads,
                maf_threshold=maf_threshold,
                ref_maf_threshold=ref_maf_threshold,
                daf_tolerance=daf_tolerance,
                log=self.log,
                verbose=verbose,
                log_run_plan=False,
            )
            refs["ref_infer"] = _append_meta_record(refs.get("ref_infer", "Unknown"), str(ref_infer))
            self.data = _flip_allele_stats(self, log=self.log, verbose=verbose)
            gc.collect()

        if (ref_seq is not None or ref_infer is not None) and ref_rsid_vcf is not None:
            self.data = _fix_ID(self, log=self.log, verbose=verbose, fixid=True, fixsep=True, overwrite=True)
            gc.collect()

        if ref_rsid_vcf is not None:
            self.data = _prepare_rsid_overwrite(self.data, overwrite=overwrite, log=self.log, verbose=verbose)
            self.data = _assign_rsid(
                self.data,
                path=ref_rsid_vcf,
                threads=threads,
                extract_threads=extract_threads,
                overwrite="empty",
                mapper=self.mapper,
                log=self.log,
                verbose=verbose,
                log_run_plan=False,
            )
            refs["ref_rsid_vcf"] = _append_meta_record(refs.get("ref_rsid_vcf", "Unknown"), str(ref_rsid_vcf))
            gc.collect()

        if remove is True:
            self.data = _remove_dup(self, log=self.log, verbose=verbose)

        self.data = _sort_coordinate(self, log=self.log, verbose=verbose)
        self.data = _sort_column(self, log=self.log, verbose=verbose)
        gc.collect()
        self.meta["is_harmonised"] = True
        _set_harmonization_status(self, saved_kwargs)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats")
    def align_to_template(self, *, template: Path, fmt: str = "auto", verbose: bool = True) -> "Sumstats":
        """Align summary statistics to a template study by CHR, POS and alleles.

        Variants are matched to the template, columns follow the template layout and allele
        statistics are flipped where the allele order differs from the template.

Parameters
----------
template : Path
    Template sumstats file (loaded with ``fmt``); the Python API also accepts a loaded
    ``Sumstats`` or a DataFrame.
fmt : str
    Format of the template file ("auto" detects it, "gsf" reads a GSF file).
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.casting import _align_with_mold, _merge_mold_with_sumstats_by_chrpos

        if isinstance(template, pd.DataFrame):
            mold = template
        elif hasattr(template, "data"):
            mold = template.data
        elif fmt == "gsf":
            mold = load_gsf(template, verbose=False).data
        else:
            mold = Sumstats(str(template), fmt=fmt, verbose=False).data
        molded_sumstats, _ = _merge_mold_with_sumstats_by_chrpos(
            mold,
            self.data,
            log=self.log,
            verbose=verbose,
            suffixes=("_MOLD", ""),
            return_not_matched_mold=True,
        )
        self.data = _align_with_mold(molded_sumstats, log=self.log, verbose=verbose)
        self.data = _flip_allele_stats(self, log=self.log, verbose=verbose)
        return self
    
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
    @op(group="harmonize", input="sumstats", output="sumstats")
    def check_ref(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        remove: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Check EA and NEA against the reference genome and record the result in STATUS.

Parameters
----------
ref_path : Path, optional
    Reference genome FASTA (plain or gzipped). Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference FASTA (``gl.check_available_ref()``).
remove : bool
    Remove variants that match neither allele order or are not on the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.harmonize import _check_ref
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record, _update_harmonize_step

        ref_seq = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _check_ref(self.data, ref_seq=ref_seq, mapper=self.mapper, remove=remove,
                               log=self.log, verbose=verbose)
        refs = self.meta["gwaslab"]["references"]
        refs["ref_seq"] = _append_meta_record(refs.get("ref_seq", "Unknown"), ref_seq)
        _update_harmonize_step(self, "check_ref", {"ref_seq": ref_seq, "remove": remove}, True)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", requires=["tool:bcftools"])
    def infer_strand(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        maf_threshold: float = 0.4,
        ref_maf_threshold: float = 0.4,
        daf_tolerance: float = 0.2,
        threads: int = 6,
        extract_threads: Optional[int] = None,
        reuse_lookup: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Infer the strand of palindromic SNPs and indels from reference allele frequencies.

        Reference allele frequencies are looked up in one sweep of the VCF/BCF with bcftools;
        STATUS digit 7 records the result. Allele statistics are not flipped here (see
        ``flip_allele_stats``).

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
ref_alt_freq : str
    INFO field with the ALT allele frequency.
maf_threshold : float
    Variants with sumstats MAF above this are not inferred.
ref_maf_threshold : float
    Variants with reference MAF above this are not inferred.
daf_tolerance : float
    Maximum allele-frequency difference accepted for strand inference.
threads : int
    Number of bcftools threads.
extract_threads : int, optional
    Worker count for lookup extraction (1 when omitted).
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record, _update_harmonize_step

        ref_infer = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _infer_strand_with_annotation(
            self.data,
            path=ref_infer,
            assign_cols=(ref_alt_freq,),
            mapper=self.mapper,
            threads=threads,
            extract_threads=extract_threads,
            reuse_lookup=reuse_lookup,
            maf_threshold=maf_threshold,
            ref_maf_threshold=ref_maf_threshold,
            daf_tolerance=daf_tolerance,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer"] = _append_meta_record(refs.get("ref_infer", "Unknown"), ref_infer)
        _update_harmonize_step(self, "infer_strand", {"ref_infer": ref_infer, "ref_alt_freq": ref_alt_freq,
                                                      "maf_threshold": maf_threshold,
                                                      "ref_maf_threshold": ref_maf_threshold}, True)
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

    @op(group="harmonize", input="sumstats", output="sumstats")
    def annotate_sumstats(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        lookup_path: Optional[Path] = None,
        fields: Optional[List[str]] = None,
        threads: int = 6,
        extract_threads: Optional[int] = None,
        reuse_lookup: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Add fields (ID, INFO tags) from a reference VCF/BCF by CHR, POS and alleles.

        Matching is allele-aware in both orders; ALLELE_FLIPPED marks variants matched with
        swapped alleles. Only missing values are filled.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF, or a lookup table (TSV or Parquet) built from one.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
lookup_path : Path, optional
    Precomputed lookup table for ``ref_path``; extraction is skipped when it exists.
fields : list of str, optional
    Fields to add ("rsID" takes the VCF ID column; other names are INFO tags). Default
    ``["rsID"]``.
threads : int
    Number of bcftools threads.
extract_threads : int, optional
    Worker count for lookup extraction (1 when omitted).
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.assign_rsid import _annotate_sumstats
        from gwaslab.harmonize.steps import resolve_reference

        path = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose, required=lookup_path is None)
        if path is None:
            path = str(lookup_path)
        self.data = _annotate_sumstats(
            self.data,
            path=path,
            lookup_path=lookup_path,
            assign_cols=tuple(fields) if fields else ("rsID",),
            mapper=self.mapper,
            threads=threads,
            extract_threads=extract_threads,
            reuse_lookup=reuse_lookup,
            log=self.log,
            verbose=verbose,
        )
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["rsID"])
    def assign_rsid(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        lookup_path: Optional[Path] = None,
        overwrite: Literal["empty", "invalid", "all"] = "empty",
        threads: int = 6,
        extract_threads: Optional[int] = None,
        reuse_lookup: bool = True,
        verbose: bool = True,
    ) -> "Sumstats":
        """Assign rsIDs from a reference VCF/BCF by CHR, POS and alleles.

        Only variants whose STATUS marks them as standardized and normalized are assigned.
        The VCF is read in one sweep with bcftools; a lookup table built from it can be given
        instead.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with rsIDs in the ID column, or a lookup table (TSV or Parquet)
    built from one.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
lookup_path : Path, optional
    Precomputed lookup table for ``ref_path``; extraction is skipped when it exists. Alone,
    it is used as the reference.
overwrite : {"empty", "invalid", "all"}
    Which existing rsIDs are replaced: missing only, non-``rs`` values, or all.
threads : int
    Number of bcftools threads.
extract_threads : int, optional
    Worker count for lookup extraction (1 when omitted).
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.assign_rsid import _assign_rsid
        from gwaslab.io.formats.vcf import is_vcf_file
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record, _update_harmonize_step

        path = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose, required=lookup_path is None)
        if path is None:
            path = str(lookup_path)
            lookup_path = None
        self.data = _assign_rsid(
            self.data,
            path=path,
            lookup_path=lookup_path,
            overwrite=overwrite,
            threads=threads,
            extract_threads=extract_threads,
            reuse_lookup=reuse_lookup,
            mapper=self.mapper,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        if is_vcf_file(path):
            refs["ref_rsid_vcf"] = _append_meta_record(refs.get("ref_rsid_vcf", "Unknown"), path)
        else:
            refs["ref_rsid_tsv"] = path
        _update_harmonize_step(self, "assign_rsid", {"ref_path": path, "overwrite": overwrite}, True)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["CHR", "POS"])
    def rsid_to_chrpos(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        threads: int = 4,
        verbose: bool = True,
    ) -> "Sumstats":
        """Assign CHR and POS from rsIDs using per-chromosome HDF5 lookup files.

        The HDF5 files are built from a VCF with ``process_vcf_to_hfd5()`` and named
        ``<vcf>.chr<N>.rsID_CHR_POS_mod10.h5``.

Parameters
----------
ref_path : Path, optional
    HDF5 file, directory of HDF5 files, or the VCF/BCF they were built from (its directory
    is searched). Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference (``gl.check_available_ref()``).
threads : int
    Number of worker processes.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.harmonize import _parallelize_rsid_to_chrpos
        from gwaslab.io.formats.vcf import is_vcf_file
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _update_harmonize_step

        path = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        if is_vcf_file(path):
            kwargs = {"ref_rsid_to_chrpos_vcf": path}
        else:
            kwargs = {"path": path}
        self.data = _parallelize_rsid_to_chrpos(
            self.data, build=self.meta["gwaslab"]["genome_build"], threads=threads, log=self.log, verbose=verbose, **kwargs
        )
        self.meta["is_sorted"] = False
        _update_harmonize_step(self, "rsid_to_chrpos", {"ref_path": path, "threads": threads}, True)
        self._update_mapper_from_data()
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

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["DAF"], requires=["tool:bcftools"])
    def check_af(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        threads: int = 6,
        reuse_lookup: bool = True,
        force: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Compute DAF, the difference between sumstats EAF and reference allele frequency.

        Reference frequencies are looked up in one sweep of the VCF/BCF with bcftools. By
        default only variants with STATUS digit 4 = 0 (standardized and normalized) are compared.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
ref_alt_freq : str
    INFO field with the ALT allele frequency.
threads : int
    Number of bcftools threads.
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
force : bool
    Compare all variants regardless of STATUS.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.check_af import _check_af_with_annotation
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record

        ref = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _check_af_with_annotation(
            self.data,
            path=ref,
            ref_alt_freq=ref_alt_freq,
            mapper=self.mapper,
            threads=threads,
            reuse_lookup=reuse_lookup,
            force=force,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer_daf"] = _append_meta_record(refs.get("ref_infer_daf", "Unknown"), ref)
        return self

    @op(group="harmonize", input="sumstats", output="sumstats", produces=["EAF"], requires=["tool:bcftools"])
    def infer_af(
        self,
        *,
        ref_path: Optional[Path] = None,
        ref_name: Optional[str] = None,
        ref_alt_freq: str = "AF",
        threads: int = 6,
        reuse_lookup: bool = True,
        force: bool = False,
        verbose: bool = True,
    ) -> "Sumstats":
        """Fill missing EAF with the reference allele frequency of the effect allele.

        Reference frequencies are looked up in one sweep of the VCF/BCF with bcftools. By
        default only variants with STATUS digit 4 = 0 (standardized and normalized) are filled.

Parameters
----------
ref_path : Path, optional
    Reference VCF/BCF with allele frequencies. Give this or ``ref_name``.
ref_name : str, optional
    Registry name of the reference VCF (``gl.check_available_ref()``).
ref_alt_freq : str
    INFO field with the ALT allele frequency.
threads : int
    Number of bcftools threads.
reuse_lookup : bool
    Reuse a cached lookup table for the reference.
force : bool
    Fill all variants with missing EAF regardless of STATUS.
verbose : bool
    Write progress to the log.
"""
        from gwaslab.harmonize.check_af import _infer_af_with_annotation
        from gwaslab.harmonize.steps import resolve_reference
        from gwaslab.sumstats.meta import _append_meta_record

        ref = resolve_reference(ref_path, ref_name, log=self.log, verbose=verbose)
        self.data = _infer_af_with_annotation(
            self.data,
            path=ref,
            ref_alt_freq=ref_alt_freq,
            mapper=self.mapper,
            threads=threads,
            reuse_lookup=reuse_lookup,
            force=force,
            log=self.log,
            verbose=verbose,
        )
        refs = self.meta["gwaslab"]["references"]
        refs["ref_infer_af"] = _append_meta_record(refs.get("ref_infer_af", "Unknown"), ref)
        return self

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
    @op(group="io", input="sumstats", output="files")
    def save(self,
             *,
             fmt: str,
             out: Path,
             tab_fmt: Literal["tsv", "csv", "parquet"] = "tsv",
             gzip: bool = True,
             bgzip: bool = False,
             tabix: bool = False,
             md5sum: bool = False,
             extract: Optional[Path] = None,
             exclude: Optional[Path] = None,
             id_use: Literal["rsID", "SNPID"] = "rsID",
             hapmap3: bool = False,
             exclude_hla: bool = False,
             hla_start_mb: float = 25.0,
             hla_end_mb: float = 34.0,
             build: Optional[str] = None,
             sample_size: Optional[float] = None,
             include_status: bool = True,
             write_log: bool = True,
             cols: Optional[List[str]] = None,
             float_formats: Optional[Dict[str, str]] = None,
             xymt_number: bool = False,
             xymt: Optional[List[str]] = None,
             chr_prefix: str = "",
             ssf_meta: bool = False,
             gwas_ssf_path: Optional[Path] = None,
             partition_cols: Optional[List[str]] = None,
             compression: str = "zstd",
             verbose: bool = True) -> Dict[str, Path]:
        """Write the sumstats to files in a formatbook format or as GSF.

Parameters
----------
fmt : str
    ``gsf`` (parquet with meta, the format the CLI passes between steps) or a formatbook
    format (``gwaslab``, ``ldsc``, ``ssf``, ``vcf``, ``bed``, ``vep``, ``annovar``, ...;
    ``gwaslab list formats``).
out : Path
    For ``gsf``: the output file (``.gsf`` is appended when missing) or, with
    ``partition_cols``, a directory. Otherwise the path prefix: files are named
    ``<out>.<fmt>.<tab_fmt>[.gz]``.
tab_fmt : {"tsv", "csv", "parquet"}
    Table layout for formatbook formats other than vcf, bed, vep and annovar.
gzip : bool
    Gzip-compress tabular output (level 6).
bgzip : bool
    BGzip-compress output (vcf, bed-like formats).
tabix : bool
    Write a tabix index for bgzipped output.
md5sum : bool
    Write an MD5 checksum file of the compressed output.
extract : Path, optional
    File with variant IDs (``id_use``) to keep.
exclude : Path, optional
    File with variant IDs (``id_use``) to drop.
id_use : {"rsID", "SNPID"}
    Identifier column read by ``extract`` and ``exclude``; SNPID when rsID is absent.
hapmap3 : bool
    Keep only HapMap3 SNPs.
exclude_hla : bool
    Drop variants in the HLA region on chromosome 6.
hla_start_mb : float
    Start of the HLA region in Mb.
hla_end_mb : float
    End of the HLA region in Mb.
build : str, optional
    Genome build written to the output metadata; the object's build by default.
sample_size : float, optional
    Sample size written as column N when N is missing.
include_status : bool
    Write the STATUS column.
write_log : bool
    Write a companion ``.log`` file next to the output.
cols : list of str, optional
    Extra columns to write in tabular formats.
float_formats : dict of str to str, optional
    Per-column Python format strings (``{"BETA": "{:.6f}"}``).
xymt_number : bool
    Write sex and mitochondrial chromosomes as numbers (23, 24, 25).
xymt : list of str, optional
    Labels of X, Y and MT when ``xymt_number`` is False; from the species by default.
chr_prefix : str
    Prefix added to chromosome names (``chr``).
ssf_meta : bool
    Write the GWAS-SSF metadata YAML next to an ``ssf`` output.
gwas_ssf_path : Path, optional
    ``gwas-ssf`` executable used to validate ``ssf`` output.
partition_cols : list of str, optional
    GSF only: write a parquet dataset partitioned by these columns.
compression : str
    GSF only: parquet codec (``zstd``, ``snappy``, ``gzip``, ``brotli``, ``lz4``).
verbose : bool
    Write progress to the log.

Returns
-------
dict of str to Path
    Written files: ``sumstats`` (the main file) and sidecars such as ``log``,
    ``md5sum``, ``tbi`` and ``meta``.
"""
        import time as _time
        from gwaslab.io.sumstats.gsf import write_gsf
        from gwaslab.io.sumstats.export import _to_format
        from gwaslab.analysis.validate_ssf import validate_ssf_output

        if fmt == "gsf":
            written = write_gsf(self.data, path=out, meta=self.meta, partition_cols=partition_cols,
                                compression=compression, log=self.log, verbose=verbose)
            return {"sumstats": Path(written)}
        started = _time.time()
        prefix = str(out)
        ids = {}
        for key, value in (("extract", extract), ("exclude", exclude)):
            if value is not None and not isinstance(value, (list, tuple, set)):
                value = Path(value).read_text().split()
            ids[key] = value
        main = _to_format(
            self.data, path=prefix, fmt=fmt, tab_fmt=tab_fmt, extract=ids["extract"], exclude=ids["exclude"],
            cols=cols, id_use=id_use, hapmap3=hapmap3, exclude_hla=exclude_hla,
            hla_range=(hla_start_mb, hla_end_mb), build=self.build if build is None else build,
            n=sample_size, no_status=not include_status, output_log=write_log, float_formats=float_formats,
            xymt_number=xymt_number, xymt=xymt, chr_prefix=chr_prefix, meta=self.meta,
            ssfmeta=ssf_meta, md5sum=md5sum, gzip=gzip, bgzip=bgzip, tabix=tabix,
            chromosomes=getattr(self, "chromosomes", None), log=self.log, verbose=verbose,
        )
        if fmt == "ssf" and main is not None:
            validate_ssf_output(main, gwas_ssf_path=gwas_ssf_path, log=self.log, verbose=verbose)
        # the main file plus sidecars written by this call (vcf/bed-like writers return no path)
        files: Dict[str, Path] = {} if main is None else {"sumstats": Path(main)}
        out_dir = Path(prefix).parent
        stem = Path(prefix).name + "."
        if out_dir.is_dir():
            for f in sorted(out_dir.iterdir()):
                if not f.name.startswith(stem) or not f.is_file() or f.name in {p.name for p in files.values()}:
                    continue
                if f.stat().st_mtime < started - 1:
                    continue
                if f.name.endswith(".log"):
                    key = "log"
                elif f.name.endswith("-meta.yaml"):
                    key = "meta"
                elif f.name.endswith((".md5sum", ".md5", ".tbi", ".csi")):
                    key = f.name.rsplit(".", 1)[-1]
                else:
                    key = "sumstats" if "sumstats" not in files else f.name[len(stem):]
                files.setdefault(key, f)
        return files

    def to_format(self, path: str, fmt: str = "gwaslab", **kwargs: Any) -> Dict[str, Path]:
        """Write the sumstats in a formatbook format; calls :meth:`save` (v4 name)."""
        renamed = {"ssfmeta": "ssf_meta", "output_log": "write_log", "n": "sample_size"}
        for old, new in renamed.items():
            if old in kwargs:
                kwargs[new] = kwargs.pop(old)
        if "no_status" in kwargs:
            kwargs["include_status"] = not kwargs.pop("no_status")
        if "hla_range" in kwargs:
            kwargs["hla_start_mb"], kwargs["hla_end_mb"] = kwargs.pop("hla_range")
        return self.save(fmt=fmt, out=path, **kwargs)

    def to_pickle(self, path="~/mysumstats.pickle", overwrite=False):
        dump_pickle(self, path=path, overwrite=overwrite)

    def to_gsf(self, path: str, partition_cols: Optional[List[str]] = None,
               compression: str = "zstd", verbose: bool = True) -> Dict[str, Path]:
        """Write the sumstats as GSF; calls :meth:`save` with ``fmt="gsf"`` (v4 name)."""
        return self.save(fmt="gsf", out=path, partition_cols=partition_cols,
                         compression=compression, verbose=verbose)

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
    log = Log()
    df, meta = read_gsf(path, columns=columns, filters=filters, log=log, verbose=verbose)

    # Reconstruct Sumstats object exactly as it would be normally
    # Bypass _preformat since data is already in GWASLab format
    sumstats_obj = object.__new__(Sumstats)

    # Initialize log first (required for other initializations)
    sumstats_obj.log = log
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
