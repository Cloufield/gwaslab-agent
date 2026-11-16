import copy
import gc
import time
import warnings
from gwaslab.common.registry import op
from typing import TYPE_CHECKING, Optional, Union, Dict, Any, List, Literal, Tuple, Callable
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
from gwaslab.analysis.novel import _get_novel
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
from typing import Literal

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
from gwaslab.sumstats.pickle import _offload, _reload, dump_pickle
from gwaslab.io.sumstats.gsf import read_gsf
from gwaslab.common.kwargs import remove_overlapping_kwargs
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

    @op(group="ops", input="sumstats", output="sumstats")
    def infer_build(self, *, verbose: bool = True) -> "Sumstats":
        """Infer the genome build (19 or 38) from the positions of HapMap3 variants.

        Sets ``self.build`` and the build digits of STATUS; the build stays unknown
        (``99``) when too few variants match either build.

        Parameters
        ----------
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``.
        """
        from gwaslab.ops.infer_build import infer_build
        from gwaslab.sumstats.meta import _sync_build
        self.data, build, confidence = infer_build(self.data, log=self.log, verbose=verbose)
        _sync_build(self, build, update_status=False, source="infer", confidence=confidence,
                    log=self.log, verbose=verbose and build != "99")
        return self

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
        from gwaslab.qc.fix_sumstats import fix_id, flip_allele_stats, sort_column, sort_coordinate
        from gwaslab.qc.fix_sumstats import remove_dup as remove_dup_variants
        from gwaslab.qc.pipeline import _run_qc_core
        from gwaslab.harmonize.infer_af import _infer_strand_with_annotation
        from gwaslab.harmonize.run_plan import detect_compute_profile, plan_harmonize_reference_steps
        from gwaslab.sumstats.meta import _append_meta_record

        refs = self.meta["gwaslab"]["references"]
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
            )
            self._update_mapper_from_data()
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
            self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
            _update_harmonize_step(self, "flip_allele_stats", {}, True)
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
            self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
            _update_harmonize_step(self, "flip_allele_stats", {}, True)
            gc.collect()

        if (ref_seq is not None or ref_infer is not None) and ref_rsid_vcf is not None:
            self.data = fix_id(self.data, log=self.log, verbose=verbose, fixid=True, fixsep=True, overwrite=True)
            _update_qc_step(self, "id", {"fixid": True, "fixsep": True, "overwrite": True}, True)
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
            self.data = remove_dup_variants(self.data, log=self.log, verbose=verbose)
            _update_qc_step(self, "remove_dup", {}, True)

        self.data = sort_coordinate(self.data, log=self.log, verbose=verbose)
        self.data = sort_column(self.data, log=self.log, verbose=verbose)
        gc.collect()
        self.meta["is_sorted"] = True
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
        from gwaslab.qc.fix_sumstats import flip_allele_stats
        self.data = flip_allele_stats(self.data, log=self.log, verbose=verbose)
        _update_harmonize_step(self, "flip_allele_stats", {}, True)
        return self
    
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
    @op(group="ops", input="sumstats", output="sumstats")
    def filter_region(self, *, region: Optional[str] = None, bed: Optional[Path] = None, keep: bool = True,
                      verbose: bool = True) -> "Sumstats":
        """Keep (or drop) the variants inside a region or the intervals of a BED file.

        Parameters
        ----------
        region : str, optional
            ``CHR:START-END`` (1-based, inclusive), e.g. ``6:25000000-34000000``.
        bed : Path, optional
            BED file of intervals (0-based, half-open). Give exactly one of ``region`` and ``bed``.
        keep : bool
            Keep the variants inside (``True``) or drop them (``False``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab.ops.filter import filter_region
        self.data = filter_region(self.data, region=region, bed=bed, keep=keep, log=self.log, verbose=verbose)
        return self

    @op(group="ops", input="sumstats", output="sumstats")
    def filter_flanking(self, *, variant_ids: List[str], window_kb: int = 500, verbose: bool = True) -> "Sumstats":
        """Keep the variants within ``window_kb`` of the given variants.

        Parameters
        ----------
        variant_ids : list of str
            Variant ids (SNPID or rsID) defining the window centres; a missing id is an error.
        window_kb : int
            Half-width of each window in kb.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab.ops.filter import filter_flanking
        self.data = filter_flanking(self.data, variant_ids=variant_ids, window_kb=window_kb,
                                    log=self.log, verbose=verbose)
        return self

    @op(group="ops", input="sumstats", output="sumstats")
    def filter_value(self, *, expr: str, verbose: bool = True) -> "Sumstats":
        """Keep the variants for which a SQL boolean expression is true.

        Parameters
        ----------
        expr : str
            SQL WHERE-clause expression over column names, e.g. ``P < 5e-8 AND EAF > 0.01``.
            Use ``NOT (...)`` to exclude; rows where the expression is NULL are dropped.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab.ops.filter import filter_value
        self.data = filter_value(self.data, expr=expr, log=self.log, verbose=verbose)
        return self

    @op(group="ops", input="sumstats", output="sumstats")
    def filter_variants(self, *, kind: "Literal['snp', 'indel', 'palindromic', 'hla', 'hapmap3']",
                        keep: bool = True, build: Optional[str] = None, verbose: bool = True) -> "Sumstats":
        """Keep (or drop) the variants of one kind: SNPs, indels, palindromic SNPs, HLA or HapMap3.

        Parameters
        ----------
        kind : {"snp", "indel", "palindromic", "hla", "hapmap3"}
            Variant kind. ``hla`` is chr6:25,000,000-34,000,000; ``hapmap3`` matches the
            built-in HapMap3 list by rsID or CHR:POS and alleles.
        keep : bool
            Keep the variants of that kind (``True``) or drop them (``False``).
        build : str, optional
            Genome build for ``hapmap3`` (``19`` or ``38``); defaults to the build of the sumstats.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab.ops.filter import filter_variants
        if kind == "hapmap3" and build is None:
            build = self._build
        self.data = filter_variants(self.data, kind=kind, keep=keep, build=build, log=self.log, verbose=verbose)
        return self

    @op(group="ops", input="sumstats", output="sumstats")
    def search(self, *, variant_ids: List[str], verbose: bool = True) -> "Sumstats":
        """Keep the variants matching the given ids.

        Parameters
        ----------
        variant_ids : list of str
            rsIDs, SNPIDs, ``CHR:POS`` or ``CHR:POS:A1:A2`` (either allele order).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab.ops.filter import search_variants
        self.data = search_variants(self.data, variant_ids=variant_ids, log=self.log, verbose=verbose)
        return self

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
    
    @op(group="ops", input="sumstats", output="sumstats")
    def random_variants(self, *, n_variants: Optional[int] = None, frac: Optional[float] = None,
                        seed: Optional[int] = None, verbose: bool = True) -> "Sumstats":
        """Keep a random sample of variants.

        Parameters
        ----------
        n_variants : int, optional
            Number of variants to keep.
        frac : float, optional
            Fraction of variants to keep. Give exactly one of ``n_variants`` and ``frac``.
        seed : int, optional
            Random seed; drawn and logged when not given.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, filtered in place.
        """
        from gwaslab.ops.filter import sample_variants
        self.data = sample_variants(self.data, n=n_variants, frac=frac, seed=seed, log=self.log, verbose=verbose)
        return self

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

    @op(group="ops", input="sumstats", output="table")
    def get_lead(self, *, sig_level: float = 5e-8, window_kb: int = 500, use_p: bool = False,
                 anno: bool = False, wc_correction: bool = False, build: Optional[str] = None,
                 source: "Literal['ensembl', 'refseq']" = "ensembl", gtf_path: Optional[Path] = None,
                 out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Return the lead variants of the significant loci.

        Parameters
        ----------
        sig_level : float
            Genome-wide significance threshold on P.
        window_kb : int
            Variants within this distance (kb) of a more significant variant belong to its locus.
        use_p : bool
            Rank by P instead of MLOG10P.
        anno : bool
            Add the nearest gene (LOCATION, GENE).
        wc_correction : bool
            Add winner's-curse-corrected effects (BETA_WC).
        build : str, optional
            Genome build for ``anno``; defaults to the build of the sumstats.
        source : {"ensembl", "refseq"}
            Gene annotation source for ``anno``.
        gtf_path : Path, optional
            Custom GTF for ``anno``.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            One row per locus.
        """
        from gwaslab.ops.signals import get_lead
        from gwaslab.ops.output import write_table
        output = get_lead(self.data, sig_level=sig_level, window_kb=window_kb, use_p=use_p, anno=anno,
                          wc_correction=wc_correction, build=build if build is not None else self.build,
                          source=source, gtf_path=gtf_path, log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
        return output

    @op(group="ops", input="sumstats", output="table")
    def get_top(self, *, by: str = "DENSITY", min_value: Optional[float] = None, window_kb: int = 500,
                density_window_kb: int = 100, anno: bool = False, build: Optional[str] = None,
                source: "Literal['ensembl', 'refseq']" = "ensembl", gtf_path: Optional[Path] = None,
                out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Return the top variant of each locus ranked by a numeric score (signal density by default).

        Parameters
        ----------
        by : str
            Score column to maximise; ``DENSITY`` is computed when absent.
        min_value : float, optional
            Only variants with a score of at least this value are considered.
        window_kb : int
            Variants within this distance (kb) of a higher-scoring variant belong to its locus.
        density_window_kb : int
            Window (kb) for computing DENSITY.
        anno : bool
            Add the nearest gene (LOCATION, GENE).
        build : str, optional
            Genome build for ``anno``; defaults to the build of the sumstats.
        source : {"ensembl", "refseq"}
            Gene annotation source for ``anno``.
        gtf_path : Path, optional
            Custom GTF for ``anno``.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            One row per locus.
        """
        from gwaslab.ops.signals import get_top
        from gwaslab.ops.output import write_table
        output = get_top(self.data, by=by, min_value=min_value, window_kb=window_kb,
                         density_window_kb=density_window_kb, anno=anno,
                         build=build if build is not None else self.build, source=source, gtf_path=gtf_path,
                         log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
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
    def get_density(self, *, window_kb: int = 100, verbose: bool = True) -> "Sumstats":
        """Add DENSITY: the number of significant variants within ``window_kb`` of each variant.

        Parameters
        ----------
        window_kb : int
            Half-width of the window in kb.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, with DENSITY and rows sorted by CHR and POS.
        """
        from gwaslab.ops.density import get_density
        self.data = get_density(self.data, window_kb=window_kb, log=self.log, verbose=verbose)
        return self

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

    @op(group="ops", input="sumstats", output="table")
    def check_cis(self, *, known: Path, group_key: str, window_kb: int = 500, out: Optional[Path] = None,
                  verbose: bool = True) -> pd.DataFrame:
        """Label variants as cis or trans relative to the gene region of their group.

        Parameters
        ----------
        known : Path
            Table with ``group_key``, CHR, START and END (one region per group).
        group_key : str
            Column present in both tables that links a variant to its gene (e.g. GENE).
        window_kb : int
            Window in kb added to START and END.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The variants with CIS/TRANS (``Cis``, ``Trans`` or ``NoReference``), REF_CHR,
            REF_START and REF_END.
        """
        from gwaslab.ops.signals import check_cis
        from gwaslab.ops.output import write_table
        output = check_cis(self.data, known=known, group_key=group_key, window_kb=window_kb,
                           log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
        return output

    @op(group="ops", input="sumstats", output="table")
    def check_novel_set(self, *, known: Path, group_key: str, set_key: str = "SNPSET",
                        out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Mark whether each variant set overlaps a known variant set of the same group.

        Parameters
        ----------
        known : Path
            Table with SNPID (or rsID), ``group_key`` and ``set_key``.
        group_key : str
            Column shared by the sumstats and ``known`` that defines the groups.
        set_key : str
            Column holding the variant-set label.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The variants with KNOWN_SET, OVERLAP_VARIANT, KNOWN_SET_VARIANT, KNOWN_SET_SIZE,
            SUMSTATS_SET_VARIANT and SUMSTATS_SET_SIZE (one row per overlapping known set).
        """
        from gwaslab.ops.signals import check_novel_set
        from gwaslab.ops.output import write_table
        output = check_novel_set(self.data, known=known, group_key=group_key, set_key=set_key,
                                 log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
        return output

    @op(group="ops", input="sumstats", output="table")
    def check_cs_overlap(self, *, known: Path, group_key: str, set_key: str = "SNPSET",
                         out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Mark whether each credible set (``self.pipcs``) overlaps a known variant set.

        Parameters
        ----------
        known : Path
            Table with SNPID (or rsID), ``group_key`` and ``set_key``.
        group_key : str
            Column shared by the credible sets and ``known`` that defines the groups.
        set_key : str
            Column holding the variant-set label.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The credible-set variants with the overlap annotation.
        """
        from gwaslab.ops.signals import check_novel_set
        from gwaslab.ops.output import write_table
        output = check_novel_set(self.pipcs, known=known, group_key=group_key, set_key=set_key,
                                 log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
        return output

    @op(group="ops", input="sumstats", output="table")
    def annotate_genes(self, *, build: Optional[str] = None, source: "Literal['ensembl', 'refseq']" = "ensembl",
                       gtf_path: Optional[Path] = None, out: Optional[Path] = None,
                       verbose: bool = True) -> pd.DataFrame:
        """Return the variants annotated with their nearest gene (LOCATION, GENE).

        Parameters
        ----------
        build : str, optional
            Genome build; defaults to the build of the sumstats.
        source : {"ensembl", "refseq"}
            Gene annotation source.
        gtf_path : Path, optional
            Custom GTF instead of the built-in annotation.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The variants with LOCATION and GENE.
        """
        from gwaslab.ops.signals import annotate_genes
        from gwaslab.ops.output import write_table
        output = annotate_genes(self.data, build=build if build is not None else self.build, source=source,
                                gtf_path=gtf_path, log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
        return output

    @op(group="ops", input="sumstats", output="sumstats", produces=["SNPR2", "F"])
    def get_per_snp_r2(self, *, mode: "Literal['q', 'b']" = "q", var_y: float = 1.0,
                       estimate_var_y: bool = False, n_case: Optional[int] = None,
                       n_control: Optional[int] = None, prevalence: Optional[float] = None,
                       k: Optional[int] = 1, adjusted: bool = False, verbose: bool = True) -> "Sumstats":
        """Add per-variant variance explained (SNPR2) and the F statistic (F).

        Parameters
        ----------
        mode : {"q", "b"}
            ``q``: quantitative trait; ``b``: binary trait (liability-scale R²).
        var_y : float
            Phenotype variance for ``q``.
        estimate_var_y : bool
            Estimate the phenotype variance from SE, N and EAF instead of ``var_y``.
        n_case : int, optional
            Cases for ``b`` when there is no N_CASE column.
        n_control : int, optional
            Controls for ``b`` when there is no N_CONTROL column.
        prevalence : float, optional
            Population prevalence for ``b``.
        k : int, optional
            Number of instruments in the F statistic; ``None`` uses the number of variants.
        adjusted : bool
            Also add ADJUSTED_SNPR2 and use it for F.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, with SNPR2 (and F when N is present).
        """
        from gwaslab.ops.h2 import get_per_snp_r2
        self.data = get_per_snp_r2(self.data, mode=mode, var_y=var_y, estimate_var_y=estimate_var_y,
                                   n_case=n_case, n_control=n_control, prevalence=prevalence, k=k,
                                   adjusted=adjusted, log=self.log, verbose=verbose)
        return self

    @op(group="ops", input="sumstats", output="sumstats", produces=["N_EFF"])
    def get_ess(self, *, value: Optional[float] = None, verbose: bool = True) -> "Sumstats":
        """Add the effective sample size N_EFF of a case-control study.

        Parameters
        ----------
        value : float, optional
            Fixed N_EFF for every variant; computed as 4 / (1/N_CASE + 1/N_CONTROL) when not given.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        Sumstats
            ``self``, with N_EFF.
        """
        from gwaslab.ops.ess import get_ess
        self.data = get_ess(self.data, value=value, log=self.log, verbose=verbose)
        return self

    @op(group="ops", input="sumstats", output="value")
    def get_gc(self, *, mode: "Optional[Literal['P', 'MLOG10P', 'Z', 'CHISQ']]" = None, level: float = 0.5,
               include_xymt: bool = True, verbose: bool = True) -> float:
        """Return the genomic inflation factor lambda GC (also stored in ``meta``).

        Parameters
        ----------
        mode : {"P", "MLOG10P", "Z", "CHISQ"}, optional
            Statistic to use; the first available of MLOG10P, P, Z, CHISQ when not given.
        level : float
            Quantile of the chi-square distribution (0.5 = median).
        include_xymt : bool
            Include chromosomes X, Y and MT.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        float
            Lambda GC.
        """
        from gwaslab.ops.gc import get_gc
        output = get_gc(self.data, mode=mode, level=level, include_xymt=include_xymt, log=self.log, verbose=verbose)
        self.meta["Genomic inflation factor"] = output
        return output

    @op(group="ops", input="sumstats", output="table")
    def run_abf_finemapping(self, *, region: Optional[str] = None, variant_ids: Optional[List[str]] = None,
                            window_kb: int = 500, w: float = 0.2, coverage: float = 0.95,
                            out: Optional[Path] = None, verbose: bool = True) -> pd.DataFrame:
        """Run approximate Bayes factor (ABF) fine-mapping of one locus, assuming one causal variant.

        Parameters
        ----------
        region : str, optional
            Locus as ``CHR:START-END``.
        variant_ids : list of str, optional
            Locus as the ``window_kb`` flanks of these variants. Give exactly one of ``region``
            and ``variant_ids``.
        window_kb : int
            Flank half-width (kb) for ``variant_ids``.
        w : float
            Prior standard deviation W of the effect size.
        coverage : float
            Coverage of the credible set marked in CREDIBLE_SET.
        out : Path, optional
            Write the table to this path (``.tsv``, ``.tsv.gz`` or ``.parquet``).
        verbose : bool
            Write progress to the log.

        Returns
        -------
        pd.DataFrame
            The locus variants with log_ABF, PIP, log_PIP and CREDIBLE_SET.
        """
        from gwaslab.common.errors import UsageError
        from gwaslab.ops.abf_finemapping import run_abf_finemapping
        from gwaslab.ops.filter import filter_flanking, filter_region
        from gwaslab.ops.output import write_table
        if (region is None) == (variant_ids is None):
            raise UsageError("give exactly one of region and variant_ids")
        if region is not None:
            locus = filter_region(self.data, region=region, log=self.log, verbose=verbose)
        else:
            locus = filter_flanking(self.data, variant_ids=variant_ids, window_kb=window_kb,
                                    log=self.log, verbose=verbose)
        output = run_abf_finemapping(locus, w=w, coverage=coverage, log=self.log, verbose=verbose)
        write_table(output, out, log=self.log, verbose=verbose)
        return output

    @op(group="ops", input="sumstats", output="files")
    def get_ld_matrix_from_vcf(self, *, vcf_path: Path, region: str, tabix: Optional[str] = None,
                               out: Optional[Path] = None,
                               verbose: bool = True) -> Tuple[pd.DataFrame, np.ndarray]:
        """Compute the r² matrix of the variants of a region from a VCF reference panel.

        Parameters
        ----------
        vcf_path : Path
            Reference panel VCF/BCF (tabix-indexed).
        region : str
            ``CHR:START-END`` (1-based, inclusive).
        tabix : str, optional
            Path of the tabix binary; looked up on PATH when not given.
        out : Path, optional
            Directory to write ``chr<CHR>_<START>_<END>_sumstats.tsv.gz`` and ``..._ldmatrix.npy``.
        verbose : bool
            Write progress to the log.

        Returns
        -------
        tuple of (pd.DataFrame, np.ndarray)
            The region's variants found in the panel (in matrix order) and their r² matrix.
        """
        from gwaslab.ops.ld import get_ld_matrix_from_vcf
        return get_ld_matrix_from_vcf(self.data, vcf_path=vcf_path, region=region, tabix=tabix,
                                      export_path=out, log=self.log, verbose=verbose)
######################################################################################################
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
        mcmc2: bool = False,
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
mcmc2 : bool
    Use the PRS-CS mcmc2 sampler.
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
                           write_psi=write_psi, write_pst=write_pst, seed=seed, mcmc2=mcmc2,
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
## LDSC ##############################################################################################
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
# external ################################################################################################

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



# loading aux data
    @op(group="io", input="sumstats", output="table", needs=["SNPID", "CHR", "POS"])
    def read_pipcs(
        self,
        *,
        prefix: str,
        group: Optional[str] = None,
        sep: str = ",",
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Read PIP and credible set files of this study written by a fine-mapping run.

Parameters
----------
prefix : str
    Path of the result file; ``@`` in the file name loads every matching locus file.
group : str, optional
    Group label stored in the GROUP column.
sep : str
    Field separator of the files.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    PIP and credible set of each variant with SNPID, CHR and POS; also stored in ``pipcs``.
"""
        from gwaslab.analysis.outputs import write_table

        self.pipcs = _read_pipcs(self.data[["SNPID", "CHR", "POS"]], prefix=prefix,
                                 study=self.meta["gwaslab"]["study_name"], group=group, sep=sep,
                                 log=self.log, verbose=verbose)
        self.finemapping["pipcs"] = self.pipcs
        if out is not None:
            write_table(self.pipcs, out)
        return self.pipcs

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
