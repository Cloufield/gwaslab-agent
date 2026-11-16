import copy
import gc
from typing import TYPE_CHECKING, Optional, Union, Dict, Any, List
from pathlib import Path
import pandas as pd
from gwaslab.sumstats.doc_helpers import add_doc

if TYPE_CHECKING:
    from gwaslab.common.log import Log

# ----- Version / Metadata / Logging -----
from gwaslab.common.log import Log
from gwaslab.sumstats.summary import summarize
from gwaslab.common.version import _show_version
from gwaslab.sumstats.meta import (
    _check_sumstats_qc_status,
    _init_meta,
    _validate_meta,
)
from gwaslab.sumstats.meta import _update_meta
from gwaslab.schema.chromosomes import Chromosomes
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper

# ----- Utility: LDSC / PRS / LD -----

# ----- Base Data (Reference Panels / Common Data) -----
from gwaslab.common.paths import _path

# ----- Visualization -----
from gwaslab.viz.components.params import VizParamsManager, load_viz_config

# ----- Downstream Analysis -----
from gwaslab.sumstats.results import DownstreamResultManager

# ----- IO: Reading / Writing -----
from gwaslab.io.sumstats.load import _preformat
from gwaslab.sumstats.pickle import _offload, _reload, dump_pickle
from gwaslab.io.sumstats.gsf import read_gsf
from gwaslab.common.kwargs import remove_overlapping_kwargs

# ----- Internal Helper Functions -----

#20220309
from gwaslab.sumstats.mixins.io import IOMixin
from gwaslab.sumstats.mixins.qc import QCMixin
from gwaslab.sumstats.mixins.harmonize import HarmonizeMixin
from gwaslab.sumstats.mixins.ops import OpsMixin
from gwaslab.sumstats.mixins.analysis import AnalysisMixin
from gwaslab.sumstats.mixins.viz import VizMixin


class Sumstats(IOMixin, QCMixin, HarmonizeMixin, OpsMixin, AnalysisMixin, VizMixin):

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
        except Exception as e:  # noqa: BLE001 — best-effort format detection; failure is only logged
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
    


# QC ######################################################################################


    
    @add_doc(_check_sumstats_qc_status)
    def check_sumstats_qc_status(self) -> Any:
        return _check_sumstats_qc_status(self)

    @add_doc(_validate_meta)
    def validate_meta(self) -> Dict[str, Any]:
        return _validate_meta(self)


    def check_id(self, **kwargs: Any) -> None:
        """Validate variant identifiers (not yet implemented)."""
        pass

    


# utilities ############################################################################################################


    

    ######################################################################


    


    


######################################################################################################


## LDSC ##############################################################################################


# external ################################################################################################


# loading aux data


# to_format ###############################################################################################


    def to_pickle(self, path="~/mysumstats.pickle", overwrite=False):
        dump_pickle(self, path=path, overwrite=overwrite)


######################################################################################
    def offload(self):
        _offload(self.data, self.tmp_path, self.log)
        del self.data
        gc.collect()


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
    sumstats_obj = sumstats_from_frame(df, meta, log=log)

    # Chromosome helpers, as in Sumstats.__init__ (liftover and plots need the mapper)
    sumstats_obj.verbose = verbose
    species = sumstats_obj.meta.get("gwaslab", {}).get("species", "homo sapiens")
    sumstats_obj.chromosomes = Chromosomes(species=species)
    sumstats_obj.mapper = ChromosomeMapper(species=species, build=sumstats_obj._build,
                                           log=sumstats_obj.log, verbose=False)
    sumstats_obj._update_mapper_from_data()

    # Show version info if verbose
    if verbose:
        _show_version(sumstats_obj.log, verbose=verbose)
        sumstats_obj.log.write("Loaded GSF file (bypassed _preformat - data already in GWASLab format)", verbose=verbose)

    return sumstats_obj


def sumstats_from_frame(data: pd.DataFrame, meta: Optional[Dict[str, Any]] = None, *,
                        log: Optional[Log] = None) -> 'Sumstats':
    """Build a Sumstats object around a table already in GWASLab format (no ``_preformat``).

Parameters
----------
data : pd.DataFrame
    Summary statistics with GWASLab columns and dtypes.
meta : dict, optional
    Metadata; a fresh one when None.
log : Log, optional
    Log of the new object; a fresh one when None.

Returns
-------
Sumstats
    The object holding ``data`` (not copied) and ``meta``.
"""
    sumstats_obj = object.__new__(Sumstats)
    sumstats_obj.log = log if log is not None else Log()
    sumstats_obj.log._sumstats_obj = sumstats_obj
    sumstats_obj.data = data
    sumstats_obj._last_shape = None
    sumstats_obj.verbose = True
    sumstats_obj.meta = meta if meta is not None else _init_meta()
    gwaslab_meta = sumstats_obj.meta.get("gwaslab", {})
    sumstats_obj._build = str(gwaslab_meta.get("genome_build", "99"))
    sumstats_obj.viz_params = VizParamsManager()
    load_viz_config(sumstats_obj.viz_params)
    sumstats_obj.id = id(sumstats_obj)
    sumstats_obj.tmp_path = _path(pid=sumstats_obj.id, log=sumstats_obj.log, verbose=False)
    sumstats_obj.downstream = DownstreamResultManager()
    return sumstats_obj
