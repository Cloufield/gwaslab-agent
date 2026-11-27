import copy
import gc
import os
import time
from typing import TYPE_CHECKING, Optional, Union, Dict, Any, List
from pathlib import Path
import pandas as pd
from gwaslab_agent.sumstats.doc_helpers import add_doc

if TYPE_CHECKING:
    from gwaslab_agent.common.log import Log

# ----- Version / Metadata / Logging -----
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.registry import in_op, record_step, table_changes, table_shape
from gwaslab_agent.sumstats.summary import summarize
from gwaslab_agent.common.version import _show_version
from gwaslab_agent.sumstats.meta import (
    _check_sumstats_qc_status,
    _init_meta,
    _validate_meta,
)
from gwaslab_agent.sumstats.meta import _check_build, _update_meta, format_study_type
from gwaslab_agent.schema.chromosomes import Chromosomes, canonical_species
from gwaslab_agent.schema.status import ensure_status_int
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper

# ----- Utility: LDSC / PRS / LD -----

# ----- Base Data (Reference Panels / Common Data) -----
from gwaslab_agent.common.paths import _path

# ----- Visualization -----

# ----- IO: Reading / Writing -----
from gwaslab_agent.io.sumstats.load import _preformat
from gwaslab_agent.sumstats.pickle import _offload, _reload, dump_pickle
from gwaslab_agent.io import read_sumstats
from gwaslab_agent.io.sumstats import sidecar_build
from gwaslab_agent.common.kwargs import remove_overlapping_kwargs

# ----- Internal Helper Functions -----

#20220309
from gwaslab_agent.sumstats.mixins.io import IOMixin
from gwaslab_agent.sumstats.mixins.qc import QCMixin
from gwaslab_agent.sumstats.mixins.harmonize import HarmonizeMixin
from gwaslab_agent.sumstats.mixins.ops import OpsMixin
from gwaslab_agent.sumstats.mixins.analysis import AnalysisMixin
from gwaslab_agent.sumstats.mixins.viz import VizMixin


#: Downstream results kept on a Sumstats (filled by the analysis ops), name → empty value.
RESULTS = {
    "ldsc_h2": lambda: None,  # LDSC h2 summary
    "ldsc_h2_results": lambda: None,
    "ldsc_rg": pd.DataFrame,
    "ldsc_h2_cts": lambda: None,
    "ldsc_partitioned_h2_summary": lambda: None,
    "ldsc_partitioned_h2_results": lambda: None,
    "finemapping": dict,  # keys: path, file, plink_log, pipcs
    "clumps": dict,  # keys: clumps, clumps_raw, plink_log
    "pipcs": pd.DataFrame,  # PIPs and credible sets
}


def _init_results(obj: "Sumstats") -> None:
    for name, empty in RESULTS.items():
        setattr(obj, name, empty())


def _param_entries(body: str) -> Dict[str, str]:
    """Numpydoc parameter entries of a ``Parameters`` section body, by name (in order)."""
    entries: Dict[str, List[str]] = {}
    name = None
    for line in body.splitlines():
        if line and not line[0].isspace():
            name = line.split(":")[0].strip()
            entries[name] = [line]
        elif name is not None:
            entries[name].append(line)
    return {k: "\n".join(v).rstrip() for k, v in entries.items()}


def _extend_params(text: str):
    """Set the summary and add or replace the parameter entries of ``text`` in a docstring
    already built by ``add_doc`` (which keeps whole sections, not entries)."""
    from gwaslab_agent.common.numpy_doc import _split_sections, merge_numpy_docstrings

    def deco(func):
        summary, sections = _split_sections(func.__doc__ or "")
        own_summary, own = _split_sections(text)
        params = {**_param_entries(sections.get("Parameters", "")), **_param_entries(own.get("Parameters", ""))}
        wrapper = f"{own_summary or summary}\n\nParameters\n----------\n" + "\n".join(params.values())
        func.__doc__ = merge_numpy_docstrings(wrapper, func.__doc__ or "")
        return func
    return deco


_INIT_DOC = """Load summary statistics into a Sumstats object (column names mapped to GWASLab ones).

Parameters
----------
ref : str, optional
    Column name for the reference allele in the input data. With ``alt`` and no EA/NEA,
    NEA is taken from REF and EA from ALT; with EA, NEA is the one of REF/ALT that is not EA.
alt : str, optional
    Column name for the alternative allele in the input data.
include : list of str, optional
    Keep only these columns (GWASLab names in upper case such as BETA, or input names).
exclude : list of str, optional
    Drop these columns (GWASLab names in upper case such as BETA, or input names).
verbose : bool, default True
    Write progress to the log (the log keeps the records either way).
study : str, default "Study_1"
    Study name stored in ``meta["gwaslab"]["study_name"]``.
trait : str, optional
    Trait name stored in meta (``Sumstats.trait``); labels multi-study outputs.
ancestry : str, optional
    1000 Genomes superpopulation (``EUR``, ``EAS``, ``AMR``, ``SAS``, ``AFR``) or population
    code, stored in meta (``Sumstats.ancestry``).
study_type : str, optional
    ``GWAS``, ``QTL``, ... (``Sumstats.study_type``); by default the format's.
tissue : str, optional
    Tissue or cell type of the study (``Sumstats.tissue``).
"""


class Sumstats(IOMixin, QCMixin, HarmonizeMixin, OpsMixin, AnalysisMixin, VizMixin):
    _tracking = False  # set True at the end of __init__: data assignments while building are not edits
    qc = QCMixin.basic_check
    lead_variants = OpsMixin.get_lead

    @_extend_params(_INIT_DOC)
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
             trait: Optional[str] = None,
             build: str = "99",
             species: Optional[str] = None, ancestry: Optional[str] = None,
             study_type: Optional[str] = None, tissue: Optional[str] = None,
             readargs: Optional[Dict[str, Any]] = None,
             **kwreadargs: Any) -> None:

        self.log = Log()
        assumed_human = species is None
        species = canonical_species(species)  # an unknown species fails before the file is read
        with self.log.muted_if(not verbose):
            self.log.write("Sumstats Object created.", verbose=False)
            self.verbose = verbose
            _show_version(self.log)
            build = sidecar_build(sumstats, build, self.log)
            self.data  = _preformat(
              sumstats=sumstats,
              fmt=fmt,
              tab_fmt = tab_fmt,
              snpid=snpid,
              rsid=rsid,
              chrom=chrom,
              pos=pos,
              ea=ea, nea=nea,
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
              species=None if assumed_human else species,
              status=status,
              other=other,
              exclude=exclude,
              include=include,
              chrom_pat=chrom_pat,
              snpid_pat=snpid_pat,
              log=self.log,
              readargs=readargs,
              **kwreadargs)

            self.meta = _init_meta()
            self.meta["gwaslab"].update(study_name=study, trait=trait or "Unknown", species=species, ancestry=ancestry or "Unknown",
                                        study_type=study_type or format_study_type(fmt) or "Unknown", tissue=tissue or "Unknown")
            self.meta["trait_description"] = trait or self.meta["trait_description"]

            self.build = build  # setter keeps _build and meta in step; then match the STATUS rows
            _check_build(self, log=self.log)

            self.id = id(self)
            with self.log.muted():
                self.tmp_path = _path(pid=self.id, log = self.log)

            _init_results(self)

            self.chromosomes = Chromosomes(species=species)

            # Initialize ChromosomeMapper instance
            # Build is already set above via the setter, so use the processed build value
            self.mapper = ChromosomeMapper(
                species=species,
                build=self._build,
                log=self.log
            )

            self._update_mapper_from_data()
            self._tracking = True

    @property
    def species(self) -> str:
        """Species of the study (``meta["gwaslab"]["species"]``; human by default)."""
        return self.meta["gwaslab"].get("species") or "homo sapiens"

    @property
    def trait(self) -> Optional[str]:
        """Trait of the study (``meta["gwaslab"]["trait"]``); None when not given."""
        value = self.meta["gwaslab"].get("trait")
        return None if value in (None, "", "Unknown") else str(value)

    @property
    def study_type(self) -> Optional[str]:
        """Kind of study (``GWAS``, ``QTL``, ...): ``study_type=`` or the format's (tensorQTL and eQTL
        Catalogue formats are ``QTL``); None when unknown."""
        value = self.meta["gwaslab"].get("study_type")
        return None if value in (None, "", "Unknown") else str(value)

    @property
    def tissue(self) -> Optional[str]:
        """Tissue or cell type of the study (``tissue=``; for QTL data, one dataset per tissue); None if unknown."""
        value = self.meta["gwaslab"].get("tissue")
        return None if value in (None, "", "Unknown") else str(value)

    @property
    def ancestry(self) -> Optional[str]:
        """Superpopulation of the study: declared (``ancestry=``), else inferred; None if unknown."""
        from gwaslab_agent.schema.ancestry import population_label

        g = self.meta["gwaslab"]
        declared = population_label(g.get("ancestry"))
        return population_label(g.get("inferred_ancestry")).superpopulation if declared.kind == "unknown" else declared.superpopulation

    def _panel(self, value: Any) -> Any:
        """``value``, or for ``"auto"`` the 1000 Genomes panel of the study's ancestry and build."""
        if not (isinstance(value, str) and value == "auto"):
            return value
        from gwaslab_agent.common.registry import record_input
        from gwaslab_agent.reference.ancestry import population_panel

        panel = population_panel(self.ancestry, self._build, species=self.species, log=self.log)
        if isinstance(panel, (str, os.PathLike)):
            record_input("ref_panel", panel)
        return panel

    @property
    def build(self) -> str:
        """Genome build of the study (``19``, ``38``, ...; ``99`` when unknown, with a warning).

        Setting it updates ``_build``, the meta and the mapper (not the STATUS codes; use
        ``set_build`` for those)."""
        if self._build in ("Unknown", "99"):
            self.log.warning(
                "Build is unknown. Run .infer_build() or .set_build() explicitly.",
                verbose=True,
            )
        return self._build

    @build.setter
    def build(self, value: Union[str, int]) -> None:
        from gwaslab_agent.sumstats.meta import _sync_build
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

    def __getitem__(self, index: Any) -> Any:
        return self.data[index]

    def __setitem__(self, index: Any, value: Any) -> None:
        before = table_shape(self)
        self.data[index] = value
        ensure_status_int(self.data, log=getattr(self, "log", None))
        self._record_manual_edit(before)

    def __setattr__(self, name: str, value: Any) -> None:
        if name == "data" and isinstance(value, pd.DataFrame):
            ensure_status_int(value, log=getattr(self, "log", None))  # schema invariant on every assignment (§5.4)
            old = self.__dict__.get("data")
            if isinstance(old, pd.DataFrame) and "STATUS" in old.columns and "STATUS" not in value.columns:
                from gwaslab_agent.common.errors import InputError
                raise InputError("the new table has no STATUS column; STATUS is kept by every step (ARCHITECTURE.md §5.4)")
        if name != "data" or not self._tracking or in_op():
            object.__setattr__(self, name, value)
            return
        before = table_shape(self)
        object.__setattr__(self, name, value)
        self._record_manual_edit(before)

    def _record_manual_edit(self, before: Any) -> None:
        """Append a ``manual_edit`` step when the table changed outside an op (ARCHITECTURE.md §4.9)."""
        if not self._tracking or in_op() or not isinstance(self.__dict__.get("meta"), dict):
            return
        after = table_shape(self)
        record_step(self, "manual_edit", {}, started=time.time(), rows_in=before[0] if before else None,
                    rows_out=after[0] if after else None, changes=table_changes(before, after), replayable=False)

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
        """Deep copy of every attribute; the copy gets its own ``id`` and ``tmp_path``, so
        ``offload``/``reload`` of the copy and the original do not share a file.
"""
        cls = self.__class__
        result = cls.__new__(cls)
        memo[id(self)] = result
        for k, v in self.__dict__.items():
            setattr(result, k, copy.deepcopy(v, memo))
        if "tmp_path" in self.__dict__:
            object.__setattr__(result, "id", id(result))
            with result.log.muted():
                object.__setattr__(result, "tmp_path", _path(pid=result.id, log=result.log))
        return result

    def copy(self) -> 'Sumstats':
        """Return a deep copy of the Sumstats object.

Data, meta (including the recorded steps), log, results and chromosome helpers are copied;
the copy has its own ``id`` and ``tmp_path``.

Returns
-------
Sumstats
    The independent copy.
"""
        return copy.deepcopy(self)

    def _attach_chromosome_helpers(self) -> None:
        """Build ``chromosomes`` and ``mapper`` for the species and build in meta (as ``__init__``)."""
        raw = self.meta.get("gwaslab", {}).get("species")
        species = canonical_species(None if str(raw).strip().lower() in ("none", "unknown", "") else raw)
        object.__setattr__(self, "chromosomes", Chromosomes(species=species))
        with self.log.muted():
            object.__setattr__(self, "mapper", ChromosomeMapper(species=species, build=self._build, log=self.log))
        self._update_mapper_from_data()
#### healper #################################################################################
    @add_doc(_update_meta)
    def update_meta(self, verbose: bool = True, **kwargs: Any) -> None:
        with self.log.muted_if(not verbose):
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
        """No-op placeholder: variant identifiers are not validated here (yet).

        It accepts any keyword arguments, changes nothing and returns None; use
        ``basic_check`` (``fix_id``) to check and fix SNPID/rsID.
        """
        pass

    


# utilities ############################################################################################################


    

    ######################################################################


    


    


######################################################################################################


## LDSC ##############################################################################################


# external ################################################################################################


# loading aux data


# Pickle checkpoints


    def to_pickle(self, path: str = "~/mysumstats.pickle", overwrite: bool = False) -> None:
        """Pickle the whole object (data, meta with steps, log, results) for a quick checkpoint.

GSF (``save(fmt="gsf")``) is the persistent format; a pickle needs the same GWASLab
version to load (``gl.load_pickle``).

Parameters
----------
path : str, default "~/mysumstats.pickle"
    Output path; ``~`` is expanded.
overwrite : bool, default False
    Replace an existing file; otherwise an existing file is kept and a message logged.

Returns
-------
None
"""
        dump_pickle(self, path=path, overwrite=overwrite)


######################################################################################
    def offload(self) -> None:
        """Write ``self.data`` to this object's temporary file (``tmp_path``) and drop it from memory.

Call ``reload()`` to read it back; until then ``self.data`` does not exist. Each object
(and each ``copy()``) has its own ``tmp_path``.

Returns
-------
None
"""
        _offload(self.data, self.tmp_path, self.log)
        del self.data
        gc.collect()

    def reload(self, delete_files: Optional[List[str]] = None) -> None:
        """Read the table written by ``offload()`` back into ``self.data`` and delete the temporary file.

Parameters
----------
delete_files : list of str, optional
    Further files to delete after the table is read back.

Returns
-------
None
    ``self.data`` is restored in place (no step is recorded).

Raises
------
FileNotFoundError
    The object was not offloaded (no file at ``tmp_path``).
"""
        object.__setattr__(self, "data", _reload(self.tmp_path, self.log, delete_files=delete_files))


def load_gsf(
    path: Union[str, Path],
    columns: Optional[List[str]] = None,
    filters: Optional[str] = None,
    verbose: bool = True,
    nrows: Optional[int] = None,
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
nrows : int, optional
    Read only the first ``nrows`` rows (after ``filters``); only the row batches needed are read.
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
    with log.muted_if(not verbose):
        options = {} if nrows is None else {"nrows": nrows}
        df, meta = read_sumstats(path, format="gsf", columns=columns, filters=filters, log=log, **options)
        sumstats_obj = sumstats_from_frame(df, meta, log=log)
        sumstats_obj.verbose = verbose

        # Show version info if verbose
        if verbose:
            _show_version(sumstats_obj.log)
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
    The object holding ``data`` (not copied) and ``meta``, with the chromosome helpers
    (``chromosomes``, ``mapper``) for the species and build in meta; later assignments
    to ``data`` are recorded as ``manual_edit`` steps.
"""
    sumstats_obj = object.__new__(Sumstats)
    sumstats_obj.log = log if log is not None else Log()
    sumstats_obj.data = data
    sumstats_obj.verbose = True
    sumstats_obj.meta = meta if meta is not None else _init_meta()
    gwaslab_meta = sumstats_obj.meta.get("gwaslab", {})
    sumstats_obj._build = str(gwaslab_meta.get("genome_build", "99"))
    _check_build(sumstats_obj, log=sumstats_obj.log)
    sumstats_obj.id = id(sumstats_obj)
    with sumstats_obj.log.muted():
        sumstats_obj.tmp_path = _path(pid=sumstats_obj.id, log=sumstats_obj.log)
    _init_results(sumstats_obj)
    sumstats_obj._attach_chromosome_helpers()  # as Sumstats.__init__ (liftover and plots need the mapper)
    sumstats_obj._tracking = True
    return sumstats_obj
