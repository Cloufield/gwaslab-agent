"""L4: ``SumstatsMulti``, N >= 2 studies merged into one wide table (ARCHITECTURE.md §3 L4).

``.data`` is the wide table built by ``ops.merge.merge_studies`` (shared SNPID, rsID, CHR,
POS, EA, NEA; every other column of study ``i`` suffixed ``_i``); ``.studies`` holds the
component ``Sumstats``. Ops are assembled from ``multi_mixins/<group>.py``; pairwise ops
(``n_inputs=2``) raise ``UsageError`` when N != 2.

Multi GSF: one GSF file holding the wide table. Its meta has
``gwaslab.gwaslab_object == "gwaslab.SumstatsMulti"``, ``study_names`` (study order),
``keep_all_variants`` and ``studies`` (the meta of every component study). Reading it
rebuilds each component ``Sumstats`` from its columns of the wide table
(``ops.merge.split_study``), i.e. with its alleles aligned to the merged alleles.
"""

from __future__ import annotations

import copy
from math import floor
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Sequence, Union

import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.sumstats.multi_mixins.analysis import MultiAnalysisMixin
from gwaslab_agent.sumstats.multi_mixins.multi import MultiMixin
from gwaslab_agent.sumstats.multi_mixins.ops import MultiOpsMixin
from gwaslab_agent.sumstats.multi_mixins.viz import MultiVizMixin

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.sumstats import Sumstats

MULTI_OBJECT = "gwaslab.SumstatsMulti"


def _study_names(studies: Sequence["Sumstats"], names: Optional[Sequence[str]]) -> List[str]:
    if names is not None:
        names = [str(n) for n in names]
        if len(names) != len(studies):
            raise UsageError(f"names has {len(names)} entries for {len(studies)} studies")
        if len(set(names)) != len(names):
            raise UsageError(f"study names must be unique, got {names}")
        return names
    return study_labels(studies)


def study_labels(studies: Sequence["Sumstats"]) -> List[str]:
    """Label of each study: its trait when every study has a distinct known trait; ``trait_tissue``
    when traits repeat but every (trait, tissue) pair is known and distinct (one gene in several
    tissues); else its study name."""
    traits = [getattr(s, "trait", None) for s in studies]
    if all(traits) and len(set(traits)) == len(traits):
        return [str(t) for t in traits]
    pairs = [(t, getattr(s, "tissue", None)) for t, s in zip(traits, studies)]
    if all(t and u for t, u in pairs) and len(set(pairs)) == len(pairs):
        return [f"{t}_{u}" for t, u in pairs]
    raw = [str(s.meta.get("gwaslab", {}).get("study_name", f"Study_{i + 1}")) for i, s in enumerate(studies)]
    return [f"{n}_{i + 1}" if raw.count(n) > 1 else n for i, n in enumerate(raw)]


def _common_build(metas: Sequence[Dict[str, Any]], names: Optional[Sequence[str]] = None) -> str:
    """The known genome build shared by the studies (``99`` when none is known).

    Raises ``InputError`` when two studies have different known builds; unknown builds
    (``99``) are ignored.
    """
    builds = [str(m.get("gwaslab", {}).get("genome_build", "99")) for m in metas]
    known = sorted(set(builds) - {"99", "Unknown", "None"})
    if len(known) > 1:
        labels = names if names is not None else [f"study {i + 1}" for i in range(len(builds))]
        detail = ", ".join(f"{n}: {b}" for n, b in zip(labels, builds))
        raise InputError(f"studies have different genome builds ({detail}); bring them to one build "
                         "(liftover) before merging", hint_op="harmonize.liftover")
    return known[0] if known else "99"


def _common_species(studies: Sequence["Sumstats"], names: Sequence[str]) -> str:
    """The species shared by the studies; ``InputError`` when they differ."""
    species = [str(s.species).strip().lower().replace("_", " ") for s in studies]
    if len(set(species)) > 1:
        detail = ", ".join(f"{n}: {sp}" for n, sp in zip(names, species))
        raise InputError(f"studies have different species ({detail}); SumstatsMulti merges studies of one species")
    return species[0]


class SumstatsMulti(MultiMixin, MultiOpsMixin, MultiAnalysisMixin, MultiVizMixin):
    """N >= 2 studies merged by variant into one wide table.

Parameters
----------
studies : list of Sumstats
    The component studies (not modified; kept by reference in ``.studies``); at least two,
    of one species and one known genome build (unknown builds, ``99``, are ignored).
names : list of str, optional
    Study names; by default each study's trait when all traits are known and distinct,
    else the ``study_name`` in its meta (made unique).
keep_all_variants : bool
    Keep the union of variants; otherwise only variants present in every study.
verbose : bool
    Write progress to the log.

Raises
------
UsageError
    Fewer than two studies, a study that is not a ``Sumstats``, or ``names`` of the wrong
    length or with duplicates.
InputError
    The studies have different known genome builds or different species.
"""

    lead_variants = MultiOpsMixin.get_lead_multi
    meta_analysis = MultiOpsMixin.run_meta_analysis
    two_sample_mr = MultiAnalysisMixin.run_two_sample_mr

    def __init__(
        self,
        studies: Sequence["Sumstats"],
        *,
        names: Optional[Sequence[str]] = None,
        keep_all_variants: bool = True,
        verbose: bool = True,
    ) -> None:
        from gwaslab_agent.sumstats.sumstats import Sumstats

        studies = list(studies)
        if len(studies) < 2:
            raise UsageError(f"SumstatsMulti needs at least 2 studies, got {len(studies)}")
        for i, study in enumerate(studies):
            if not isinstance(study, Sumstats):
                raise UsageError(f"study {i + 1} is a {type(study).__name__}, not a Sumstats object")
        self.log = Log()
        with self.log.muted_if(not verbose):
            self.studies: List["Sumstats"] = studies
            self.names: List[str] = _study_names(studies, names)
            self.keep_all_variants = keep_all_variants
            self.meta = self._new_meta()
            self.log.write(f" -Creating SumstatsMulti from {len(studies)} studies: {', '.join(self.names)}",
                           verbose=verbose)
            self.data = self._merge(verbose=verbose)

    # ------------------------------------------------------------------ construction
    def _new_meta(self) -> Dict[str, Any]:
        from gwaslab_agent.sumstats.meta import _init_meta

        meta = _init_meta(object="SumstatsMulti")
        group = "_".join(self.names)
        meta["gwaslab"].update({
            "group_name": group,
            "study_name": group,
            "study_names": list(self.names),
            "study_names_in_group": ",".join(self.names),
        })
        self._refresh_meta(meta)
        return meta

    def _refresh_meta(self, meta: Optional[Dict[str, Any]] = None) -> None:
        """Set the per-study fields of the meta (build, species, traits, tissues, ...) from the studies.

        Raises ``InputError`` when the studies' known builds or species differ."""
        meta = self.meta if meta is None else meta
        meta["gwaslab"].update({
            "number_of_studies": len(self.studies),
            "traits": [s.trait or "Unknown" for s in self.studies],
            "tissues": [s.tissue or "Unknown" for s in self.studies],
            "study_types": [s.study_type or "Unknown" for s in self.studies],
            "keep_all_variants": self.keep_all_variants,
            "genome_build": _common_build([s.meta for s in self.studies], self.names),
            "species": _common_species(self.studies, self.names),
        })

    def _merge(self, *, verbose: bool = True) -> pd.DataFrame:
        from gwaslab_agent.ops.merge import merge_studies

        for name, study in zip(self.names, self.studies):
            if "TRAIT" in study.data.columns and study.data["TRAIT"].nunique(dropna=True) > 1:
                raise UsageError(f"study {name} holds several phenotypes (TRAIT); SumstatsMulti merges one phenotype "
                                 "per study: keep one TRAIT first (filter_value, e.g. expr=\"TRAIT == 'ENSG...'\")")
        return merge_studies([s.data for s in self.studies], names=self.names,
                             keep_all_variants=self.keep_all_variants, log=self.log)

    def _require_n(self, n: int, op_id: str) -> None:
        """Raise ``UsageError`` for a pairwise op called on N != ``n`` studies."""
        if self.n != n:
            raise UsageError(
                f"{op_id} is pairwise and needs exactly {n} studies, got {self.n} ({', '.join(self.names)})")

    # ------------------------------------------------------------------ properties
    @property
    def n(self) -> int:
        """Number of studies."""
        return len(self.names)

    @property
    def group_name(self) -> str:
        """Name of the group of studies (study names joined by ``_``)."""
        return self.meta["gwaslab"].get("group_name", "_".join(self.names))

    @property
    def suffixes(self) -> List[str]:
        """Column suffixes of the studies, ``_1`` ... ``_N``."""
        return [f"_{i + 1}" for i in range(self.n)]

    def _panel(self, value: Any) -> Any:
        """``value``; for ``"auto"`` the 1000 Genomes panel of the studies, which must share one
        (same ancestry and build; else pass a VCF, or one per study where the op takes a list)."""
        if not (isinstance(value, str) and value == "auto"):
            return value
        from gwaslab_agent.common.errors import InputError

        panels = {s._panel("auto") for s in self.studies}
        if len(panels) > 1:
            raise InputError("vcf='auto' needs one reference panel for all studies, but their ancestries or builds "
                             f"differ ({', '.join(sorted(panels))}); pass a VCF path")
        return panels.pop()

    def _panels(self, value: Any) -> Any:
        """Per-study references: ``"auto"`` (or ``["auto"]``) is each study's own panel, and an
        ``"auto"`` entry of a list is that study's panel."""
        if value is None:
            return None
        if isinstance(value, str):
            value = [value]
        if len(value) == 1:
            value = list(value) * self.n if value[0] == "auto" else list(value)
        if len(value) != self.n:
            return list(value)  # _per_study reports the wrong length
        return [s._panel(v) for s, v in zip(self.studies, value)]

    @property
    def ns(self) -> Optional[List[int]]:
        """Mean sample size of each study (from ``N_i``); None when a study has no N."""
        out = []
        for i in range(self.n):
            col = f"N_{i + 1}"
            if col not in self.data.columns:
                return None
            mean = pd.to_numeric(self.data[col], errors="coerce").mean(skipna=True)
            if pd.isna(mean):
                return None
            out.append(int(floor(mean)))
        return out

    @property
    def species(self) -> str:
        """Species of the studies (of the first study; they share one axis); human by default."""
        if getattr(self, "studies", None):
            return self.studies[0].species
        return self.meta["gwaslab"].get("species") or "homo sapiens"

    @property
    def build(self) -> str:
        """Genome build shared by the studies (``99`` if unknown or mixed)."""
        return str(self.meta["gwaslab"].get("genome_build", "99"))

    def study(self, i: int) -> pd.DataFrame:
        """Columns of study ``i`` (1-based) from the wide table, without suffix."""
        from gwaslab_agent.ops.merge import split_study

        if not 1 <= i <= self.n:
            raise UsageError(f"study index must be 1..{self.n}, got {i}")
        return split_study(self.data, i)

    # ------------------------------------------------------------------ plumbing
    def __len__(self) -> int:
        return len(self.data)

    def __getitem__(self, index: Any) -> Any:
        return self.data[index]

    def __repr__(self) -> str:
        return (f"SumstatsMulti({self.n} studies: {', '.join(self.names)}; "
                f"{len(self.data):,} variants x {self.data.shape[1]} columns)")

    def copy(self) -> "SumstatsMulti":
        """Copy: meta, log and the wide table are copied; the component studies are shared.

``new.studies`` is a new list holding the same ``Sumstats`` objects, so changing a
component study (``copy.studies[0].data = ...``) changes it in the original too.
Filtering or re-merging the copy's wide table does not touch the original's.

Returns
-------
SumstatsMulti
    The copy.
"""
        new = object.__new__(type(self))
        new.__dict__.update(self.__dict__)
        new.meta = copy.deepcopy(self.meta)
        new.log = copy.deepcopy(self.log)
        new.data = self.data.copy()
        new.studies = list(self.studies)
        new.names = list(self.names)
        return new

    def to_gsf(self, path: Union[str, Path], *, verbose: bool = True) -> str:
        """Write the object as a multi GSF file (wide table plus per-study meta).

Parameters
----------
path : str or Path
    Output ``.gsf`` file.
verbose : bool
    Write progress to the log.

Returns
-------
str
    The written path.
"""
        with self.log.muted_if(not verbose):
            from gwaslab_agent.io.sumstats.gsf import write_gsf

            meta = copy.deepcopy(self.meta)
            meta["gwaslab"]["gwaslab_object"] = MULTI_OBJECT
            meta["gwaslab"]["study_names"] = list(self.names)
            meta["gwaslab"]["number_of_studies"] = self.n
            meta["gwaslab"]["keep_all_variants"] = self.keep_all_variants
            meta["gwaslab"]["studies"] = [copy.deepcopy(s.meta) for s in self.studies]
            from gwaslab_agent.schema.status import frame_for_output

            data = frame_for_output(self.data, log=self.log)  # STATUS_<i> as v5 codes
            return write_gsf(data, path=path, meta=meta, log=self.log)

    def to_pickle(self, path: str = "~/mysummulti.pickle", overwrite: bool = False) -> None:
        """Pickle the object (GSF via ``to_gsf`` is the persistent format).

Parameters
----------
path : str
    Output pickle path; ``~`` is expanded.
overwrite : bool
    Replace an existing file.
"""
        from gwaslab_agent.sumstats.pickle import dump_pickle

        dump_pickle(self, path=path, overwrite=overwrite)


def _n_from(data: pd.DataFrame) -> int:
    from gwaslab_agent.ops.merge import n_studies

    return n_studies(data)


def _studies_from_wide(data: pd.DataFrame, names: Sequence[str],
                       metas: Optional[Sequence[Dict[str, Any]]]) -> List["Sumstats"]:
    """Component ``Sumstats`` rebuilt from their columns of the wide table."""
    from gwaslab_agent.ops.merge import split_study
    from gwaslab_agent.sumstats.meta import _init_meta
    from gwaslab_agent.sumstats.sumstats import sumstats_from_frame

    studies = []
    for i, name in enumerate(names):
        meta = copy.deepcopy(metas[i]) if metas is not None and i < len(metas) else _init_meta()
        meta.setdefault("gwaslab", {}).setdefault("study_name", name)
        part = split_study(data, i + 1)
        for col in ("EA", "NEA"):
            if col in part.columns:
                part[col] = part[col].astype("category")
        studies.append(sumstats_from_frame(part, meta))
    return studies


def is_multi_gsf(path: Union[str, Path]) -> bool:
    """True when ``path`` is a GSF file written by ``SumstatsMulti.to_gsf``."""
    return _gsf_meta(path).get("gwaslab", {}).get("gwaslab_object") == MULTI_OBJECT


def _gsf_meta(path: Union[str, Path]) -> Dict[str, Any]:
    import json

    import pyarrow as pa
    from gwaslab_agent.io.formats.parquet import parquet_metadata

    p = Path(path)
    if not p.is_file():
        return {}
    try:
        raw = parquet_metadata(p).get(b"gwaslab_full_meta")
    except (OSError, ValueError, pa.ArrowException):  # not parquet: leave it to the GSF reader to report
        return {}
    if raw is None:
        return {}
    try:
        return json.loads(raw)
    except ValueError:
        return {}


def load_multi_gsf(path: Union[str, Path], *, verbose: bool = True) -> SumstatsMulti:
    """Read a multi GSF file written by ``SumstatsMulti.to_gsf``.

Parameters
----------
path : str or Path
    Multi GSF file.
verbose : bool
    Write progress to the log.

Returns
-------
SumstatsMulti
    The object; component studies are rebuilt from the wide table.
"""
    from gwaslab_agent.io.sumstats.gsf import read_gsf

    log = Log()
    with log.muted_if(not verbose):
        data, meta = read_gsf(path, log=log)
        gl_meta = (meta or {}).get("gwaslab", {})
        if gl_meta.get("gwaslab_object") != MULTI_OBJECT:
            raise InputError(f"{path} is a single-study GSF, not a multi-study GSF",
                             hint_op="multi.merge",
                             hint_command=f"gwaslab-agent multi merge --in {path} --in OTHER.gsf --out MULTI.gsf")
        names = list(gl_meta.get("study_names") or [])
        if not names:
            names = [f"Study_{i + 1}" for i in range(_n_from(data))]
        obj = object.__new__(SumstatsMulti)
        obj.log = log
        from gwaslab_agent.schema.status import ensure_status_int

        obj.data = ensure_status_int(data, log=log)  # STATUS_<i> in the memory form (§5.4)
        obj.names = names
        obj.keep_all_variants = bool(gl_meta.get("keep_all_variants", True))
        obj.studies = _studies_from_wide(data, names, gl_meta.get("studies"))
        gl_meta.pop("studies", None)
        obj.meta = meta
        log.write(f"Loaded multi GSF with {obj.n} studies: {', '.join(names)}", verbose=verbose)
        return obj
