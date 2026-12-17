"""Resolve HapMap3 / 1KG effective-allele-frequency (EAF) panels for ancestry inference.

Used by :func:`gwaslab_agent.analysis.infer_ancestry._infer_ancestry` to pick a reference
table before Fst-based ancestry assignment. Two panel tiers exist:

- **Core** (~30k SNPs): shipped under ``gwaslab_agent/data/hapmap3_EAF/`` as
  ``PAN.hapmap3.hg{19,38}.EAF.core.tsv.gz``.
- **Full** (~1.2M SNPs): optional download via ``download_ref("1kg_hm3_hg{19,38}_eaf")``,
  registered in the local gwaslab-agent config and resolved through :func:`get_path`.
"""

from __future__ import annotations
from gwaslab_agent.common.package_data import DATA_DIR

from pathlib import Path
from typing import Optional

from gwaslab_agent.reference.download import get_path
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.build import resolve_build
from gwaslab_agent.schema.ancestry import population_label
from gwaslab_agent.schema.chromosomes import require_human

# Maps normalized build ("19" / "38") to download_ref / get_path keywords.
_EAF_KEYWORDS = {
    "19": "1kg_hm3_hg19_eaf",
    "38": "1kg_hm3_hg38_eaf",
}


def population_panel(ancestry: Optional[str], build: Optional[str], *, log: Optional[Log] = None,
                     species: str = "homo sapiens") -> str:
    """Local path of the 1000 Genomes VCF of ``ancestry`` and ``build`` (``1kg_eas_hg19`` ...).

    Parameters
    ----------
    ancestry : str, optional
        Superpopulation or population code of the study (``EAS``, ``JPT`` ...).
    build : str, optional
        Genome build of the study, ``19`` or ``38``.
    log : Log, optional
        Log to write to.

    Returns
    -------
    str
        Path of the downloaded panel.

    Raises
    ------
    InputError
        When the ancestry or build is unknown, or the panel is not registered (they are not downloaded by gwaslab).
    """
    from gwaslab_agent.common.errors import InputError

    require_human(species, "Automatic 1000 Genomes panel selection")
    sup = population_label(ancestry).superpopulation
    if sup is None:
        raise InputError(f"a reference panel of 'auto' needs the study ancestry (EUR, EAS, AMR, SAS, AFR), got "
                         f"{ancestry!r}; pass ancestry= when loading or run infer_ancestry()",
                         hint_op="analysis.infer_ancestry")
    resolved = resolve_build(build, species)
    b = resolved.code if resolved else None
    if b not in ("19", "38"):
        raise InputError(f"a reference panel of 'auto' needs build 19 or 38, got {build!r}; set_build() first",
                         hint_op="ops.infer_build")
    name = f"1kg_{sup.lower()}_hg{b}"
    path = get_path(name, log=log or Log(verbose=False))
    if not path:
        raise InputError(f"reference panel {name} is not downloaded; run gl.download_ref({name!r})")
    (log or Log(verbose=False)).write(f" -Reference panel for {sup}, build {b}: {name}")
    from gwaslab_agent.common.registry import record_citation

    record_citation("kg_phase3" if b == "19" else "kg_30x")
    return str(path)


#: Superpopulations with the original Alkes Group 1000 Genomes LD scores (``download_ref``).
LD_SCORE_ANCESTRIES = ("EUR", "EAS")


def ld_score_panel(ancestry: Optional[str], *, log: Optional[Log] = None) -> str:
    """Folder prefix of the 1000 Genomes LD scores of ``ancestry`` (``1kg_eur_ldscores``,
    ``1kg_eas_ldscores``), for ``ref_ld_chr`` / ``w_ld_chr``. LD scores are keyed by rsID,
    so the build does not matter.

    Raises ``InputError`` when the ancestry is unknown, has no LD scores, or they are not
    registered (they are not downloaded by gwaslab).
    """
    from gwaslab_agent.common.errors import InputError

    sup = population_label(ancestry).superpopulation
    if sup is None:
        raise InputError(f"LD scores of 'auto' need the study ancestry (EUR or EAS), got {ancestry!r}; pass "
                         "ancestry= when loading or run infer_ancestry()", hint_op="analysis.infer_ancestry")
    if sup not in LD_SCORE_ANCESTRIES:
        raise InputError(f"no 1000 Genomes LD scores for {sup} (only {', '.join(LD_SCORE_ANCESTRIES)}); pass "
                         "ref_ld_chr= and w_ld_chr=")
    name = f"1kg_{sup.lower()}_ldscores"
    path = get_path(name, log=log or Log(verbose=False))
    if not path:
        raise InputError(f"LD scores {name} are not registered; download {sup.lower()} LD scores of LDSC "
                         f"(Alkes Group, 1000 Genomes) and register the extracted folder with "
                         f"gl.add_local_data({name!r}, '<folder>/')")
    (log or Log(verbose=False)).write(f" -LD scores for {sup}: {name}")
    from gwaslab_agent.common.registry import record_citation

    record_citation("kg_phase3")  # the Alkes Group LD scores are computed from 1000 Genomes phase 3
    return str(path)


def builtin_eaf_path(build: str) -> Path:
    """Path to the packaged core HapMap3 EAF panel for a genome build.

Parameters
----------
build : str
    Genome build: ``"19"``, ``"38"``, or common aliases (``hg19``, ``GRCh38``, …).
Returns
-------
pathlib.Path
    ``.../data/hapmap3_EAF/PAN.hapmap3.hg{b}.EAF.core.tsv.gz`` (existence not checked).

Raises
------
    InputError
        If ``build`` cannot be normalized to 19 or 38.
"""
    resolved = resolve_build(build, "homo sapiens")
    b = resolved.code if resolved else None
    if b not in ("19", "38"):
        raise InputError(f"build must be '19' or '38', got {build!r}")
    base = DATA_DIR / "hapmap3_EAF"
    return base / f"PAN.hapmap3.hg{b}.EAF.core.tsv.gz"


def resolve_ancestry_af(
    ancestry_af: Optional[str],
    build: Optional[str],
    _core: bool = False,
    log: Optional[Log] = None,
) -> str:
    """Resolve the EAF TSV path used by :func:`~gwaslab_agent.analysis.infer_ancestry._infer_ancestry`.

    Resolution order when ``ancestry_af`` is ``None`` or a download keyword
    (``1kg_hm3_hg19_eaf`` / ``1kg_hm3_hg38_eaf``):

    1. Downloaded full panel in ``~/.gwaslab_agent/`` if :func:`get_path` finds it.
    2. Builtin core panel under ``gwaslab_agent/data/hapmap3_EAF/``.

    Any other non-keyword string is treated as a user-supplied file path and must exist.

Parameters
----------
ancestry_af : str or None
    Explicit path, a download keyword, or ``None`` (keyword implied from ``build``).
build : str or None
    Required unless ``ancestry_af`` is an existing file path. Normalized like
    :func:`builtin_eaf_path`.
_core : bool, optional
    Internal flag. If ``True``, skip downloaded panel lookup and force builtin core.
log : Log, optional
    Logger for which panel tier was chosen.
Returns
-------
str
    Resolved path to a tab-separated EAF file.

Raises
------
    InputError
        Missing ``build``, invalid build, missing custom file, or missing builtin core.
"""
    if log is None:
        log = Log()
    if build is None:
        raise InputError("build is required when ancestry_af is None or a download keyword")

    resolved = resolve_build(build, "homo sapiens")
    b = resolved.code if resolved else None
    if b not in ("19", "38"):
        raise InputError(f"build must be '19' or '38', got {build!r}")

    keyword = _EAF_KEYWORDS[b]

    # Custom path: not None and not the canonical keyword for this build.
    if ancestry_af is not None and ancestry_af not in (keyword, f"1kg_hm3_hg{b}_eaf"):
        path = Path(ancestry_af)
        if path.is_file():
            return str(path.resolve())
        raise InputError(f"ancestry_af file not found: {ancestry_af}")

    from gwaslab_agent.common.registry import record_citation

    record_citation("hapmap3", "kg_phase3" if b == "19" else "kg_30x")  # 1000 Genomes AF at HapMap3 variants
    # Prefer user-downloaded full PAN unless _core explicitly forces builtin core.
    if not _core:
        downloaded = get_path(keyword, log=log)
        if downloaded is not False and downloaded is not None:
            log.write(f"  -Using downloaded reference: {keyword}")
            return downloaded

    core = builtin_eaf_path(b)
    if not core.is_file():
        raise InputError(
            f"Builtin core EAF not found at {core}. "
            f"Reinstall gwaslab-agent or download full panel: download_ref('{keyword}')"
        )
    log.write(
        f"  -Using builtin core EAF panel ({core.name}; ~30k SNPs). "
        f"For full HapMap3 panel: download_ref('{keyword}')",
    )
    return str(core)
