"""L0 schema: 1000 Genomes population codes and the superpopulation of each."""

from __future__ import annotations

from typing import Dict, List, Optional
from dataclasses import dataclass

SUPER_POPS: List[str] = ["EUR", "EAS", "AMR", "SAS", "AFR"]

#: Population -> superpopulation (1000 Genomes phase 3).
SUB_TO_SUPER: Dict[str, str] = {
    "GBR": "EUR", "FIN": "EUR", "IBS": "EUR", "CEU": "EUR", "TSI": "EUR",
    "CHS": "EAS", "CDX": "EAS", "KHV": "EAS", "CHB": "EAS", "JPT": "EAS",
    "PUR": "AMR", "CLM": "AMR", "PEL": "AMR", "MXL": "AMR",
    "PJL": "SAS", "BEB": "SAS", "STU": "SAS", "ITU": "SAS", "GIH": "SAS",
    "ACB": "AFR", "GWD": "AFR", "ESN": "AFR", "MSL": "AFR", "YRI": "AFR", "LWK": "AFR", "ASW": "AFR",
}

SUB_POPS: List[str] = list(SUB_TO_SUPER)


@dataclass(frozen=True)
class PopulationLabel:
    """A dataset's original population label and its optional 1KG superpopulation."""

    raw: str | None
    kind: str
    superpopulation: str | None


def population_label(ancestry: str | None) -> PopulationLabel:
    """Classify a label while retaining its original representation."""
    raw = None if ancestry is None else str(ancestry)
    code = "" if raw is None else raw.strip().upper()
    group = superpopulation(ancestry)
    if group is not None:
        return PopulationLabel(raw, "known", group)
    if code in ("", "UNKNOWN", "NONE", "NA"):
        return PopulationLabel(raw, "unknown", None)
    if code in ("MIXED", "MULTI", "MULTI-ANCESTRY", "ADMIXED"):
        return PopulationLabel(raw, "mixed", None)
    return PopulationLabel(raw, "custom", None)


def superpopulation(ancestry: Optional[str]) -> Optional[str]:
    """Superpopulation code of ``ancestry`` (``"eas"`` -> ``EAS``, ``"JPT"`` -> ``EAS``).

    Parameters
    ----------
    ancestry : str, optional
        A superpopulation or 1000 Genomes population code, any case.

    Returns
    -------
    str or None
        None when ``ancestry`` is missing, ``Unknown`` or not a 1000 Genomes code
        (mixed or multi-ancestry studies have no single panel).
    """
    if ancestry is None:
        return None
    code = str(ancestry).strip().upper()
    if code in SUPER_POPS:
        return code
    return SUB_TO_SUPER.get(code)
