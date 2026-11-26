from gwaslab_agent.io.formats.tabular import read_delimited
from typing import Optional
import pandas as pd
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.reference.ancestry import resolve_ancestry_af
from gwaslab_agent.schema.build import _process_build
from gwaslab_agent.algorithm.population.fst import fst_from_allele_frequencies as calculate_fst

from gwaslab_agent.schema.ancestry import SUB_POPS, SUPER_POPS

ALL_POPS = SUB_POPS + SUPER_POPS


def _mean_fst_section(mean_fst: pd.Series, pops: list[str]) -> pd.Series:
    cols = [f"FST_{p}" for p in pops]
    return mean_fst.reindex(cols).dropna().sort_values()


def _write_fst_section(
    log: Log,
    mean_fst: pd.Series,
    pops: list[str],
    title: str,
) -> None:
    log.write(f"  -{title}")
    for col, value in _mean_fst_section(mean_fst, pops).items():
        log.write(f"  -{col} : {value}")


def _infer_ancestry(
    sumstats: pd.DataFrame,
    *,
    ancestry_af: Optional[str] = None,
    build: Optional[str] = None,
    _core: bool = False,
    log: Log
) -> str:
    """Infer ancestry based on Fst values from effective allele frequencies.

    A high Fst value indicates that populations are genetically distinct. This function
    compares the effective allele frequencies from the sumstats with those from 1kg data
    to determine the closest ancestry. Inconsistency may suggest mislabeling of EAF.

Parameters
----------
sumstats : pd.DataFrame
    Summary statistics with CHR, POS, EA, NEA and EAF.
ancestry_af : str, optional
    Path to allele frequency file, or keywords ``1kg_hm3_hg19_eaf`` / ``1kg_hm3_hg38_eaf``.
    If None, uses downloaded full PAN when available, otherwise the builtin core panel.
build : str, optional
    Genome build version. Options are "19" or "38". Required when ``ancestry_af`` is None.
_core : bool, optional
    Internal flag. If True, force use of the builtin core EAF panel and skip downloaded
    reference lookup.
log : Log
    Logger.
Returns
-------
str
    The closest ancestry determined by the minimum average Fst value, derived from
    the header name of the corresponding column.

Notes
-----
    This function internally uses `calculate_fst` to compute Fst values for each variant.
"""
    if build is None:
        raise InputError("['build'] must be provided.")
    build = _process_build(build, log=log)
    ancestry_af = resolve_ancestry_af(
        ancestry_af, build, _core=_core, log=log
    )

    ref_af = read_delimited(ancestry_af, sep="\t")

    data_af = sumstats[["CHR", "POS", "EA", "NEA", "EAF"]].merge(ref_af, on=["CHR", "POS"])
    ea, nea, ref, alt = (data_af[col].astype("string").str.upper() for col in ("EA", "NEA", "REF", "ALT"))
    same = ea.eq(ref) & nea.eq(alt)
    swapped = ea.eq(alt) & nea.eq(ref)
    compatible = (same | swapped) & ref.ne(alt) & data_af["EAF"].between(0, 1)
    data_af = data_af.loc[compatible.fillna(False)].copy()
    if data_af.empty:
        raise InputError("No variants with compatible alleles and valid EAF overlap the ancestry panel.")

    log.write(f"  -Estimating Fst using {len(data_af)} variants...")

    # The PAN frequencies count REF. Orient the study frequencies to that allele.
    data_af["EAF"] = data_af["EAF"].where(~swapped.loc[data_af.index], 1 - data_af["EAF"])

    headers = [f"FST_{p}" for p in ALL_POPS]
    for pop in ALL_POPS:
        data_af[f"FST_{pop}"] = data_af.apply(
            lambda x, p=pop: calculate_fst(x["EAF"], x[p]), axis=1
        )

    mean_fst = data_af[headers].mean().dropna()
    if mean_fst.empty:
        raise InputError("No ancestry panel comparison yielded a defined Fst.")
    _write_fst_section(
        log, mean_fst, SUPER_POPS, "Superpopulation (mean Fst):"
    )
    _write_fst_section(
        log, mean_fst, SUB_POPS, "Population (mean Fst):"
    )

    for pops, label in ((SUPER_POPS, "superpopulation"), (SUB_POPS, "population")):
        scores = _mean_fst_section(mean_fst, pops)
        if not scores.empty:
            log.write(f"  -Closest {label}: {scores.idxmin().split('_')[1]}")

    closest_ancestry = mean_fst.idxmin()
    return closest_ancestry.split("_")[1]
