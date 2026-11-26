"""L2 ops: HapMap3 variant selection (by rsID, else CHR:POS of a build; alleles optionally matched)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.frames import to_pandas
from gwaslab_agent.common.log import Log
from gwaslab_agent.reference.hapmap3 import _get_hapmap_full_polars
from gwaslab_agent.schema.dtypes import categorical_safe_str

_POS_FACTOR = 10_000_000_000


def _reference(build: str, *, match_allele: bool) -> pd.DataFrame:
    return to_pandas(_get_hapmap_full_polars(build, include_alleles=match_allele))


def _first_match(reference: pd.Series, values: pd.Series) -> np.ndarray:
    """Row of ``reference`` holding the first copy of each value (``-1`` when absent)."""
    first = reference.drop_duplicates()
    pos = pd.Index(first).get_indexer(values)
    return np.where(pos >= 0, first.index.to_numpy()[np.maximum(pos, 0)], -1)


def _hapmap3_index(sumstats: pd.DataFrame, *, build: str, match_allele: bool, log: Log) -> tuple[np.ndarray, pd.DataFrame]:
    """Row of the HapMap3 reference matching each variant (``-1`` when none).

    A variant is matched by rsID; a variant with a missing rsID (or a table without rsID)
    is matched by CHR:POS of ``build`` when CHR and POS are present.
    """
    if str(build) not in ("19", "38"):
        raise InputError(f"HapMap3 lists exist for builds 19 and 38, not {build!r}", hint_op="qc.set_build")
    log.write(" -Loading HapMap3 variants from built-in datasets...")
    ref = _reference(str(build), match_allele=match_allele).reset_index(drop=True)
    has_pos = "CHR" in sumstats.columns and "POS" in sumstats.columns
    if "rsID" not in sumstats.columns and not has_pos:
        raise InputError("matching HapMap3 needs rsID, or CHR and POS", hint_op="qc.fix_id")
    idx = np.full(len(sumstats), -1, dtype=np.int64)
    by_pos = np.ones(len(sumstats), dtype=bool)
    if "rsID" in sumstats.columns:
        log.write(" -rsID will be used for matching...")
        rsid = categorical_safe_str(sumstats["rsID"])
        by_pos = rsid.isna().to_numpy(dtype=bool)
        idx[~by_pos] = _first_match(ref["rsid"], rsid[~by_pos])
    if has_pos and by_pos.any():
        log.write(f" -CHR:POS (build {build}) will be used for matching {int(by_pos.sum())} variants"
                  + (" without rsID..." if "rsID" in sumstats.columns else "..."))
        from gwaslab_agent.ops.filter import chrom_as_number, pos_as_number

        ref_key = ref["CHR"].astype("int64") * _POS_FACTOR + ref["POS"].astype("int64")
        rows = sumstats.loc[by_pos]
        key = (chrom_as_number(rows["CHR"]) * _POS_FACTOR + pos_as_number(rows["POS"])).fillna(-1).astype("int64")
        idx[by_pos] = _first_match(ref_key, key)
    log.write(f" -Variants found in HapMap3: {int((idx >= 0).sum())}")
    if match_allele:
        if "EA" not in sumstats.columns or "NEA" not in sumstats.columns:
            raise InputError("matching HapMap3 alleles needs EA and NEA", hint_op="qc.fix_allele")
        found = idx >= 0
        a1 = np.full(len(sumstats), "", dtype=object)
        a2 = np.full(len(sumstats), "", dtype=object)
        a1[found] = ref["A1"].to_numpy()[idx[found]]
        a2[found] = ref["A2"].to_numpy()[idx[found]]
        ea = categorical_safe_str(sumstats["EA"]).fillna("").to_numpy(dtype=object)
        nea = categorical_safe_str(sumstats["NEA"]).fillna("").to_numpy(dtype=object)
        matched = ((ea == a1) & (nea == a2)) | ((ea == a2) & (nea == a1))
        log.write(f" -Removed {int((found & ~matched).sum())} variants with unmatched alleles")
        idx = np.where(found & matched, idx, -1)
    return idx, ref


def hapmap3_mask(sumstats: pd.DataFrame, *, build: str, match_allele: bool = True, log: Log) -> np.ndarray:
    """Return a boolean array marking HapMap3 variants.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with rsID, or CHR and POS. Variants are matched by rsID; a
        variant whose rsID is missing (per row) is matched by CHR:POS instead.
    build : str
        Genome build of CHR:POS, ``"19"`` or ``"38"``.
    match_allele : bool
        Also require EA/NEA to match the HapMap3 alleles (either order).
    log : Log
        Log to write to.

    Returns
    -------
    np.ndarray
        Boolean mask aligned with the rows of ``sumstats``.
    """
    idx, _ = _hapmap3_index(sumstats, build=build, match_allele=match_allele, log=log)
    return idx >= 0


def get_hapmap3(sumstats: pd.DataFrame, *, build: str, match_allele: bool = True, log: Log) -> pd.DataFrame:
    """Keep HapMap3 variants and add their rsID when the sumstats have none.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with rsID, or CHR and POS. Variants are matched by rsID; a
        variant whose rsID is missing (per row) is matched by CHR:POS instead.
    build : str
        Genome build of CHR:POS, ``"19"`` or ``"38"``.
    match_allele : bool
        Also require EA/NEA to match the HapMap3 alleles (either order).
    log : Log
        Log to write to.

    Returns
    -------
    pd.DataFrame
        HapMap3 variants, with an ``rsID`` column taken from HapMap3 when it was missing.
    """
    idx, ref = _hapmap3_index(sumstats, build=build, match_allele=match_allele, log=log)
    found = idx >= 0
    out = sumstats.loc[found]
    if "rsID" not in out.columns:
        out = out.assign(rsID=ref["rsid"].to_numpy()[idx[found]])
    return out
