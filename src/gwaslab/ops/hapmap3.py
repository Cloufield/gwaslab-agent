"""L2 ops: HapMap3 variant selection (by rsID, else CHR:POS of a build; alleles optionally matched)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab.common.decorators import with_logging
from gwaslab.common.errors import InputError
from gwaslab.common.frames import to_pandas
from gwaslab.common.log import Log
from gwaslab.reference.hapmap3 import _get_hapmap_full_polars
from gwaslab.schema.dtypes import categorical_safe_str

_POS_FACTOR = 10_000_000_000


def _reference(build: str, *, match_allele: bool) -> pd.DataFrame:
    return to_pandas(_get_hapmap_full_polars(build, include_alleles=match_allele))


def _hapmap3_index(sumstats: pd.DataFrame, *, build: str, match_allele: bool, log: Log,
                   verbose: bool) -> tuple[np.ndarray, pd.DataFrame]:
    """Row of the HapMap3 reference matching each variant (``-1`` when none)."""
    if str(build) not in ("19", "38"):
        raise InputError(f"HapMap3 lists exist for builds 19 and 38, not {build!r}", hint_op="qc.set_build")
    log.write(" -Loading HapMap3 variants from built-in datasets...", verbose=verbose)
    ref = _reference(str(build), match_allele=match_allele)
    if "rsID" in sumstats.columns:
        log.write(" -rsID will be used for matching...", verbose=verbose)
        ref = ref.drop_duplicates(subset="rsid").reset_index(drop=True)
        idx = pd.Index(ref["rsid"]).get_indexer(categorical_safe_str(sumstats["rsID"]))
    elif "CHR" in sumstats.columns and "POS" in sumstats.columns:
        log.write(f" -CHR:POS (build {build}) will be used for matching...", verbose=verbose)
        from gwaslab.ops.filter import chrom_as_number, pos_as_number

        ref_key = ref["CHR"].astype("int64") * _POS_FACTOR + ref["POS"].astype("int64")
        keep = ~ref_key.duplicated()
        ref = ref.loc[keep].reset_index(drop=True)
        ref_key = ref_key.loc[keep].reset_index(drop=True)
        chrom = chrom_as_number(sumstats["CHR"])
        pos = pos_as_number(sumstats["POS"])
        key = (chrom * _POS_FACTOR + pos).fillna(-1).astype("int64")
        idx = pd.Index(ref_key).get_indexer(key)
    else:
        raise InputError("matching HapMap3 needs rsID, or CHR and POS", hint_op="qc.fix_id")
    log.write(f" -Variants found in HapMap3: {int((idx >= 0).sum())}", verbose=verbose)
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
        log.write(f" -Removed {int((found & ~matched).sum())} variants with unmatched alleles", verbose=verbose)
        idx = np.where(found & matched, idx, -1)
    return idx, ref


def hapmap3_mask(sumstats: pd.DataFrame, *, build: str, match_allele: bool = True, log: Log,
                 verbose: bool = True) -> np.ndarray:
    """Return a boolean array marking HapMap3 variants.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with rsID, or CHR and POS.
    build : str
        Genome build of CHR:POS, ``"19"`` or ``"38"``.
    match_allele : bool
        Also require EA/NEA to match the HapMap3 alleles (either order).
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    np.ndarray
        Boolean mask aligned with the rows of ``sumstats``.
    """
    idx, _ = _hapmap3_index(sumstats, build=build, match_allele=match_allele, log=log, verbose=verbose)
    return idx >= 0


@with_logging("extract HapMap3 variants", "extracting HapMap3 variants")
def get_hapmap3(sumstats: pd.DataFrame, *, build: str, match_allele: bool = True, log: Log,
                verbose: bool = True) -> pd.DataFrame:
    """Keep HapMap3 variants and add their rsID when the sumstats have none.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with rsID, or CHR and POS.
    build : str
        Genome build of CHR:POS, ``"19"`` or ``"38"``.
    match_allele : bool
        Also require EA/NEA to match the HapMap3 alleles (either order).
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    pd.DataFrame
        HapMap3 variants, with an ``rsID`` column taken from HapMap3 when it was missing.
    """
    idx, ref = _hapmap3_index(sumstats, build=build, match_allele=match_allele, log=log, verbose=verbose)
    found = idx >= 0
    out = sumstats.loc[found]
    if "rsID" not in out.columns:
        out = out.assign(rsID=ref["rsid"].to_numpy()[idx[found]])
    return out
