"""L2 ops: signal density (number of variants within a window around each variant)."""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd

from gwaslab.algorithm.density.signal import density_all_variants, density_from_signals
from gwaslab.common.decorators import with_logging
from gwaslab.common.log import Log


@with_logging("calculate signal DENSITY", "calculating signal DENSITY")
def get_density(
    sumstats: pd.DataFrame,
    *,
    window_kb: int = 100,
    sig_sumstats: Optional[pd.DataFrame] = None,
    log: Log,
    verbose: bool = True,
) -> pd.DataFrame:
    """Add DENSITY: the number of variants within ``window_kb`` of each variant.

    Parameters
    ----------
    sumstats : pd.DataFrame
        Summary statistics with CHR and POS.
    window_kb : int
        Window in kb on each side of a variant.
    sig_sumstats : pd.DataFrame, optional
        Signals (CHR, POS). When given, DENSITY counts the signals within the window of each
        variant instead of all variants.
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.

    Returns
    -------
    pd.DataFrame
        The input sorted by CHR and POS (new RangeIndex) with DENSITY added.
    """
    wsize = window_kb * 1000
    data = sumstats.sort_values(["CHR", "POS"], ignore_index=True)
    data = data.assign(POS=pd.to_numeric(data["POS"], errors="coerce"))
    valid = data["CHR"].notna() & data["POS"].notna()
    if sig_sumstats is not None:
        densities = pd.Series(0, index=data.index, dtype="Int32")
        signals = sig_sumstats.assign(POS=pd.to_numeric(sig_sumstats["POS"], errors="coerce"))
        signals = signals.loc[signals["CHR"].notna() & signals["POS"].notna()]
        for chrom, sig_chr in signals.groupby("CHR", sort=False):
            on_chr = (data["CHR"] == chrom) & valid
            if not on_chr.any():
                continue
            densities.loc[on_chr] = density_from_signals(
                data.loc[on_chr, "POS"].to_numpy(), sig_chr["POS"].to_numpy(), wsize
            )
    else:
        densities = pd.Series(pd.NA, index=data.index, dtype="Int32")
        for _, chr_data in data.loc[valid].groupby("CHR", sort=False):
            densities.loc[chr_data.index] = density_all_variants(chr_data["POS"].to_numpy(), wsize)
    data = data.assign(DENSITY=densities)

    density = data["DENSITY"].dropna()
    if density.empty:
        log.write(" -No variants with a valid position.", verbose=verbose)
        return data
    id_col = "SNPID" if "SNPID" in data.columns else ("rsID" if "rsID" in data.columns else None)
    max_id = data.loc[density.idxmax(), id_col] if id_col is not None else "NA"
    sd = density.std() if len(density) > 1 else 0.0
    log.write(f" -Mean : {density.mean():.3f} signals per {window_kb} kb", verbose=verbose)
    log.write(f" -SD : {sd:.3f}", verbose=verbose)
    log.write(f" -Median : {density.median():.3f} signals per {window_kb} kb", verbose=verbose)
    log.write(f" -Max : {density.max()} signals per {window_kb} kb at variant {max_id}", verbose=verbose)
    return data
