"""Op-layer data for plots (ARCHITECTURE.md §3 L3 viz rule 3): statistics and file reads a
plot needs, done before ``gwaslab.viz`` draws. Used by the ``Sumstats`` plot ops and by
``gl.plot_panels`` (``gwaslab.api.panels``).
"""

from __future__ import annotations

from typing import Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError, UsageError
from gwaslab.common.log import Log

RegionTuple = Tuple[int, int, int]


def ld_block_for_region(sumstats: pd.DataFrame, vcf: str, region: RegionTuple, *,
                        highlight: Optional[Sequence[str]] = None, species: Optional[str] = None,
                        log: Log, verbose: bool = True):
    """Compute LD of ``region`` from ``vcf`` and lay it out for the ``ld_block`` layers."""
    from gwaslab.ops.filter import filter_region
    from gwaslab.ops.ld import get_ld_matrix_from_vcf
    from gwaslab.schema.region import format_region
    from gwaslab.viz.prepare.ld_block import ld_block_data

    missing = [c for c in ("CHR", "POS", "EA", "NEA") if c not in sumstats.columns]
    if missing:
        raise InputError(f"an LD block needs column(s) {', '.join(missing)} in the sumstats")
    text = format_region(*region)
    matched, ld = get_ld_matrix_from_vcf(sumstats, vcf_path=vcf, region=text, species=species, log=log)
    with log.muted():
        in_region = filter_region(sumstats, region=text, species=species, log=log)
    if np.size(ld) == 0 or len(in_region) == 0:
        raise UsageError(f"no variants of {text} were found in {vcf}")
    return ld_block_data(in_region, matched, ld, xspan=(region[1], region[2]), highlight=highlight)
