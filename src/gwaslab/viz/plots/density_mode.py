import numpy as np
import pandas as pd

from gwaslab.common.log import Log
from gwaslab.viz.plots.density import _process_density


def b_mode_setup(sumstats, mode, bwindowsizekb, chrom, pos, log=Log(), verbose=True):
    sumstats, bmean, bmedian = _process_density(
        sumstats=sumstats,
        mode=mode,
        bwindowsizekb=bwindowsizekb,
        chrom=chrom,
        pos=pos,
        verbose=verbose,
        log=log,
    )
    return sumstats, bmean, bmedian


def b_scaled_threshold(anno_sig_level):
    return anno_sig_level

