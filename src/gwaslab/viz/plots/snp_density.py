"""SNP density (Brisbane) plot (L3): number of neighbouring variants of each variant along the genome.

Replaces v4 ``_mqqplot(mode="b")``. The density is ``DENSITY`` when present, else
counted within ``window_kb`` (``prepare.density.snp_density``). Same scatter, chromosome
tones and genome axis as the Manhattan plot.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd

from gwaslab.common.errors import InputError
from gwaslab.common.log import Log
from gwaslab.viz.layers.scatter import scatter as scatter_layer
from gwaslab.viz.layout.figure import make_figure
from gwaslab.viz.layout.genome_axis import genome_axis
from gwaslab.viz.prepare.density import snp_density
from gwaslab.viz.prepare.genome import chromosome_spans
from gwaslab.viz.prepare.manhattan import genome_points, mlog10p
from gwaslab.viz.themes import Style, resolve_style, style_context

ASPECT = 0.4


def plot_snp_density(
    sumstats: pd.DataFrame,
    *,
    window_kb: float = 100,
    sig_level: Optional[float] = None,
    style: Union[str, Style] = "academic",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
    verbose: bool = True,
):
    """Brisbane plot of one study.

    Parameters
    ----------
    sumstats : DataFrame
        ``CHR``, ``POS`` (and ``DENSITY``, used as is); ``MLOG10P``/``P`` when
        ``sig_level`` is given.
    window_kb : float
        Window on each side of a variant in which variants are counted.
    sig_level : float, optional
        Count and draw only variants with P below this level (e.g. the lead variants of
        many studies are given as is with ``None``).
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write("Start to create SNP density plot...", verbose=verbose)
    data = sumstats
    if sig_level is not None:
        data = sumstats.loc[(mlog10p(sumstats, op_name="viz.plot_snp_density") >= -np.log10(sig_level)).to_numpy()]
        log.write(f" -Variants with P < {sig_level}: {len(data)}", verbose=verbose)
    density = snp_density(data, window_kb)
    pts = genome_points(data, y=density)
    if pts.empty:
        raise InputError("viz.plot_snp_density: no variant with valid CHR and POS to plot", hint_op="qc.basic_check")
    log.write(f" -Mean density: {pts['y'].mean():.2f} variants per {window_kb} kb; max {pts['y'].max():.0f}",
              verbose=verbose)
    with style_context(resolve_style(style, style_overrides)) as st:
        fig, (ax,) = make_figure(st, aspect=ASPECT)
        scatter_layer(ax, pts.sort_values("y"), st.section("scatter"), colors=st["chromosome.colors"], hue="tone")
        genome_axis(ax, chromosome_spans(pts["CHR"], pts["x"]), fontsize=st["font.size"])
        if st["axes.ylim"] is not None:
            ax.set_ylim(*st["axes.ylim"])
        else:
            ax.set_ylim(0, max(float(pts["y"].max()), 1.0) * 1.05)
        ax.set_ylabel(f"Variants within {window_kb:g} kb")
    log.write("Finished creating SNP density plot.", verbose=verbose)
    return fig
