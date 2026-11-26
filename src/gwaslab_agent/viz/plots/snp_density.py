"""SNP density (Brisbane) plot (L3): number of neighbouring variants of each variant along the genome.

Replaces v4 ``_mqqplot(mode="b")``. The density is ``DENSITY`` when present, else
counted within ``window_kb`` (``prepare.density.snp_density``). Same scatter, chromosome
tones and genome axis (``coords.GenomeCoord``) as the Manhattan plot.
"""

from __future__ import annotations

from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords import GenomeCoord
from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layers.scatter import scatter as scatter_layer
from gwaslab_agent.viz.layout.compose import Stack, compose
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.prepare.density import snp_density
from gwaslab_agent.viz.prepare.variants import plottable, significance
from gwaslab_agent.viz.themes import Style, genome_wide, ordered_colors, resolve_style, style_context

ASPECT = 0.4


def plot_snp_density(
    sumstats: pd.DataFrame,
    *,
    window_kb: float = 100,
    sig_level: Optional[float] = None,
    species: Optional[str] = None,
    style: Union[str, Style] = "gwaslab",
    style_overrides: Optional[Dict[str, Any]] = None,
    log: Optional[Log] = None,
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
    species : str, optional
        Chromosome map for text ``CHR`` and tick names; human by default.
    style, style_overrides
        Theme and dotted style keys.

    Returns
    -------
    matplotlib.figure.Figure
    """
    if log is None:
        log = Log()
    log.write(" -Creating SNP density plot...")
    data = sumstats
    if sig_level is not None:
        data = sumstats.loc[(significance(sumstats, op_name="viz.plot_snp_density")
                             >= -np.log10(sig_level)).to_numpy()]
        log.write(f" -Variants with P < {sig_level}: {len(data)}")
    density = snp_density(data, window_kb, species=species)
    rows = plottable(data, y=density, species=species, columns=[], op_name="viz.plot_snp_density")
    rows.log_to(log)
    if rows.frame.empty:
        raise InputError("viz.plot_snp_density: no variant with valid CHR and POS to plot", hint_op="qc.basic_check")
    # the axis covers every chromosome of the input, not only those with significant variants
    axis_frames = [rows.frame]
    if sig_level is not None:
        axis_frames.append(plottable(sumstats, y=pd.Series(0.0, index=sumstats.index), species=species,
                                     columns=[], dedup=False, op_name="viz.plot_snp_density").frame)
    coord = GenomeCoord.from_frames(*axis_frames, species=species)
    pts = coord.place(rows.frame)
    log.write(f" -Mean density: {pts['y'].mean():.2f} variants per {window_kb} kb; max {pts['y'].max():.0f}")

    def draw(ax, st):
        dn = st.section("density")
        if dn["color_by_density"]:
            # density levels light to dark in the theme's ordered colours (v4 density_color)
            levels = int(dn["levels"])
            edges = np.quantile(pts["y"], np.linspace(0, 1, levels + 1)[1:-1]) if len(pts) else []
            shaded = pts.assign(level=np.searchsorted(np.unique(edges), pts["y"], side="right").astype("int64"))
            scatter_layer(ax, shaded.sort_values("y"), st.section("scatter"), colors=ordered_colors(st, levels),
                          hue="level")
        else:
            scatter_layer(ax, pts.sort_values("y"), st.section("scatter"), colors=st["chromosome.colors"], hue="tone")
        th = st.section("thresholds")
        guides = {"mean": float(pts["y"].mean()), "median": float(pts["y"].median())}
        for name in ("mean", "median"):
            if dn[f"{name}_line"]:
                reference_lines(ax, None, {**th, "linestyle": th["suggestive_linestyle" if name == "median"
                                                                   else "linestyle"]}, y=[guides[name]])
        if st["axes.ylim"] is not None:
            ax.set_ylim(*st["axes.ylim"])
        else:
            ax.set_ylim(0, max(float(pts["y"].max()), 1.0) * 1.05)

    with style_context(genome_wide(resolve_style(style, style_overrides))) as st:
        fig, _ = compose(Stack([Panel(draw=draw, ylabel=f"Variants within {window_kb:g} kb", aspect=ASPECT)], coord),
                         st)
    return fig
