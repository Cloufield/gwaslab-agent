"""LD block layers: the rotated r2 triangle (``ld_block``, section ``ld``), the variant
positions joined to their triangle cells (``ld_block_positions``, section ``ld_block``) and
a rotated contact map (``contact_map``, section ``contact``).

All three draw in genomic x (bp), so an LD block or a contact map stacks under other
panels of a region. Data comes from :mod:`gwaslab.viz.prepare.ld_block`.
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np

from gwaslab.viz.layers import register_layer
from gwaslab.viz.prepare.ld_block import (
    LDBlock,
    ld_block_frame,
    rank_edges,
    triangle_mesh,
    upper_triangle,
)


def ld_colormap(style_section: Dict[str, Any]):
    """Binned colormap + norm of the ``ld`` section (5 bins; NaN -> ``ld.missing_color``)."""
    from matplotlib.colors import BoundaryNorm, ListedColormap

    colors = list(style_section["colors"])
    cmap = ListedColormap(colors).with_extremes(under=style_section["missing_color"], over=colors[-1])
    norm = BoundaryNorm([0.0] + list(style_section["bins"]), ncolors=len(colors))
    return cmap, norm


@register_layer("ld_block")
def ld_block(ax, data: LDBlock, style_section: Dict[str, Any]) -> None:
    """Draw the upper triangle of ``data.r2`` as a downward 45-degree triangle.

    One equal-width cell per variant (rank order) across ``data.xspan``; colours are the
    r2 bins of the ``ld`` section, pairs without LD use ``ld.missing_color``.
    """
    bottom, _, top = ld_block_frame(data.xspan)
    ax.set_ylim(bottom, top)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    if data.n == 0:
        return
    U, V = triangle_mesh(rank_edges(data.n, data.xspan))
    values = np.where(np.isnan(data.r2), -1.0, data.r2)  # -1 -> "under" = missing colour
    cmap, norm = ld_colormap(style_section)
    ax.pcolormesh(U, V, upper_triangle(values), cmap=cmap, norm=norm, shading="flat",
                  rasterized=True, linewidth=0)


@register_layer("ld_block_positions")
def ld_block_positions(ax, data: LDBlock, style_section: Dict[str, Any]) -> None:
    """Variant positions on a baseline above the triangle, each joined to its diagonal cell."""
    from matplotlib.collections import LineCollection

    _, bar, top = ld_block_frame(data.xspan)
    if data.n == 0:
        return
    edges = rank_edges(data.n, data.xspan)
    centers = (edges[:-1] + edges[1:]) / 2.0
    ax.plot([data.xspan[0], data.xspan[1]], [bar, bar], color=style_section["position_color"],
            linewidth=style_section["position_linewidth"], solid_capstyle="butt")
    ticks = [[(p, bar), (p, top)] for p in data.pos]
    ax.add_collection(LineCollection(ticks, colors=style_section["position_color"],
                                     linewidths=style_section["position_linewidth"]))
    colors = [style_section["highlight_color"] if h else style_section["connector_color"] for h in data.highlight]
    order = np.argsort(data.highlight, kind="stable")  # highlighted on top
    links = [[(data.pos[i], bar), (centers[i], 0.0)] for i in order]
    ax.add_collection(LineCollection(links, colors=[colors[i] for i in order],
                                     linewidths=style_section["connector_linewidth"]))


@register_layer("contact_map")
def contact_map(ax, data: Dict[str, Any], style_section: Dict[str, Any]) -> None:
    """Draw a symmetric contact matrix as a downward 45-degree triangle in bp.

    ``data`` holds ``values`` (``n x n``) and ``edges`` (``n + 1`` bin edges in bp).
    Colours are ``contact.cmap`` between the matrix minimum and maximum.
    """
    import matplotlib

    values = np.asarray(data["values"], dtype=float)
    edges = np.asarray(data["edges"], dtype=float)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_ylim(-(edges[-1] - edges[0]) / 2.0, 0)
    if values.size == 0:
        return
    U, V = triangle_mesh(edges)
    finite = values[np.isfinite(values)]
    vmin, vmax = (float(finite.min()), float(finite.max())) if finite.size else (0.0, 1.0)
    ax.pcolormesh(U, V, upper_triangle(values), cmap=matplotlib.colormaps[style_section["cmap"]],
                  vmin=vmin, vmax=vmax, shading="flat", rasterized=True, linewidth=0)


# Style section each layer reads (plot_panels passes it when a layout names the layer).
ld_block.default_section = "ld"  # type: ignore[attr-defined]
ld_block_positions.default_section = "ld_block"  # type: ignore[attr-defined]
contact_map.default_section = "contact"  # type: ignore[attr-defined]
