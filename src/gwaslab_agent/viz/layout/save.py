"""Write a figure with the theme's output settings (ARCHITECTURE.md §3 L3 viz, "Visual style": Output).

Vector formats (pdf, svg, eps) keep text editable (``pdf.fonttype`` 42, ``svg.fonttype``
none); raster formats use ``save.dpi`` (600); white background and a tight bounding box
by default. Replaces v4 ``save_figure(fig, save, keyword, save_kwargs)`` and every
``save_kwargs`` / ``fig_kwargs`` parameter.
"""

from __future__ import annotations

from pathlib import Path
from typing import Union

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.themes import Style, resolve_style

VECTOR_FORMATS = ("pdf", "svg", "eps")
RASTER_FORMATS = ("png", "tiff", "jpg")
_ALIASES = {"tif": "tiff", "jpeg": "jpg"}


def output_format(out: Union[str, Path], style: Style, log=None) -> str:
    """Format from ``save.format`` or the file extension.

    ``save.format`` wins over the extension; when they differ, a warning goes to ``log``
    (a new :class:`~gwaslab_agent.common.log.Log` when omitted) and the file keeps its name."""
    fmt = style["save.format"]
    ext = Path(out).suffix.lower().lstrip(".")
    ext = _ALIASES.get(ext, ext)
    if fmt is None:
        fmt = ext
    elif ext and ext != fmt:
        from gwaslab_agent.common.log import Log

        (log or Log()).warning(f"save.format {fmt!r} overrides the extension of {Path(out).name}: "
                               f"the file is written as {fmt}")
    if fmt not in VECTOR_FORMATS + RASTER_FORMATS:
        raise UsageError(f"cannot save a figure as {fmt or 'a file without extension'!r} ({out}); "
                         f"use one of {', '.join(VECTOR_FORMATS + RASTER_FORMATS)}")
    return fmt


def _extra_artists(fig) -> list:
    # matplotlib's tight bbox counts an x-axis label only by its height, so a label
    # wider than its Axes (QQ panel, effect side panel) is cut at the figure edge
    return fig.get_default_bbox_extra_artists() + [
        label for ax in fig.axes for label in (ax.xaxis.label, ax.yaxis.label)
        if label.get_visible() and label.get_text()
    ]


def save_figure(fig, out: Union[str, Path], style: Union[Style, str, None] = None, log=None) -> Path:
    """Save ``fig`` to ``out`` using the style's ``save.*`` keys.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
    out : str or Path
        Output file; the format comes from ``save.format`` or the extension.
    style : Style or str, optional
        Resolved style or theme name; ``gwaslab`` when omitted.
    log : gwaslab_agent.common.log.Log, optional
        Receives the warning when ``save.format`` differs from the extension of ``out``.

    Returns
    -------
    Path
        The written file.
    """
    import matplotlib.pyplot as plt

    from gwaslab_agent.viz.layers.legend import arrange_all

    if not isinstance(style, Style):
        style = resolve_style(style if style is not None else "gwaslab")
    out = Path(out)
    fmt = output_format(out, style, log)
    out.parent.mkdir(parents=True, exist_ok=True)
    # the theme's rc params too: text keeps the generic family "sans-serif", resolved at
    # draw time, so saving outside the theme's context would fall back to DejaVu Sans
    rc = {
        **style.rc_params(),
        "pdf.fonttype": style["save.pdf_fonttype"],
        "ps.fonttype": style["save.pdf_fonttype"],
        "svg.fonttype": style["save.svg_fonttype"],
        "svg.hashsalt": "gwaslab",  # fixed element ids: the same figure gives the same file
    }
    kwargs = {
        "format": "jpeg" if fmt == "jpg" else fmt,
        "dpi": style["save.dpi"],
        "transparent": style["save.transparent"],
        "bbox_inches": "tight" if style["save.bbox"] == "tight" else None,
    }
    if not style["save.transparent"]:
        kwargs["facecolor"] = style["save.facecolor"]
    if fmt == "svg":
        kwargs["metadata"] = {"Date": None}
    elif fmt == "pdf":
        kwargs["metadata"] = {"CreationDate": None}
    with plt.rc_context(rc):
        arrange_all(fig, style)  # keys see the final axes (and the final fonts)
        if kwargs["bbox_inches"] == "tight":
            kwargs["bbox_extra_artists"] = _extra_artists(fig)
        fig.savefig(out, **kwargs)
    return out
