"""Panel kind ``alphagenome``: a predicted-track bundle as one panel per track.

The bundle types are in :mod:`gwaslab_agent.viz.prepare.bundles` (the gwaslab-alphagenome wrapper
builds them; a layout may also fetch one with ``ag_spec:``). Each track becomes a panel on
the figure's region:

- ``TrackBundle`` — the signal of each track;
- ``OverlayBundle`` (variant effect) — REF and ALT on one axis (``tracks.series_colors``,
  legend) and, with ``difference``, a panel of ALT − REF under it; a line marks the variant;
- ``ContactBundle`` — the contact triangle of each map (height ratio 3);
- ``JunctionBundle`` — splice-junction arcs per strand, arc height = junction value.

Y-axis titles are horizontal, up to three lines from the track metadata: biosample, ontology
CURIE, assay (the ``name`` when the metadata has none of them).
"""

from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional, Sequence

import pandas as pd

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.layout.panel import TRIANGLE_RATIO, Panel
from gwaslab_agent.viz.panels import register_panel
from gwaslab_agent.viz.prepare.bundles import ContactBundle, JunctionBundle, OverlayBundle, TrackBundle
from gwaslab_agent.viz.prepare.tracks import bundle_signal, contact_matrix, junction_arcs, overlay_signal

#: Series name of the ALT − REF panel of a variant-effect bundle.
DIFFERENCE = "ALT − REF"


def _part(value: Any) -> Optional[str]:
    if value is None or (not isinstance(value, str) and pd.isna(value)):
        return None
    text = str(value).strip()
    return text if text and text not in (".", "nan", "None") else None


def track_label(row: Mapping[str, Any]) -> str:
    """Y-axis title of one track: biosample, ontology CURIE and assay, one per line.

    The assay is ``Assay title`` / ``assay``, else ``name`` without the CURIE or biosample
    prefix; a track with none of these is titled by its ``name``.
    """
    biosample, curie = _part(row.get("biosample_name")), _part(row.get("ontology_curie"))
    assay = _part(row.get("Assay title")) or _part(row.get("assay"))
    name = _part(row.get("name")) or ""
    if assay is None and name:
        rest = name
        for prefix in (curie, _part(row.get("gtex_tissue")), biosample):
            if prefix and rest.lower().startswith(prefix.lower()):
                rest = rest[len(prefix):].strip()
        assay = _part(rest)
    lines = [p for p in (biosample, curie, assay) if p]
    return "\n".join(lines) if lines else name


def _titled(panel: Panel, title: str, style_key: str = "tracks.fontsize") -> Panel:
    """``panel`` with a horizontal y-axis title right of its ticks (set after the layers)."""
    def draw(ax, style):
        ax.set_ylabel(title, rotation=0, ha="right", va="center", fontsize=style[style_key])

    panel.draw = draw
    return panel


def _indices(entry: Mapping[str, Any], n: int) -> List[int]:
    tracks = entry.get("tracks")
    if tracks is None:
        return list(range(n))
    tracks = [tracks] if isinstance(tracks, int) else list(tracks)
    bad = [t for t in tracks if not 0 <= int(t) < n]
    if bad:
        raise UsageError(f"panel kind 'alphagenome': tracks {bad} out of range; the bundle has {n} tracks")
    return [int(t) for t in tracks]


def _overlay_panels(bundle: OverlayBundle, entry, region, ratio) -> List[Panel]:
    first = next(iter(bundle.tracks.values()))
    marks = [float(bundle.variant_pos)] if bundle.variant_pos is not None else []
    panels: List[Panel] = []
    for i in _indices(entry, first.num_tracks):
        label = track_label(first.metadata.iloc[i])
        both = overlay_signal(bundle, i, region)
        panels.append(_titled(Panel(height_ratio=ratio).add("signal_track", both, "tracks")
                              .add("variant_lines", marks, "tracks"), label))
        if entry.get("difference", True):
            ref, alt = (both.loc[both["series"] == s].set_index("x")["value"] for s in both["series"].unique()[:2])
            diff = (alt - ref).dropna().reset_index().assign(series="")
            panels.append(_titled(Panel(height_ratio=ratio).add("signal_track", diff, "tracks")
                                  .add("variant_lines", marks, "tracks"), f"{label}\n{DIFFERENCE}"))
    return panels


@register_panel("alphagenome", params={
    "data": "TrackBundle, OverlayBundle, ContactBundle or JunctionBundle (name in plot_panels(data=...))",
    "ag_spec": "fetch the bundle with gwaslab-alphagenome (layouts only)",
    "variant_context": "variant for ag_spec (layouts only)",
    "build": "genome build for ag_spec (layouts only)",
    "tracks": "track indices to draw (all by default)",
    "difference": "variant-effect bundles: add an ALT − REF panel under each track (true)",
    "strand": "junction bundles: one strand (+ or -) instead of both",
}, doc="one panel per track of a predicted-track bundle (AlphaGenome)")
def _build_alphagenome(entry: Dict[str, Any], ctx) -> List[Panel]:
    if ctx.region is None:
        raise UsageError("panel kind 'alphagenome' needs a region")
    bundle, region = entry.get("data"), ctx.region
    ratio = float(entry.get("height_ratio", 1.0))
    if isinstance(bundle, OverlayBundle):
        return _overlay_panels(bundle, entry, region, ratio)
    if isinstance(bundle, TrackBundle):
        return [_titled(Panel(height_ratio=ratio).add("signal_track", bundle_signal(bundle, i, region), "tracks"),
                        track_label(bundle.metadata.iloc[i]))
                for i in _indices(entry, bundle.num_tracks)]
    if isinstance(bundle, ContactBundle):
        return [_titled(Panel(height_ratio=float(entry.get("height_ratio", TRIANGLE_RATIO)), marks=False)
                        .add("contact_map", contact_matrix(bundle, i, region), "contact"),
                        track_label(bundle.metadata.iloc[i]))
                for i in _indices(entry, bundle.num_tracks)]
    if isinstance(bundle, JunctionBundle):
        strands: Sequence[str] = [entry["strand"]] if entry.get("strand") else list(bundle.strands)
        title = track_label(bundle.metadata.iloc[0]) if len(bundle.metadata) else "junctions"
        return [_titled(Panel(height_ratio=ratio).add("arcs", junction_arcs(bundle, strand=s, region=region), "arcs"),
                        f"{title} ({s})")
                for s in strands]
    raise UsageError("panel kind 'alphagenome': data must be a TrackBundle, OverlayBundle, ContactBundle or "
                     f"JunctionBundle; got {type(bundle).__name__}")


__all__ = ["DIFFERENCE", "track_label"]
