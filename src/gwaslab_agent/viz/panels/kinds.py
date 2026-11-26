"""Panel kinds and the stack builder shared by ``plot_stacked`` and ``gl.plot_panels`` layouts.

A layout entry ``{kind: <name>, ...}`` asks for a whole panel; this module registers the
built-in kinds (in-memory inputs only: the op reads files and passes objects):

- ``association`` — one study's genome-wide -log10(P) panel (layouts without a region),
  optionally with its QQ panel beside it (``qq: true``);
- ``regional`` — one study's LD-coloured panel in the region;
- ``genes`` — gene track, genes at any lead variant of the figure highlighted;
- ``pip`` — fine-mapping PIPs coloured by credible set;
- ``alphagenome`` — one panel per track of a predicted-track bundle
  (:mod:`gwaslab_agent.viz.panels.alphagenome`).

A kind may build several panels (a list); they are drawn in order.

:func:`build_stack` turns a list of entries (and ready :class:`Panel` objects, e.g. YAML
track panels) into a :class:`~gwaslab_agent.viz.layout.compose.Stack`: it first collects the
plottable rows of every association study, so all genome-wide panels share one
``GenomeCoord``. Regional panels add their leads to the figure-wide lead lines. Panels
with LD share a key when their ordered leads match.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.coords import GenomeCoord, RegionCoord
from gwaslab_agent.viz.layout.compose import Stack
from gwaslab_agent.viz.layout.genome_axis import MLOG10P_LABEL
from gwaslab_agent.viz.layout.panel import Panel
from gwaslab_agent.viz.panels import check_entry, get_panel, register_panel
from gwaslab_agent.viz.panels.association import manhattan_panel, prepare_manhattan, study_rows, y_limits
from gwaslab_agent.viz.panels.qq import prepare_qq, qq_panel
from gwaslab_agent.viz.panels.regional import (PIP_RATIO, STUDY_RATIO, check_leads, gene_track, gene_track_ratio, has_ld,
                                         has_missing_ld, lead_colors, lead_markers, lead_marks, lead_positions,
                                         lead_scores, lead_signature, pip_panel, region_labels, regional_panel)
from gwaslab_agent.viz.themes import Style

RegionTuple = Tuple[int, int, int]


@dataclass
class StackContext:
    """State shared by the panels of one figure while they are built."""

    style: Style
    region: Optional[RegionTuple] = None
    species: Optional[str] = None
    build: Optional[str] = None
    log: Log = field(default_factory=Log)
    coord: Any = None
    leads: List[float] = field(default_factory=list)
    lead_colors: List[Optional[str]] = field(default_factory=list)
    lead_markers: List[Optional[str]] = field(default_factory=list)
    lead_scores: List[float] = field(default_factory=list)
    recombination_label_done: bool = False
    rows: Dict[int, Any] = field(default_factory=dict)
    qq_xmax: float = 0.0


def _ylabel(entry: Mapping[str, Any]) -> str:
    title = entry.get("title") or entry.get("name")
    return f"{title}\n{MLOG10P_LABEL}" if title else MLOG10P_LABEL


def _name(entry: Mapping[str, Any]) -> str:
    return str(entry.get("name") or entry.get("title") or "study")


# --------------------------------------------------------------------------- kinds

@register_panel("association", params={
    "data": "sumstats (name in plot_panels(data=...))",
    "sig_level": "significance line and lead threshold (P scale; 5e-8)",
    "suggestive_level": "second line (P scale)",
    "anno": "column labelling the lead variants (GENENAME: nearest gene; CHR:POS: position)",
    "anno_set": "variant IDs labelled instead of the lead variants",
    "anno_alias": "variant ID -> label text",
    "window_kb": "distance separating two loci when finding leads (500)",
    "highlight": "variant IDs whose loci are highlighted",
    "qq": "draw the study's QQ plot beside the panel, on the same y range (false)",
}, doc="genome-wide -log10(P) panel of one study (layouts without a region)")
def _build_association(entry: Dict[str, Any], ctx: StackContext) -> Panel:
    if ctx.region is not None:
        raise UsageError("panel kind 'association' is genome-wide; in a layout with a region use kind 'regional'")
    df = entry["data"]
    data = prepare_manhattan(df, ctx.style, sig_level=entry.get("sig_level", 5e-8), anno=entry.get("anno"),
                             anno_set=entry.get("anno_set"), anno_alias=entry.get("anno_alias"),
                             window_kb=entry.get("window_kb", 500), highlight=entry.get("highlight"),
                             coord=ctx.coord, rows=ctx.rows.get(id(df)), build=ctx.build, species=ctx.species,
                             log=ctx.log, op_name="viz.plot_stacked")
    sig_level = entry.get("sig_level", 5e-8)
    qq = prepare_qq(df, ctx.style, species=ctx.species, op_name="viz.plot_stacked") if entry.get("qq") else None
    ylim = None
    if qq is not None:
        ctx.log.write(f" -Lambda GC ({_name(entry)}): {qq.lambda_gc:.4f}")
        ctx.qq_xmax = max(ctx.qq_xmax, qq.max_expected)
        ylim = y_limits(ctx.style, max(data.ymax, qq.max_observed), sig_level)  # one y range per row
    panel = manhattan_panel(data, sig_level=sig_level, suggestive_level=entry.get("suggestive_level"), ylim=ylim,
                            ylabel=_ylabel(entry), height_ratio=entry.get("height_ratio", STUDY_RATIO))
    if qq is not None:
        # the QQ panels of a figure share x: the largest expected -log10(P) of all studies
        panel.side = qq_panel(qq, ylim=ylim, show_ylabel=False, xmax=lambda: ctx.qq_xmax)
    return panel


@register_panel("regional", params={
    "data": "sumstats (name in plot_panels(data=...))",
    "lead": "list of lead variant IDs (r² references); the most significant variant by default. "
            "Several leads: each variant takes the colour of the lead it is in highest LD with",
    "ld_vcf": "reference VCF for r² with the lead",
    "sig_level": "significance line (P scale; 5e-8)",
    "anno": "column labelling the lead and highlighted variants (CHR:POS: position)",
    "anno_set": "variant IDs labelled instead of the lead and highlighted variants",
    "anno_alias": "variant ID -> label text",
    "highlight": "variant IDs to mark",
    "recombination": "recombination rate on a twin axis: true (layouts: the build's HapMap map, default) "
                     "or a POS/RATE table (recombination_table)",
}, doc="LD-coloured association panel of one study in the region")
def _build_regional(entry: Dict[str, Any], ctx: StackContext) -> Panel:
    if ctx.region is None:
        raise UsageError("panel kind 'regional' needs a region")
    window = _region_window(entry, ctx)
    positions = lead_positions(window).tolist()
    ctx.leads.extend(positions)
    ctx.lead_colors.extend(lead_colors(window, ctx.style) or [None] * len(positions))
    ctx.lead_markers.extend(lead_markers(window, ctx.style) or [None] * len(positions))
    ctx.lead_scores.extend(lead_scores(window))
    rec = entry.get("recombination")
    rec = rec if isinstance(rec, pd.DataFrame) else None
    # one recombination axis title, beside the top regional panel
    rec_label = rec is not None and not ctx.recombination_label_done
    ctx.recombination_label_done |= rec_label
    labels = region_labels(window, anno=entry.get("anno"), anno_set=entry.get("anno_set"),
                           anno_alias=entry.get("anno_alias"), max_rows=int(ctx.style["labels.max"]), log=ctx.log,
                           op_name="viz.plot_stacked")
    return regional_panel(window, sig_level=entry.get("sig_level", 5e-8), labels=labels,
                          legend="_legend_show_missing" in entry, legend_show_missing=entry.get("_legend_show_missing"),
                          ylabel=_ylabel(entry), height_ratio=entry.get("height_ratio", STUDY_RATIO),
                          recombination=rec, recombination_ylabel=rec_label)


def _region_window(entry: Dict[str, Any], ctx: StackContext) -> pd.DataFrame:
    from gwaslab_agent.viz.prepare.region import region_panel

    window = entry.get("_window")
    if window is not None:
        return window
    check_leads(entry.get("lead"), ctx.style, op_name=f"viz.plot_stacked (study {_name(entry)})")
    try:
        window = region_panel(entry["data"], ctx.region, lead=entry.get("lead"), genotypes=entry.get("genotypes"),
                              highlight=entry.get("highlight"), species=ctx.species, log=ctx.log)
    except InputError as err:
        raise InputError(f"study {_name(entry)}: {err.message}", hint_op=err.hint_op,
                         hint_command=err.hint_command) from err
    n_r2 = int(np.isfinite(window["R2"]).sum()) - 1
    ctx.log.write(f" -Study {_name(entry)}: {len(window)} variants in the region; with r2: {n_r2}")
    return window


@register_panel("genes", params={
    "gtf": "GTF file (default: the build's GENCODE/Ensembl annotation)",
}, doc="gene track; genes at a lead variant of the figure highlighted")
def _build_genes(entry: Dict[str, Any], ctx: StackContext) -> Panel:
    if ctx.region is None:
        raise UsageError("panel kind 'genes' needs a region")
    table = entry["genes"]
    window = (ctx.region[1], ctx.region[2])
    # rows (and so the height) do not depend on the leads; the highlight is set at draw time,
    # when every regional panel has added its lead
    rows = gene_track(table, window, [], ctx.style)

    def draw(ax, style):
        from gwaslab_agent.viz.layers.genes import genes as genes_layer

        track = gene_track(table, window, ctx.leads, style, lead_colors=ctx.lead_colors,
                           lead_scores=ctx.lead_scores)
        genes_layer(ax, track, style.section("genes"), window=window)

    return Panel(draw=draw, height_ratio=entry.get("height_ratio", gene_track_ratio(rows, ctx.style)))


@register_panel("pip", params={
    "pipcs": "PIP / credible-set table (CHR, POS, PIP, CREDIBLE_SET_INDEX)",
}, doc="fine-mapping PIPs coloured by credible set")
def _build_pip(entry: Dict[str, Any], ctx: StackContext) -> Panel:
    from gwaslab_agent.viz.prepare.credible_sets import pip_points

    if ctx.region is None:
        raise UsageError("panel kind 'pip' needs a region")
    # credible sets take the colour and marker of their lead (read when drawn: every
    # regional panel has added its leads by then, whatever the panel order)
    return pip_panel(pip_points(entry["pipcs"], region=ctx.region)[0],
                     height_ratio=entry.get("height_ratio", PIP_RATIO),
                     title=entry.get("title"),
                     leads=lambda: list(zip(ctx.leads, ctx.lead_colors, ctx.lead_markers)))


# --------------------------------------------------------------------------- stack

Item = Union[Panel, Mapping[str, Any]]


def _assign_ld_keys(entries: Sequence[dict[str, Any]]) -> None:
    """Assign keys to regional entries with usable LD after preparing their windows."""
    if not entries:
        return
    windows = [entry["_window"] for entry in entries]
    signature = lead_signature(windows[0])
    if signature is not None and all(lead_signature(window) == signature for window in windows[1:]):
        entries[0]["_legend_show_missing"] = any(has_missing_ld(window) for window in windows)
        return
    for entry, window in zip(entries, windows, strict=True):
        entry["_legend_show_missing"] = has_missing_ld(window)


#: Input each built-in kind cannot do without, and what it is.
_REQUIRED = {
    "association": ("data", "sumstats (a name in plot_panels(data=...))"),
    "regional": ("data", "sumstats (a name in plot_panels(data=...))"),
    "pip": ("pipcs", "a PIP / credible-set table (CHR, POS, PIP, CREDIBLE_SET_INDEX)"),
}


def _check_inputs(entry: Mapping[str, Any]) -> None:
    """:class:`UsageError` when a kind entry lacks its required input (:data:`_REQUIRED`)."""
    key, what = _REQUIRED.get(entry["kind"], (None, None))
    if key is not None and entry.get(key) is None:
        raise UsageError(f"layout: panel kind {entry['kind']!r} needs {key}: {what}")


def build_stack(items: Sequence[Item], ctx: StackContext, *, aspect: Optional[float] = None,
                extra_marks=None) -> Stack:
    """Panels of ``items`` (ready ``Panel`` objects or ``{kind: ...}`` entries) on one coordinate.

    Parameters
    ----------
    items : sequence
        ``Panel`` (YAML track panels) or kind entries with in-memory values (``data`` a
        DataFrame, ``genotypes``, ``genes``, ``pipcs`` tables).
    ctx : StackContext
        Region (``None``: genome-wide), species, style, log.
    aspect : float, optional
        Figure aspect; ``Stack.aspect``.
    extra_marks : callable, optional
        More figure-wide lines (``variants:`` of a layout), drawn after the lead lines.
    """
    items = [i if isinstance(i, Panel) else dict(i) for i in items]
    entries = [i for i in items if not isinstance(i, Panel)]
    for e in entries:
        get_panel(e["kind"])
        _check_inputs(e)
    if ctx.region is None:
        frames = []
        for e in entries:
            if e["kind"] == "association":
                df = e["data"]
                if id(df) not in ctx.rows:
                    ctx.log.write(f" -Study {_name(e)}:")
                    ctx.rows[id(df)] = study_rows(df, species=ctx.species, log=ctx.log, op_name="viz.plot_stacked")
                frames.append(ctx.rows[id(df)].frame)
        ctx.coord = GenomeCoord.from_frames(*frames, species=ctx.species)
    else:
        ctx.coord = RegionCoord.of(ctx.region, ctx.species)
        ld_entries = []
        for e in entries:
            if e["kind"] == "regional":
                e["_window"] = _region_window(e, ctx)
                if has_ld(e["_window"]):
                    ld_entries.append(e)
        _assign_ld_keys(ld_entries)
    panels = []
    for item in items:
        if isinstance(item, Panel):
            panels.append(item)
            continue
        heading = item.pop("heading", None)
        built = get_panel(item["kind"]).build(item, ctx)
        built = built if isinstance(built, list) else [built]
        if heading and built:  # a kind that expands into several panels: heading on the first
            built[0] = replace(built[0], heading=heading)
        panels.extend(built)

    leads, colors = list(ctx.leads), list(ctx.lead_colors)

    def marks(ax):
        if leads:
            lead_marks(leads, ctx.style, colors)(ax)
        if extra_marks is not None:
            extra_marks(ax)

    return Stack(panels, ctx.coord, aspect=aspect, marks=marks if (leads or extra_marks) else None)


# --------------------------------------------------------------------------- per-study values

#: Keys a ``per_study`` entry may set in genome-wide multi-study figures (Miami, stacked).
PER_STUDY_GENOME = ("anno", "anno_set", "anno_alias", "highlight", "sig_level", "suggestive_level", "window_kb")
#: Genome-wide stacked figures may also choose per study whether a QQ panel sits beside it.
PER_STUDY_STACKED = PER_STUDY_GENOME + ("qq",)
#: Keys a ``per_study`` entry may set in regional stacked figures.
PER_STUDY_REGIONAL = ("anno", "anno_set", "anno_alias", "highlight", "sig_level", "lead")


def per_study_values(names: Sequence[str], shared: Mapping[str, Any],
                     per_study: Optional[Mapping[str, Mapping[str, Any]]], allowed: Sequence[str],
                     op_name: str) -> List[Dict[str, Any]]:
    """One dict per study: the ``shared`` values with that study's ``per_study`` entry on top.

    ``per_study`` maps study names to ``{key: value}`` for keys in ``allowed`` (e.g.
    ``{"BMI": {"anno_set": ["rs1"], "highlight": ["rs2"]}}``); unknown studies or keys
    are an error.
    """
    per_study = dict(per_study or {})
    unknown = sorted(set(per_study) - set(names))
    if unknown:
        raise UsageError(f"{op_name}: per_study has unknown studies {unknown}; studies: {', '.join(names)}")
    out = []
    for name in names:
        entry = dict(per_study.get(name) or {})
        bad = sorted(set(entry) - set(allowed))
        if bad:
            raise UsageError(f"{op_name}: per_study[{name!r}] has keys {bad} that cannot differ by study; "
                             f"allowed: {', '.join(allowed)}")
        out.append({**shared, **entry})
    return out


from gwaslab_agent.viz.panels import alphagenome  # noqa: E402,F401  (registers kind 'alphagenome')

__all__ = ["PER_STUDY_GENOME", "PER_STUDY_REGIONAL", "PER_STUDY_STACKED", "StackContext", "build_stack", "check_entry",
           "per_study_values"]
