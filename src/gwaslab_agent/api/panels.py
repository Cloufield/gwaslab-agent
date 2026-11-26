"""Panel layouts for ``gl.plot_panels`` (ARCHITECTURE.md §3 L3 viz, rule 8): YAML/dict ->
panels of prepared layer data.

A layout names layers registered in :mod:`gwaslab_agent.viz.layers`::

    region: "7:126253550-128253550"          # optional; the op's region= wins
    figure: {width: double, height: 120}      # optional: figure.* style keys
    style: gwaslab                            # optional theme; the op's style= wins
    style_overrides: {"tracks.color": "#000000"}
    variants: [127000000]                     # optional: vertical lines on every panel
    panels:
      - title: Genes                          # y-axis label
        heading: Gene models                  # optional title at the panel's top left
        height_ratio: 1
        layers:
          - {layer: feature_track, file: genes.gtf.gz}
      - layers: [{layer: signal_track, file: atac.bw, ylabel: ATAC}]
      - layers: [{layer: arcs, file: loops.bedpe, score: score}]
      - layers: [{layer: chromatin, files: [E098.bed.gz], labels: [E098]}]
      - layers: [{layer: ld_block, vcf: ref.vcf.gz, data: sumstats, highlight: [rs123]}]
      - layers: [{layer: signal_track, data: ag_rna, track: 0}]   # objects from data=

Each layer entry is turned into ``LayerCall``\\ s by the loader registered for its layer
name (:func:`register_panel_loader`); loaders read files through ``gwaslab_agent.io`` and
prepare data through ``gwaslab_agent.viz.prepare``. A layer without a loader receives
``data`` (a name looked up in the op's ``data=`` mapping, or the object itself) and the
remaining keys as content arguments, so layers registered later (``scatter``, ``ld``,
``genes``) plug in by name; a loader for them may be added with ``register_panel_loader``.

A panel may instead be a whole panel of a registered *kind* (``gwaslab_agent.viz.panels``)::

    region: "7:126253550-128253550"
    panels:
      - {kind: regional, data: t2d, ld_vcf: ref.vcf.gz, title: T2D}
      - {kind: regional, data: bmi, title: BMI}
      - {kind: genes}                          # gtf: optional; the build's annotation by default
      - {layers: [{layer: signal_track, file: atac.bw}]}

Every layer with a loader is also a kind of the same name: ``{kind: ld_block, vcf: ...}`` is
``{layers: [{layer: ld_block, vcf: ...}]}`` (a triangle panel defaults to height ratio 3).
``{kind: alphagenome, data: bundle}`` (or ``ag_spec:``) draws one panel per predicted track.

Without a region, ``kind: association`` panels stack genome-wide Manhattan panels on one
chromosome axis. ``SumstatsMulti.plot_stacked`` is this layout generated in code.

Relative paths are resolved against the layout file's directory.
"""

from __future__ import annotations

from gwaslab_agent.io.formats.tabular import read_delimited

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd
import yaml

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.layout.panel import LayerCall, Panel
from gwaslab_agent.viz.plots.panels import default_height_ratio
from gwaslab_agent.viz.prepare.tracks import contact_matrix

RegionTuple = Tuple[int, int, int]

LAYOUT_KEYS = ("region", "figure", "style", "style_overrides", "variants", "panels")
PANEL_KEYS = ("layers", "title", "heading", "height_ratio")
#: A panel is either ``{layers: [...]}`` or a whole panel of a registered kind ``{kind: ...}``
#: (``gwaslab_agent.viz.panels``: association, regional, genes, pip).
KIND_KEY = "kind"
FIGURE_KEYS = ("width", "height", "aspect", "height_ratios")


@dataclass
class LayoutContext:
    """What a loader needs besides its layer entry."""

    region: Optional[RegionTuple]
    data: Mapping[str, Any] = field(default_factory=dict)
    base_dir: Path = Path(".")
    build: Optional[str] = None
    log: Log = field(default_factory=Log)
    verbose: bool = True

    def path(self, value: Union[str, Path]) -> str:
        p = Path(value).expanduser()
        return str(p if p.is_absolute() else self.base_dir / p)

    def resolve_data(self, value: Any, layer: str) -> Any:
        """``data:`` of an entry: a name in the op's ``data=`` mapping, or the object itself."""
        if isinstance(value, str):
            if value not in self.data:
                known = ", ".join(sorted(self.data)) or "none given"
                raise UsageError(f"layer {layer!r}: data {value!r} is not in plot_panels(data=...); "
                                 f"names: {known}")
            value = self.data[value]
        from gwaslab_agent.sumstats.sumstats import Sumstats

        return value.data if isinstance(value, Sumstats) else value

    def species(self) -> Optional[str]:
        """Species of the first Sumstats in ``data`` (chromosome names); human otherwise."""
        from gwaslab_agent.sumstats.sumstats import Sumstats

        for value in self.data.values():
            if isinstance(value, Sumstats):
                return value.meta["gwaslab"].get("species")
        return None


Loader = Callable[[Dict[str, Any], LayoutContext], List[LayerCall]]
_LOADERS: Dict[str, Loader] = {}


def register_panel_loader(layer: str) -> Callable[[Loader], Loader]:
    """Register the loader turning a layout entry ``{layer: <layer>, ...}`` into LayerCalls."""

    def deco(fn: Loader) -> Loader:
        _LOADERS[layer] = fn
        return fn

    return deco


def _section(layer: str) -> str:
    from gwaslab_agent.viz.plots.panels import layer_section

    return layer_section(layer)


def _take(entry: Dict[str, Any], layer: str, allowed: Sequence[str]) -> Dict[str, Any]:
    extra = sorted(set(entry) - set(allowed) - {"layer", "section"})
    if extra:
        raise UsageError(f"layer {layer!r}: unknown key(s) {', '.join(extra)}; allowed: {', '.join(allowed)}")
    return entry


def _call(layer: str, data: Any, entry: Dict[str, Any], **kwargs: Any) -> LayerCall:
    return LayerCall(layer, data, entry.get("section") or _section(layer), kwargs)


# --------------------------------------------------------------------------- loaders

def _alphagenome_bundle(entry: Dict[str, Any], ctx: LayoutContext) -> Any:
    """``ag_spec`` entries: fetch the bundle through gwaslab-alphagenome."""
    try:
        import gwaslab_alphagenome as glag
    except ImportError as e:
        raise ImportError("a layout entry uses ag_spec but gwaslab-alphagenome is not installed; "
                          "pip install gwaslab-alphagenome") from e
    ctx.log.write(" -Fetching an AlphaGenome bundle (extract_batch)...", verbose=ctx.verbose)
    variant_context = entry.get("variant_context")
    if isinstance(variant_context, str):
        variant_context = ctx.data.get(variant_context, variant_context)
    build = entry.get("build") or ctx.build
    if build is None:
        raise UsageError("a layout entry with ag_spec needs build: (or a Sumstats of known build in data)")
    return glag.extract_batch(region=ctx.region, specs=[entry["ag_spec"]], variant_context=variant_context,
                              build=str(build))[0]


def _bundle(entry: Dict[str, Any], ctx: LayoutContext, layer: str) -> Any:
    if entry.get("ag_spec") is not None:
        return _alphagenome_bundle(entry, ctx)
    return ctx.resolve_data(entry["data"], layer)


@register_panel_loader("feature_track")
def _load_features(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    from gwaslab_agent.io.formats.tracks import read_track
    from gwaslab_agent.viz.prepare.tracks import features_table, track_features

    _take(entry, "feature_track", ("file", "data", "format", "name_column", "feature_type", "highlight",
                                   "labels", "ylabel"))
    if entry.get("file") is not None:
        track = read_track(ctx.path(entry["file"]), ctx.region, file_format=entry.get("format"),
                           species=ctx.species(), log=ctx.log)
        table = track_features(track, ctx.region, name_column=entry.get("name_column"),
                               feature_type=entry.get("feature_type") or "gene",
                               highlight_positions=entry.get("highlight"), species=ctx.species())
    elif entry.get("data") is not None:  # a table name, start, end[, strand]
        table = features_table(ctx.resolve_data(entry["data"], "feature_track"),
                               highlight_positions=entry.get("highlight"))
    else:
        raise UsageError("layer 'feature_track' needs file: (GTF/BED/bigBed) or data:")
    return [_call("feature_track", table, entry, labels=entry.get("labels", True), ylabel=entry.get("ylabel"))]


@register_panel_loader("signal_track")
def _load_signal(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    from gwaslab_agent.io.formats.tracks import read_track
    from gwaslab_agent.viz.prepare.bundles import OverlayBundle, TrackBundle
    from gwaslab_agent.viz.prepare.tracks import bundle_signal, overlay_signal, track_signal

    _take(entry, "signal_track", ("file", "format", "data", "ag_spec", "variant_context", "build",
                                  "track", "ylabel"))
    if entry.get("file") is not None:
        track = read_track(ctx.path(entry["file"]), ctx.region, file_format=entry.get("format") or "bigwig",
                           species=ctx.species(), log=ctx.log)
        if track.format != "bigwig":
            raise UsageError(f"layer 'signal_track' draws bigWig files; {entry['file']} is {track.format} "
                             "(use feature_track)")
        signal = track_signal(track, ctx.region)
        ylabel = entry.get("ylabel")
    elif entry.get("data") is not None or entry.get("ag_spec") is not None:
        bundle = _bundle(entry, ctx, "signal_track")
        index = int(entry.get("track", 0))
        if isinstance(bundle, OverlayBundle):
            signal = overlay_signal(bundle, index, ctx.region)
            meta = next(iter(bundle.tracks.values())).metadata
        elif isinstance(bundle, TrackBundle):
            signal = bundle_signal(bundle, index, ctx.region)
            meta = bundle.metadata
        elif isinstance(bundle, pd.DataFrame):
            signal, meta = bundle, None
        else:
            raise UsageError(f"layer 'signal_track': data must be a TrackBundle, OverlayBundle or a table "
                             f"(x, value); got {type(bundle).__name__}")
        ylabel = entry.get("ylabel") or (str(meta.iloc[index]["name"]) if meta is not None else None)
    else:
        raise UsageError("layer 'signal_track' needs file: (bigWig), data: or ag_spec:")
    return [_call("signal_track", signal, entry, ylabel=ylabel)]


@register_panel_loader("arcs")
def _load_arcs(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    from gwaslab_agent.io.formats.tracks import read_arcs
    from gwaslab_agent.viz.prepare.tracks import AUTO_SCORE, arcs_table, junction_arcs

    _take(entry, "arcs", ("file", "data", "ag_spec", "variant_context", "build", "score", "min_score",
                          "max_arcs", "strand"))
    if entry.get("file") is not None:
        bedpe = read_arcs(ctx.path(entry["file"]), log=ctx.log)
        table = arcs_table(bedpe, ctx.region, score_col=entry.get("score", AUTO_SCORE), min_score=entry.get("min_score"),
                           max_arcs=entry.get("max_arcs"), species=ctx.species())
    elif entry.get("data") is not None or entry.get("ag_spec") is not None:
        bundle = _bundle(entry, ctx, "arcs")
        if isinstance(bundle, pd.DataFrame):
            table = arcs_table(bundle, ctx.region, score_col=entry.get("score", AUTO_SCORE),
                               min_score=entry.get("min_score"), max_arcs=entry.get("max_arcs"),
                               species=ctx.species())
        else:  # JunctionBundle
            table = junction_arcs(bundle, strand=entry.get("strand"), region=ctx.region)
    else:
        raise UsageError("layer 'arcs' needs file: (BEDPE), data: or ag_spec:")
    ctx.log.write(f" -Arcs in region: {len(table)}", verbose=ctx.verbose)
    return [_call("arcs", table, entry)]


@register_panel_loader("chromatin")
def _load_chromatin(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    from gwaslab_agent.io.formats.tracks import read_chromatin_states
    from gwaslab_agent.viz.prepare.tracks import chromatin_rows

    _take(entry, "chromatin", ("files", "labels"))
    files = entry.get("files")
    if not files:
        raise UsageError("layer 'chromatin' needs files: (Roadmap 15-state BED files)")
    files = [files] if isinstance(files, (str, Path)) else list(files)
    labels = entry.get("labels") or [Path(f).name.split("_")[0] for f in files]
    if len(labels) != len(files):
        raise UsageError(f"layer 'chromatin': {len(labels)} labels for {len(files)} files")
    samples = [read_chromatin_states(ctx.path(f), ctx.region, log=ctx.log) for f in files]
    return [_call("chromatin", chromatin_rows(samples, ctx.region), entry, labels=list(labels))]


@register_panel_loader("ld_block")
def _load_ld_block(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    _take(entry, "ld_block", ("vcf", "data", "highlight"))
    if not entry.get("vcf"):
        raise UsageError("layer 'ld_block' needs vcf: (reference panel)")
    sumstats = ctx.resolve_data(entry.get("data", "sumstats"), "ld_block")
    from gwaslab_agent.sumstats.viz_data import ld_block_for_region

    block = ld_block_for_region(sumstats, ctx.path(entry["vcf"]), ctx.region, highlight=entry.get("highlight"),
                                species=ctx.species(), log=ctx.log, verbose=ctx.verbose)
    return [LayerCall("ld_block", block, entry.get("section") or "ld"),
            LayerCall("ld_block_positions", block, "ld_block")]


@register_panel_loader("contact_map")
def _load_contact(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    _take(entry, "contact_map", ("data", "ag_spec", "variant_context", "build", "track"))
    if entry.get("data") is None and entry.get("ag_spec") is None:
        raise UsageError("layer 'contact_map' needs data: (a ContactBundle) or ag_spec:")
    bundle = _bundle(entry, ctx, "contact_map")
    return [_call("contact_map", contact_matrix(bundle, int(entry.get("track", 0)), ctx.region), entry)]


@register_panel_loader("variant_lines")
def _load_variant_lines(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    _take(entry, "variant_lines", ("positions",))
    return [_call("variant_lines", [float(p) for p in entry.get("positions") or []], entry)]


def _generic(entry: Dict[str, Any], ctx: LayoutContext) -> List[LayerCall]:
    """Layers without a loader: ``data`` resolved, other keys passed as content arguments."""
    from gwaslab_agent.viz.layers import get_layer

    name = entry["layer"]
    get_layer(name)  # UsageError listing the registered layers
    kwargs = {k: v for k, v in entry.items() if k not in ("layer", "section", "data")}
    data = ctx.resolve_data(entry["data"], name) if "data" in entry else None
    return [LayerCall(name, data, entry.get("section") or _section(name), kwargs)]


# --------------------------------------------------------------------------- layout

def read_layout(layout: Union[str, Path, Mapping[str, Any]]) -> Tuple[Dict[str, Any], Path]:
    """Layout mapping and the directory relative paths resolve against."""
    if isinstance(layout, Mapping):
        return dict(layout), Path(".")
    path = Path(layout)
    if not path.exists():
        raise UsageError(f"layout file not found: {path}")
    with open(path, encoding="utf-8") as f:
        spec = yaml.safe_load(f) or {}
    if not isinstance(spec, dict):
        raise UsageError(f"{path}: a layout is a mapping with a 'panels' list")
    return spec, path.resolve().parent


def check_layout(spec: Mapping[str, Any]) -> None:
    extra = sorted(set(spec) - set(LAYOUT_KEYS))
    if extra:
        raise UsageError(f"layout: unknown key(s) {', '.join(extra)}; allowed: {', '.join(LAYOUT_KEYS)}")
    panels = spec.get("panels")
    if not isinstance(panels, list) or not panels:
        raise UsageError("layout: 'panels' must be a non-empty list of {layers: [...]} entries")
    for i, panel in enumerate(panels, 1):
        if isinstance(panel, Mapping) and KIND_KEY in panel:
            from gwaslab_agent.viz.panels import check_entry

            if "layers" in panel:
                raise UsageError(f"layout: panel {i} has both 'kind' and 'layers'; use one")
            if not _is_layer_kind(panel[KIND_KEY]):  # layer kinds: their loader checks the keys
                check_entry(panel[KIND_KEY], panel)
            continue
        if not isinstance(panel, Mapping) or not isinstance(panel.get("layers"), list) or not panel["layers"]:
            raise UsageError(f"layout: panel {i} needs a non-empty 'layers' list or a 'kind'")
        extra = sorted(set(panel) - set(PANEL_KEYS))
        if extra:
            raise UsageError(f"layout: panel {i}: unknown key(s) {', '.join(extra)}; "
                             f"allowed: {', '.join(PANEL_KEYS)}")
        for entry in panel["layers"]:
            if not isinstance(entry, Mapping) or "layer" not in entry:
                raise UsageError(f"layout: panel {i}: each layer is a mapping with a 'layer' name")
    extra = sorted(set(spec.get("figure") or {}) - set(FIGURE_KEYS))
    if extra:
        raise UsageError(f"layout: figure: unknown key(s) {', '.join(extra)}; allowed: {', '.join(FIGURE_KEYS)}")
    from gwaslab_agent.viz.themes import validate_value

    for key, value in (spec.get("figure") or {}).items():
        if key != "height_ratios":
            validate_value(f"figure.{key}", value, where="layout figure")


def figure_overrides(spec: Mapping[str, Any]) -> Dict[str, Any]:
    """``figure:`` keys of a layout as ``figure.*`` style overrides (height_ratios excluded)."""
    return {f"figure.{k}": v for k, v in (spec.get("figure") or {}).items() if k != "height_ratios"}


def _is_layer_kind(kind: str) -> bool:
    """A layer loader used as ``kind:`` (panel kinds of ``gwaslab_agent.viz.panels`` win)."""
    from gwaslab_agent.viz.panels import list_panels

    return kind in _LOADERS and kind not in list_panels()


def _kind_entry(pspec: Mapping[str, Any], ctx: LayoutContext, ratio: Optional[float]) -> Dict[str, Any]:
    """A ``{kind: ...}`` panel with files read and data names resolved (in-memory entry)."""
    entry = dict(pspec)
    kind = entry[KIND_KEY]
    if kind == "alphagenome" and entry.get("ag_spec") is not None:
        if ctx.region is None:
            raise UsageError("layout: panel kind 'alphagenome' needs a region")
        entry["data"] = _alphagenome_bundle(entry, ctx)
    if "data" in entry:
        name = entry["data"]
        entry["data"] = ctx.resolve_data(name, kind)
        entry.setdefault("name", entry.get("title") or (name if isinstance(name, str) else None))
    if kind == "association" and ctx.region is not None:
        raise UsageError("layout: panel kind 'association' is genome-wide; with a region use kind 'regional'")
    if kind in ("regional", "genes", "pip", "alphagenome") and ctx.region is None:
        raise UsageError(f"layout: panel kind {kind!r} needs a region")
    if entry.get("ld_vcf") is not None:
        from gwaslab_agent.io.formats.regional import read_vcf_region

        entry["genotypes"] = read_vcf_region(ctx.path(entry.pop("ld_vcf")), ctx.region, species=ctx.species(),
                                             log=ctx.log)
    if kind == "regional" and not isinstance(entry.get("recombination"), pd.DataFrame):
        from gwaslab_agent.sumstats.viz_data import region_recombination

        entry["recombination"] = (region_recombination(ctx.region, ctx.build, log=ctx.log, verbose=ctx.verbose)
                                  if entry.get("recombination", True) else None)
    if kind == "genes":
        from gwaslab_agent.sumstats.viz_data import region_genes

        gtf = entry.pop("gtf", None)
        entry["genes"] = region_genes(ctx.region, ctx.path(gtf) if gtf else None, ctx.build, log=ctx.log,
                                      verbose=ctx.verbose, species=ctx.species())
        if entry["genes"] is None:
            raise UsageError("layout: panel kind 'genes' needs gtf: or a known genome build")
    if kind == "pip" and entry.get("pipcs") is None:
        raise UsageError("layout: panel kind 'pip' needs pipcs: a PIP / credible-set table")
    if kind == "pip" and not isinstance(entry.get("pipcs"), pd.DataFrame):
        value = entry["pipcs"]
        entry["pipcs"] = (ctx.resolve_data(value, kind) if isinstance(value, str) and value in ctx.data
                          else read_delimited(ctx.path(value), sep="\t"))
    if ratio is not None and "height_ratio" not in entry:
        entry["height_ratio"] = float(ratio)
    return entry


def build_panels(spec: Mapping[str, Any], ctx: LayoutContext) -> Tuple[List[Any], List[Optional[str]]]:
    """Panels (with loaded, prepared data) and their titles.

    A ``layers`` panel becomes a :class:`Panel`; a ``kind`` panel becomes an in-memory
    entry for ``gwaslab_agent.viz.panels.kinds.build_stack`` (files read, data names resolved).
    """
    check_layout(spec)
    ratios = (spec.get("figure") or {}).get("height_ratios")
    if ratios is not None and len(ratios) != len(spec["panels"]):
        raise UsageError(f"layout: figure.height_ratios has {len(ratios)} values for {len(spec['panels'])} panels")
    if ctx.region is None and any(KIND_KEY not in p for p in spec["panels"]):
        raise UsageError("a region is required for track panels, e.g. region='7:126253550-128253550' "
                         "(only 'kind: association' panels are genome-wide)")
    panels, titles = [], []
    for i, pspec in enumerate(spec["panels"]):
        if KIND_KEY in pspec and not _is_layer_kind(pspec[KIND_KEY]):
            ctx.log.write(f" -Panel {i + 1}: kind {pspec[KIND_KEY]}", verbose=ctx.verbose)
            panels.append(_kind_entry(pspec, ctx, ratios[i] if ratios is not None else None))
            titles.append(pspec.get("title"))
            continue
        if KIND_KEY in pspec:  # a layer named as a kind: a one-layer panel
            layer = {k: v for k, v in pspec.items() if k not in (KIND_KEY, "title", "heading", "height_ratio")}
            pspec = {**{k: pspec[k] for k in ("title", "heading", "height_ratio") if k in pspec},
                     "layers": [{"layer": pspec[KIND_KEY], **layer}]}
        calls: List[LayerCall] = []
        for entry in pspec["layers"]:
            entry = dict(entry)
            loader = _LOADERS.get(entry["layer"], _generic)
            ctx.log.write(f" -Panel {i + 1}: layer {entry['layer']}", verbose=ctx.verbose)
            calls.extend(loader(entry, ctx))
        ratio = pspec.get("height_ratio", ratios[i] if ratios is not None else default_height_ratio(calls))
        panels.append(Panel(layers=calls, height_ratio=float(ratio), heading=pspec.get("heading")))
        titles.append(pspec.get("title"))
    return panels, titles


def list_panel_loaders() -> List[str]:
    return sorted(_LOADERS)


def list_panel_kinds() -> List[str]:
    """Panel kinds a layout may use as ``kind:``: ``gwaslab_agent.viz.panels.register_panel`` kinds
    and every layer with a loader (a one-layer panel)."""
    from gwaslab_agent.viz.panels import list_panels

    return sorted(set(list_panels()) | set(_LOADERS))


__all__ = [
    "LayoutContext", "build_panels", "check_layout", "contact_matrix", "figure_overrides",
    "list_panel_kinds", "list_panel_loaders", "read_layout", "register_panel_loader",
]
