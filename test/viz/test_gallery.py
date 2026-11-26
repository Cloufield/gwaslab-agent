"""The Gallery shows every kind of figure: each figure op, panel kind and layer at least once.

``examples/7_visualization/gallery.yaml`` lists the figures; ``gallery.py page`` writes
docs/Gallery.md from it.
"""

import importlib.util
import re
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "7_visualization"
IMAGES = ROOT / "docs" / "images" / "viz"


def _gallery():
    spec = importlib.util.spec_from_file_location("gallery", EXAMPLES / "gallery.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def manifest():
    return _gallery().load()


@pytest.fixture(scope="module")
def figures(manifest):
    return _gallery().figures(manifest)


def test_every_figure_op_is_shown(figures):
    from gwaslab_agent.common.registry import OP_ATTR, iter_ops
    from gwaslab_agent_cli.dev import _owners

    ops = {fn.__name__ for _, fn in iter_ops(_owners()) if getattr(getattr(fn, OP_ATTR), "output", None) == "figure"}
    shown = {f["op"] for f in figures if "op" in f}
    assert all(f.get("op") or f.get("layers") for f in figures)
    assert not ops - shown, f"figure ops missing from gallery.yaml: {sorted(ops - shown)}"
    assert not shown - ops, f"unknown ops in gallery.yaml: {sorted(shown - ops)}"
    full = [f for f in figures if f.get("full_example")]
    assert Counter(f["op"] for f in full) == {name: 1 for name in ops}
    for f in full:
        assert not f.get("hidden"), f["image"]
        guide = ROOT / "docs" / f["guide"].split("#", 1)[0]
        content = guide.read_text()
        assert f'{f["image"]}.png' in content, guide
        assert f["code"] in content, guide


def test_every_panel_kind_and_layer_is_shown(figures):
    from importlib import import_module

    from gwaslab_agent.viz.layers import list_layers
    from gwaslab_agent.viz.panels import list_panels

    for module in ("gwaslab_agent.viz.panels.kinds", "gwaslab_agent.viz.panels.alphagenome"):  # register their kinds
        import_module(module)
    kinds = {k for f in figures for k in f.get("kinds", [])}
    layers = {name for f in figures for name in f.get("layers", [])}
    assert not set(list_panels()) - kinds, f"panel kinds missing: {sorted(set(list_panels()) - kinds)}"
    assert not kinds - set(list_panels()), f"unknown kinds: {sorted(kinds - set(list_panels()))}"
    assert not set(list_layers()) - layers, f"layers missing: {sorted(set(list_layers()) - layers)}"
    assert not layers - set(list_layers()), f"unknown layers: {sorted(layers - set(list_layers()))}"


def test_images_and_code_exist(figures):
    names = [f["image"] for f in figures]
    assert len(names) == len(set(names)), "an image is listed twice"
    on_disk = {p.stem for p in IMAGES.glob("*.png")}
    gallery = _gallery()
    for f in figures:
        assert (ROOT / "docs" / gallery.image_path(f)).is_file(), f["image"]
    assert not on_disk - set(names), f"rendered but not in the gallery: {sorted(on_disk - set(names))}"
    for f in figures:
        assert f.get("about") and f.get("method"), f"{f['image']}: needs about and method"
        script, snippet = gallery.snippet_path(f["code"]).split(":")
        text = (ROOT / script).read_text()
        assert f"# --8<-- [start:{snippet}]" in text, f"{f['image']}: no snippet {f['code']}"
        assert re.search(r"\bdef \w+", text) or ("op" in f and f["op"] in text)
        for ref in f.get("setup", []):
            setup_script, setup_snippet = ref.split(":")
            assert f"# --8<-- [start:{setup_snippet}]" in (EXAMPLES / setup_script).read_text(), ref


def test_gallery_page_is_up_to_date(manifest):
    gallery = _gallery()
    assert gallery.PAGE.read_text() == gallery.render_page(manifest), \
        "docs/Gallery.md is stale: python examples/7_visualization/gallery.py page"
