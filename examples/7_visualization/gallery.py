"""The Gallery page and a review report, both from ``gallery.yaml``.

    python examples/7_visualization/gallery.py page            # write docs/Gallery.md
    python examples/7_visualization/gallery.py page --check    # exit 1 when it is stale
    python examples/7_visualization/gallery.py review [REF]    # build/gallery-review/index.html

``review`` compares every image in docs/images/viz/ with the same file at ``REF`` (``HEAD``
by default): changed and new images first, old and new side by side, then every other
image as a contact sheet. Open the HTML file in a browser; it is not part of the docs.
"""

from __future__ import annotations

import html
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MANIFEST = HERE / "gallery.yaml"
PAGE = REPO / "docs" / "Gallery.md"
IMAGES = REPO / "docs" / "images" / "viz"
REVIEW = REPO / "build" / "gallery-review"


def load() -> Dict[str, Any]:
    import yaml

    return yaml.safe_load(MANIFEST.read_text())


def figures(manifest: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Every figure entry, with its section title under ``section``."""
    return [{**f, "section": s["title"]} for s in manifest["sections"] for f in s["figures"]]


def image_path(f: Dict[str, Any]) -> str:
    """Image path relative to docs, including figures supplied by the worked examples."""
    return f.get("asset", f"images/viz/{f['image']}.png")


def snippet_path(ref: str) -> str:
    """Resolve a gallery example or a downloadable script from the docs tree."""
    return ref if ref.startswith("docs/") else f"examples/7_visualization/{ref}"


def _shape(f: Dict[str, Any]) -> str:
    """``wide``, ``mid`` or ``tall`` from the PNG header, to size the figure on the page."""
    head = (REPO / "docs" / image_path(f)).read_bytes()[16:24]
    ratio = int.from_bytes(head[:4], "big") / int.from_bytes(head[4:], "big")
    return "wide" if ratio > 2 else "mid" if ratio > 1.2 else "tall"


def _shown(section: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Figures on the page; ``hidden: true`` keeps an image listed (other pages use it) but off the Gallery."""
    return [f for f in section["figures"] if not f.get("hidden")]


def _thumbs(section: Dict[str, Any]) -> List[str]:
    """One row group of the overview: a thumbnail per figure, linking to its entry."""
    links = [f"[![{f['caption']}]({image_path(f)}){{ loading=lazy }}"
             f"<span>{f['caption']}</span>](#{f['image']})" for f in _shown(section)]
    return ['<div class="gl-thumbs" markdown>', "", f"**{section['title']}**", "", *links, "", "</div>", ""]


def _entry(f: Dict[str, Any]) -> List[str]:
    """One figure: heading, call and guide, what it shows, the image, how it is drawn, the code."""
    meta = [f"`{name}`" for name in ([f["op"]] if "op" in f else f["layers"])] + ([f"`{f['detail']}`"] if f.get("detail") else [])
    if f.get("guide"):
        meta.append(f"[Guide]({f['guide']})")
    if f.get("illustrative"):
        meta.append("*illustrative data*")
    snippets = [*f.get("setup", []), f["code"]]
    return [f"### {f['caption']} {{ #{f['image']} }}", "",
            '<p class="gl-meta" markdown>' + " · ".join(meta) + "</p>", "",
            f["about"].strip(), "",
            f"![{f['caption']}]({image_path(f)}){{ .gl-fig .gl-{_shape(f)} loading=lazy }}", "",
            f"*How it is drawn.* {f['method'].strip()}", "",
            '??? example "Code"', "",
            "    ```python",
            *(f'    --8<-- "{snippet_path(snippet)}"' for snippet in snippets),
            "    ```", ""]


def render_page(manifest: Dict[str, Any]) -> str:
    lines = ["# Gallery", "",
             "<!-- Written by examples/7_visualization/gallery.py from gallery.yaml; do not edit. -->", "",
             manifest["intro"].strip(), ""]
    sections = [s for s in manifest["sections"] if _shown(s)]
    lines += ["## Full examples", "",
              "Each example combines compatible options in one figure. The guides show how to prepare the inputs.", "",
              "| Category | Plot |", "| --- | --- |"]
    for section in sections:
        links = [f"[{f['caption']}](#{f['image']})" for f in _shown(section) if f.get("full_example")]
        if links:
            lines.append(f"| {section['title']} | {' · '.join(links)} |")
    lines += ["", '<div class="gl-overview" markdown>', ""]
    for section in sections:
        lines += _thumbs(section)
    lines += ["</div>", ""]
    for section in sections:
        lines += [f"## {section['title']}", ""]
        for f in _shown(section):
            lines += _entry(f)
    return "\n".join(lines).rstrip() + "\n"


def page(check: bool = False) -> int:
    text = render_page(load())
    if check:
        stale = not PAGE.exists() or PAGE.read_text() != text
        print(f"{PAGE.relative_to(REPO)} is {'stale' if stale else 'up to date'}")
        return int(stale)
    PAGE.write_text(text)
    print(f"wrote {PAGE.relative_to(REPO)}")
    return 0


def _old_image(ref: str, path: Path) -> bytes:
    """Bytes of docs/images/viz/<name> at ``ref``; empty when it did not exist."""
    out = subprocess.run(["git", "show", f"{ref}:{path.relative_to(REPO).as_posix()}"], cwd=REPO, capture_output=True)
    return out.stdout if out.returncode == 0 else b""


def review(ref: str = "HEAD") -> int:
    import shutil

    for sub in ("old", "new"):  # images copied next to the HTML, linked relatively
        shutil.rmtree(REVIEW / sub, ignore_errors=True)
        (REVIEW / sub).mkdir(parents=True)
    entries = figures(load())
    captions = {f["image"]: (f["section"], f["caption"], f.get("op") or ", ".join(f["layers"])) for f in entries}
    paths = set(IMAGES.glob("*.png"))
    paths.update(REPO / "docs" / image_path(f) for f in entries if f.get("asset"))
    changed, same = [], []
    for path in sorted(p for p in paths if p.is_file()):
        shutil.copyfile(path, REVIEW / "new" / path.name)
        old = _old_image(ref, path)
        if old == path.read_bytes():
            same.append(path)
            continue
        if old:
            (REVIEW / "old" / path.name).write_bytes(old)
        changed.append((path, bool(old)))

    def label(path: Path) -> str:
        section, caption, op = captions.get(path.stem, ("not in gallery.yaml", path.stem, ""))
        return f"<b>{html.escape(caption)}</b> <code>{html.escape(op)}</code><br><small>" \
               f"{html.escape(section)} · {path.name}</small>"

    rows = []
    for path, had in changed:
        old = f'<img src="old/{path.name}">' if had else "<p><i>new image</i></p>"
        rows.append(f'<div class="pair"><div class="cap">{label(path)}</div>'
                    f'<div class="two"><figure>{old}<figcaption>{html.escape(ref)}</figcaption></figure>'
                    f'<figure><img src="new/{path.name}"><figcaption>working tree</figcaption>'
                    f'</figure></div></div>')
    tiles = [f'<figure class="tile"><img src="new/{p.name}"><figcaption>{label(p)}</figcaption></figure>'
             for p in same]
    missing = sorted(set(captions) - {p.stem for p in paths if p.is_file()})
    doc = f"""<!doctype html><meta charset="utf-8"><title>Gallery review</title>
<style>
body{{font:14px system-ui,sans-serif;margin:16px;background:#fff;color:#222}}
img{{max-width:100%;border:1px solid #ddd}} figure{{margin:0}} figcaption{{color:#666;font-size:12px}}
.pair{{border-top:2px solid #c33;padding:12px 0}} .two{{display:grid;grid-template-columns:1fr 1fr;gap:12px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));gap:12px}}
.missing{{color:#c33}}
</style>
<h1>Gallery review</h1>
<p>{len(changed)} changed or new against <code>{html.escape(ref)}</code>, {len(same)} unchanged.</p>
{"<p class=missing>In gallery.yaml but not rendered: " + ", ".join(missing) + "</p>" if missing else ""}
<h2>Changed</h2>{"".join(rows) or "<p>none</p>"}
<h2>Unchanged</h2><div class="grid">{"".join(tiles)}</div>
"""
    out = REVIEW / "index.html"
    out.write_text(doc)
    print(f"{len(changed)} changed or new, {len(same)} unchanged: {out}")
    return 0


def main(argv: List[str]) -> int:
    if not argv or argv[0] not in ("page", "review"):
        print(__doc__)
        return 2
    if argv[0] == "page":
        return page(check="--check" in argv[1:])
    return review(argv[1] if len(argv) > 1 else "HEAD")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
