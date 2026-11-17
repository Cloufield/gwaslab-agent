"""Pair v4 and v5 renders side by side for visual review.

1. v4 baseline (a v4 environment, see ``render_v4.py``)::

       cd /tmp && python .../v4_compare/render_v4.py V4_DIR single
       cd /tmp && python .../v4_compare/render_v4.py V4_DIR two

2. v5 figures (this repository)::

       GWASLAB_DOCS_FIG_DIR=V5_DIR PYTHONPATH=src python examples/7_visualization/render_all.py

3. Pairs::

       python examples/7_visualization/v4_compare/compare.py V4_DIR V5_DIR OUT_DIR

``OUT_DIR`` gets one ``NAME.png`` per figure found in both folders (v4 left, v5 right,
same height) and an ``index.html`` listing them, plus the v5-only names. Only PIL is
needed, so any environment runs this step.
"""

from __future__ import annotations

import html
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

#: Height of each half of a pair (pixels).
HEIGHT = 700
#: Space between the halves and above them for the captions (pixels).
GAP = 32


def pair(v4: Path, v5: Path, out: Path) -> None:
    """Write ``v4`` and ``v5`` side by side, scaled to the same height, to ``out``."""
    halves = []
    for path in (v4, v5):
        with Image.open(path) as im:
            im = im.convert("RGB")
            halves.append(im.resize((round(im.width * HEIGHT / im.height), HEIGHT), Image.LANCZOS))
    width = halves[0].width + GAP + halves[1].width
    canvas = Image.new("RGB", (width, HEIGHT + GAP), "white")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.load_default(size=22)
    x = 0
    for label, im in zip(("v4", "v5"), halves):
        canvas.paste(im, (x, GAP))
        draw.text((x + 4, 2), label, fill="black", font=font)
        x += im.width + GAP
    canvas.save(out, optimize=True)


def main(v4_dir: Path, v5_dir: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    v4 = {p.stem: p for p in v4_dir.glob("*.png")}
    v5 = {p.stem: p for p in v5_dir.glob("*.png")}
    both = sorted(v4.keys() & v5.keys())
    for name in both:
        pair(v4[name], v5[name], out_dir / f"{name}.png")
    rows = "\n".join(f'<h2>{html.escape(n)}</h2><img src="{html.escape(n)}.png" style="max-width:100%">'
                     for n in both)
    only = ", ".join(sorted(v5.keys() - v4.keys())) or "none"
    (out_dir / "index.html").write_text(
        f"<!doctype html><meta charset='utf-8'><title>v4 vs v5</title>"
        f"<p>v5 only (no v4 counterpart): {html.escape(only)}</p>\n{rows}\n", encoding="utf-8")
    print(f"{len(both)} pairs -> {out_dir}; v5 only: {only}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*(Path(a) for a in sys.argv[1:]))
