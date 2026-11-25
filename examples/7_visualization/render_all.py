"""Render every documentation figure into docs/images/viz/.

    python examples/7_visualization/render_all.py            # all pages
    python examples/7_visualization/render_all.py region     # one script

Figures are written at the theme's 600 dpi and then downscaled to ``MAX_WIDTH`` pixels
for the web; vector files written by the examples (``.pdf``) are removed afterwards.
Two-study figures need the BBJ BMI/height sample data
(``bash examples/0_sample_data/download_sample_data.sh``). Afterwards,
``python gallery.py page`` rewrites docs/Gallery.md and ``python gallery.py review`` shows
what changed (``gallery.yaml`` lists every figure).
"""

from __future__ import annotations

import importlib
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from _common import FIG_DIR  # noqa: E402

SCRIPTS = ["manhattan_qq", "region", "genome_layouts", "effects", "panels", "tables",
           "styles", "two_studies", "three_studies", "complex", "gallery_only", "prs_evaluation"]
MAX_WIDTH = 1600


def shrink(path: Path) -> None:
    from PIL import Image

    with Image.open(path) as im:
        if im.width <= MAX_WIDTH:
            return
        h = round(im.height * MAX_WIDTH / im.width)
        im.convert("RGB").resize((MAX_WIDTH, h), Image.LANCZOS).save(path, optimize=True)


def main(names: list[str]) -> None:
    for name in names or SCRIPTS:
        t = time.time()
        importlib.import_module(name).main()
        print(f"{name}: {time.time() - t:.1f}s", flush=True)
    for f in FIG_DIR.glob("*.png"):
        shrink(f)
    for f in FIG_DIR.glob("*.pdf"):
        f.unlink()


if __name__ == "__main__":
    main(sys.argv[1:])
