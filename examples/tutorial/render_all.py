"""Run every tutorial chapter in order and write its figures into docs/images/tutorial/.

    python examples/tutorial/render_all.py          # all chapters
    python examples/tutorial/render_all.py ch02_qc  # one chapter (needs the GSF of the one before)

Figures are downscaled to ``MAX_WIDTH`` pixels for the web.
"""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

from _common import FIG_DIR  # noqa: E402

CHAPTERS = ["ch01_load", "ch02_qc", "ch03_harmonize", "ch04_genome",
            "ch05_loci", "ch06_locus", "ch07_finemap", "ch08_h2", "ch09_multi", "ch09_mr", "ch10_export"]
MAX_WIDTH = 1600


def shrink(path: Path) -> None:
    from PIL import Image

    with Image.open(path) as im:
        if im.width <= MAX_WIDTH:
            return
        h = round(im.height * MAX_WIDTH / im.width)
        im.convert("RGB").resize((MAX_WIDTH, h), Image.LANCZOS).save(path, optimize=True)


def main(names: list[str]) -> None:
    for name in names or CHAPTERS:
        importlib.import_module(name).main()
    for png in FIG_DIR.glob("*.png"):
        shrink(png)


if __name__ == "__main__":
    main(sys.argv[1:])
