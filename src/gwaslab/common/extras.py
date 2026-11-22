"""L0 common: optional Python packages and the packaging extra that installs each (ARCHITECTURE.md §7.2).

Core installs pandas, numpy, scipy, pyarrow, polars and pyyaml. Everything else is imported
inside the function that needs it; a missing one surfaces as ``DependencyError`` (exit 4)
naming ``gwaslab[<extra>]``.
"""

from __future__ import annotations

from typing import Optional

from gwaslab.common.errors import DependencyError

#: import name -> (distribution name, extra)
EXTRAS: dict[str, tuple[str, str]] = {
    "matplotlib": ("matplotlib", "viz"),
    "seaborn": ("seaborn", "viz"),
    "adjustText": ("adjustText", "viz"),
    "matplotlib_venn": ("matplotlib-venn", "viz"),
    "pysam": ("pysam", "ref"),
    "allel": ("scikit-allel", "ref"),
    "h5py": ("h5py", "ref"),
    "tables": ("tables", "ref"),
    "requests": ("requests", "ref"),
    "sumstats_liftover": ("sumstats-liftover", "ref"),
    "numba": ("numba", "analysis"),
    "tqdm": ("tqdm", "analysis"),
    "pgenlib": ("pgenlib", "plink"),
    "bgen_reader": ("bgen-reader", "bgen"),
    "zstandard": ("zstandard", "plink"),
}


def extra_of(module: Optional[str]) -> Optional[str]:
    """Return the extra that installs the top-level package of ``module``, or None."""
    if not module:
        return None
    entry = EXTRAS.get(module.split(".")[0])
    return entry[1] if entry else None


def missing_extra(module: str) -> DependencyError:
    """Return the ``DependencyError`` for a missing optional package ``module``."""
    top = module.split(".")[0]
    dist, extra = EXTRAS.get(top, (top, None))
    hint = f"; install it with: pip install 'gwaslab[{extra}]'" if extra else ""
    return DependencyError(f"Python package {dist} is required but not installed{hint}")
