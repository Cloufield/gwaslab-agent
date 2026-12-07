"""LDSC LD score files: ``<prefix>.l2.ldscore.gz``, ``<prefix>.l2.M`` and ``<prefix>.l2.M_5_50``."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import pandas as pd

from gwaslab_agent.io.files import chr_path, has_chr_placeholder

LDSCORE_SUFFIXES = (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50")


def ldscore_prefix(out: str, chrom: str) -> str:
    """Return the per-chromosome file prefix: ``@`` in the file name replaced, else ``chrom`` appended."""
    return chr_path(out, chrom) if has_chr_placeholder(out) else f"{out}{chrom}"


def _counts_line(counts: Sequence[float]) -> str:
    return "\t".join(str(int(c)) if float(c).is_integer() else repr(float(c)) for c in counts) + "\n"


def write_ldscore_files(scores: pd.DataFrame, m: Sequence[float], m_5_50: Sequence[float],
                        prefix: str) -> dict[str, Path]:
    """Write one chromosome's LD scores and SNP counts in the LDSC ``--l2`` layout.

Parameters
----------
scores : pandas.DataFrame
    Columns ``CHR``, ``SNP``, ``BP`` and one ``*L2`` column per annotation.
m, m_5_50 : sequence of float
    Per-annotation SNP counts over all SNPs and over SNPs with MAF above 5%.
prefix : str
    Output prefix; parent directories are created.

Returns
-------
dict
    Paths of the ``ldscore``, ``M`` and ``M_5_50`` files.

Notes
-----
LD scores are written with three decimals, as LDSC does, and read back by
``estimate_h2_by_ldsc(ref_ld_chr=...)`` and the other LDSC ops.
"""
    paths = {key: Path(prefix + suffix) for key, suffix in zip(("ldscore", "M", "M_5_50"), LDSCORE_SUFFIXES)}
    paths["ldscore"].parent.mkdir(parents=True, exist_ok=True)
    scores.to_csv(paths["ldscore"], sep="\t", index=False, float_format="%.3f", compression="gzip")
    paths["M"].write_text(_counts_line(m))
    paths["M_5_50"].write_text(_counts_line(m_5_50))
    return paths
