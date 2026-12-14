"""LDSC LD score files (``<prefix>.l2.ldscore.gz``, ``.l2.M``, ``.l2.M_5_50``), ``.annot.gz`` and ``.ldcts`` files."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from pathlib import Path

import pandas as pd

from gwaslab_agent.io.files import chr_path, has_chr_placeholder

LDSCORE_SUFFIXES = (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50")


def ldscore_prefix(out: str, chrom: str) -> str:
    """Return the per-chromosome file prefix: ``@`` in the file name replaced, else ``chrom`` appended."""
    return chr_path(out, chrom) if has_chr_placeholder(out) else f"{out}{chrom}"


def annotation_prefix(out: str, name: str) -> str:
    """Return the prefix of one annotation's files: ``<out><name>.``, or ``@`` in the file name made ``<name>.@``."""
    return chr_path(out, f"{name}.@") if has_chr_placeholder(out) else f"{out}{name}."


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


def write_annot_file(annot: pd.DataFrame, prefix: str) -> Path:
    """Write one chromosome's annotations as an LDSC ``<prefix>.annot.gz`` file.

Parameters
----------
annot : pandas.DataFrame
    Columns ``CHR``, ``BP``, ``SNP``, ``CM`` and one column per annotation, one row per
    panel SNP in file order.
prefix : str
    Output prefix; parent directories are created.

Returns
-------
Path
    Path of the written file, which ``compute_ld_scores(annot=...)`` reads.
"""
    path = Path(prefix + ".annot.gz")
    path.parent.mkdir(parents=True, exist_ok=True)
    annot.to_csv(path, sep="\t", index=False, compression="gzip")
    return path


def write_ldcts_file(lines: Iterable[tuple[str, Sequence[str]]], path: str) -> Path:
    """Write an LDSC ``.ldcts`` file: a cell type name and its comma-separated LD score prefixes per line.

Parameters
----------
lines : iterable of (str, sequence of str)
    Cell type name and the per-chromosome LD score prefixes of its annotations, usually the
    cell type and the control.
path : str
    Output path; parent directories are created.

Returns
-------
Path
    The path, which ``estimate_h2_cts_by_ldsc(ref_ld_chr_cts=...)`` reads.
"""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(f"{name}\t{','.join(prefixes)}\n" for name, prefixes in lines))
    return out
