"""Genome-by-genome points (``plot_gwheatmap``): variant position against target-gene position.

pandas/numpy only. Input rows carry ``CHR``/``POS`` of the variant and ``REF_CHR`` /
``REF_START`` of the gene (``ops.check_cis``), plus ``CIS/TRANS`` and ``MLOG10P``.
"""

from __future__ import annotations

from typing import Dict, Tuple

import pandas as pd

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.prepare.genome import chromosome_offsets

COLUMNS = ("CHR", "POS", "REF_CHR", "REF_START", "CIS/TRANS", "MLOG10P")


def gwheatmap_points(data: pd.DataFrame) -> Tuple[pd.DataFrame, Dict[int, float]]:
    """Rows with genome-wide ``X`` (variant) and ``Y`` (gene) and the chromosome offsets.

    Rows with a non-numeric chromosome or missing position are left out.

    Returns
    -------
    (DataFrame, dict)
        Points (``X``, ``Y``, ``GROUP``, ``MLOG10P``) and the chromosome offsets shared by
        both axes (``{chromosome: start}``).
    """
    miss = [c for c in COLUMNS if c not in data.columns]
    if miss:
        raise InputError(f"plot_gwheatmap needs column(s) {', '.join(miss)}", hint_op="ops.check_cis")
    df = pd.DataFrame({
        "CHR": pd.to_numeric(data["CHR"], errors="coerce"), "POS": pd.to_numeric(data["POS"], errors="coerce"),
        "REF_CHR": pd.to_numeric(data["REF_CHR"], errors="coerce"),
        "REF_START": pd.to_numeric(data["REF_START"], errors="coerce"),
        "GROUP": data["CIS/TRANS"].astype("string"), "MLOG10P": pd.to_numeric(data["MLOG10P"], errors="coerce"),
    }).dropna()
    if df.empty:
        raise InputError("plot_gwheatmap: no row with numeric CHR/POS and REF_CHR/REF_START")
    df[["CHR", "REF_CHR"]] = df[["CHR", "REF_CHR"]].astype(int)
    genes = df[["REF_CHR", "REF_START"]].rename(columns={"REF_CHR": "CHR", "REF_START": "POS"})
    both = pd.concat([df[["CHR", "POS"]], genes], ignore_index=True)
    offsets = chromosome_offsets(both)
    # x = POS + offset of its chromosome (genome_x with shared offsets; kept genome-wide
    # even when all rows sit on one chromosome, so both axes use the same scale)
    df["X"] = df["POS"] + df["CHR"].map(offsets)
    df["Y"] = genes["POS"] + genes["CHR"].map(offsets)
    return df, offsets
