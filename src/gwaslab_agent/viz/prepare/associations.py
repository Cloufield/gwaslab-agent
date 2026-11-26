"""GWAS Catalog association matrix (``plot_associations``): one cell per variant and trait.

pandas/numpy only. Input is the GCV2 table written by ``get_associations``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import InputError


def association_cells(table: pd.DataFrame, *, value: str = "BETA_GCV2", decimals: int = 2) -> pd.DataFrame:
    """Cells of the trait x variant matrix.

    Pairs are de-duplicated keeping the most significant association (``P_GCV2``).

    Parameters
    ----------
    table : DataFrame
    value : str
        Column of the cell value.
    decimals : int
        Decimal places of ``TEXT``.

    Returns
    -------
    DataFrame
        ``VARIANT`` (rsID, with the gene when ``GENENAME_GCV2`` exists), ``TRAIT``, ``x``
        (variant index), ``y`` (trait index, first trait at the top), ``VALUE``,
        ``TEXT`` (value with ``decimals`` decimals).

    Raises
    ------
    InputError
        The rsID, trait or value column is missing, or no association has a value.
    """
    rsid = "rsID_GCV2" if "rsID_GCV2" in table.columns else "rsID"
    trait = "efo_traits_GCV2" if "efo_traits_GCV2" in table.columns else "reported_trait_GCV2"
    miss = [c for c in (rsid, trait, value) if c not in table.columns]
    if miss:
        raise InputError(f"association table has no column(s) {', '.join(miss)} "
                         f"(write it with get_associations)")
    df = table.copy()
    if "P_GCV2" in df.columns:
        df = df.sort_values("P_GCV2")
    df = df.drop_duplicates([rsid, trait])
    df = df.loc[pd.to_numeric(df[value], errors="coerce").notna()]
    if df.empty:
        raise InputError(f"no association has a value in {value}")
    if "GENENAME_GCV2" in df.columns:
        df["VARIANT"] = df[rsid].astype("string") + np.where(df["GENENAME_GCV2"].notna(),
                                                        " - " + df["GENENAME_GCV2"].astype("string"), "")
    else:
        df["VARIANT"] = df[rsid].astype("string")
    df["TRAIT"] = df[trait].astype("string")
    variants = list(pd.unique(df["VARIANT"]))
    traits = list(pd.unique(df["TRAIT"]))
    cells = pd.DataFrame([(v, t) for t in traits for v in variants], columns=["VARIANT", "TRAIT"])
    vals = df.set_index(["VARIANT", "TRAIT"])[value].astype(float)
    cells["VALUE"] = [vals.get((v, t), np.nan) for v, t in zip(cells["VARIANT"], cells["TRAIT"])]
    cells["x"] = cells["VARIANT"].map({v: i for i, v in enumerate(variants)})
    cells["y"] = cells["TRAIT"].map({t: len(traits) - 1 - i for i, t in enumerate(traits)})
    cells["TEXT"] = [f"{v:.{decimals}f}" if pd.notna(v) else "" for v in cells["VALUE"]]
    return cells
