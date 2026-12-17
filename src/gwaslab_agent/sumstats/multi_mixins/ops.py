"""MultiOpsMixin: ``ops`` ops of ``SumstatsMulti`` (ARCHITECTURE.md §3 L4; file name = CLI group)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Literal, Optional

import numpy as np
import pandas as pd

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.multi import SumstatsMulti
    from gwaslab_agent.sumstats.sumstats import Sumstats


class MultiOpsMixin:
    """``ops`` ops; mixed into ``SumstatsMulti``."""

    @op(group="ops", input="multi", n_inputs=">=2", output="sumstats", needs=["BETA_*", "SE_*", "N_*", "EAF_*"],
        topic="cross_trait", cite=("metal", "higgins_i2"), cite_when={"dersimonian_laird": "random_effects=True"})
    def run_meta_analysis(self, *, random_effects: bool = False, verbose: bool = True) -> "Sumstats":
        """Meta-analyse the merged studies with inverse-variance weights (fixed and optionally random effects).

The fixed-effect fit and heterogeneity calculations require BETA, SE (> 0), N and EAF.
When between-study variance is positive, random-effects weighting requires BETA and
SE (> 0). The result has BETA, SE, Z, P, N, EAF, DOF, DIRECTION, Q_HET, I2_HET
and P_HET per variant.

Parameters
----------
random_effects : bool
    Also fit the DerSimonian-Laird random-effects model (BETA_RANDOM, SE_RANDOM, Z_RANDOM,
    P_RANDOM).
verbose : bool
    Write progress to the log.

Returns
-------
Sumstats
    A new Sumstats object with the meta-analysis results.
"""
        from gwaslab_agent.ops.meta import RANDOM_EFFECTS_COLUMNS, meta_analyze_multi
        from gwaslab_agent.sumstats.sumstats import Sumstats

        if random_effects:
            from gwaslab_agent.common.registry import record_citation

            record_citation("dersimonian_laird")
        results = meta_analyze_multi(self.data, nstudy=self.n, random_effects=random_effects,
                                     log=self.log)
        return Sumstats(results, fmt="gwaslab", other=[c for c in RANDOM_EFFECTS_COLUMNS if c in results.columns],
                        study=f"{self.group_name}_meta", build=self.build, species=self.species, verbose=verbose)

    @op(group="ops", input="multi", n_inputs=">=2", output="multi", topic="select")
    def filter_value_multi(self, *, expr: str, verbose: bool = True) -> "SumstatsMulti":
        """Keep the rows of the wide table that satisfy a SQL boolean expression over its columns.

Parameters
----------
expr : str
    SQL ``WHERE`` expression on the wide-table columns, e.g. ``P_1 < 5e-8 AND P_2 < 0.05``;
    exclude with ``NOT (...)``.
verbose : bool
    Write progress to the log.

Returns
-------
SumstatsMulti
    ``self`` with the filtered wide table (the component studies are unchanged).
"""
        from gwaslab_agent.ops.filter import filter_value

        self.data = filter_value(self.data, expr=expr, log=self.log)
        return self

    @op(requires=["network:optional"], group="ops", input="multi", n_inputs=">=2", output="table", topic="select", cite=("gbmi_lead",))
    def get_lead_multi(
        self,
        *,
        sig_level: float = 5e-8,
        window_kb: int = 500,
        use_p: bool = False,
        anno: bool = False,
        build: Optional[str] = None,
        source: Literal["ensembl", "refseq"] = "ensembl",
        gtf_path: Optional[Path] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Extract joint lead variants across studies, using the smallest P of each variant over all studies.

Parameters
----------
sig_level : float
    Significance threshold on the P scale.
window_kb : int
    Variants closer than this (kb) belong to the same locus.
use_p : bool
    Rank by P instead of MLOG10P.
anno : bool
    Annotate leads with the nearest gene.
build : str, optional
    Genome build for the annotation; the studies' build when None.
source : {"ensembl", "refseq"}
    Gene annotation source.
gtf_path : Path, optional
    Custom GTF file for the annotation.
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    Lead rows of the wide table with P_MIN (smallest P), P_MIN_COL (its column) and
    MLOG10P_MIN.
"""
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.ops.signals import get_lead
        from gwaslab_agent.qc.fill import _get_multi_min

        data = _get_multi_min(self.data, col="P", nstudy=self.n, log=self.log)
        mlog10p = [f"MLOG10P_{i + 1}" for i in range(self.n) if f"MLOG10P_{i + 1}" in data.columns]
        if mlog10p:
            data["MLOG10P_MIN"] = data[mlog10p].max(axis=1)
        else:
            with np.errstate(divide="ignore"):
                data["MLOG10P_MIN"] = -np.log10(data["P_MIN"].astype(float))
        leads = get_lead(data, sig_level=sig_level, window_kb=window_kb, use_p=use_p, anno=anno,
                         build=build or (None if self.build == "99" else self.build), source=source,
                         gtf_path=gtf_path, p_col="P_MIN", mlog10p_col="MLOG10P_MIN", log=self.log)
        if out is not None:
            write_table(leads, out)
        return leads
