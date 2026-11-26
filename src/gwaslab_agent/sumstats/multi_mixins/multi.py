"""MultiMixin: ``multi`` ops of ``SumstatsMulti``, building and reshaping the wide table (ARCHITECTURE.md §3 L4)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, List, Optional

import pandas as pd

from gwaslab_agent.common.registry import op

if TYPE_CHECKING:
    from gwaslab_agent.sumstats.multi import SumstatsMulti


class MultiMixin:
    """``multi`` ops; mixed into ``SumstatsMulti``."""

    @op(group="multi", input="multi", n_inputs=">=2", output="multi", topic="load_save")
    def merge(self, *, keep_all_variants: bool = True, verbose: bool = True) -> "SumstatsMulti":
        """Merge the component studies into one wide table, one row per variant.

Variants are matched by CHR, POS and allele set; the alleles are those of the first
study with the variant and the other studies are aligned (flipped) to them. Columns of
study ``i`` get the suffix ``_i``. Re-merging starts again from the component studies
(``.studies``), so for an object built in memory earlier filters on the wide table are
dropped. After a reload from a multi GSF the component studies are rebuilt from the saved
wide table, so ``merge()`` starts from that table as saved (with any filter applied before
saving). The meta (genome build, traits, tissues, study types) is refreshed from the
studies; ``InputError`` when their known builds or species differ.

Parameters
----------
keep_all_variants : bool
    Keep the union of variants; with ``--no-keep-all-variants`` only the variants
    present in every study.
verbose : bool
    Write progress to the log.

Returns
-------
SumstatsMulti
    ``self`` with the new wide table.
"""
        self.keep_all_variants = keep_all_variants
        self._refresh_meta()
        self.data = self._merge(verbose=verbose)
        return self

    @op(group="multi", input="multi", n_inputs=">=2", output="table", topic="load_save")
    def to_long(
        self,
        *,
        variant_ids: Optional[List[str]] = None,
        out: Optional[Path] = None,
        verbose: bool = True,
    ) -> pd.DataFrame:
        """Stack the studies into a long table with one row per variant and study (STUDY column).

Parameters
----------
variant_ids : list of str, optional
    Keep only these variants (SNPID or rsID; ``CHR:POS`` IDs also match by position).
out : Path, optional
    Write the table here (``.tsv``, ``.tsv.gz`` or ``.parquet``).
verbose : bool
    Write progress to the log.

Returns
-------
pandas.DataFrame
    ``STUDY``, the shared variant columns and each study's columns without suffix.
"""
        from gwaslab_agent.io.table import write_table
        from gwaslab_agent.ops.merge import select_variants
        from gwaslab_agent.ops.merge import to_long as _to_long

        long = _to_long(self.data, names=self.names)
        if variant_ids is not None:
            long = select_variants(long, variant_ids)
        self.log.write(f" -Long table: {len(long):,} rows from {self.n} studies", verbose=verbose)
        if out is not None:
            write_table(long, out)
        return long
