"""L2 ops: write an op's table result to the ``out`` path given by the caller."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import pandas as pd

from gwaslab.common.log import Log


def write_table(table: pd.DataFrame, out: Optional[Path], *, log: Log, verbose: bool = True) -> None:
    """Write ``table`` to ``out`` when it is given.

    Parameters
    ----------
    table : pd.DataFrame
        Table to write.
    out : Path, optional
        Output path; ``.parquet`` writes Parquet, anything else tab-separated text
        (gzip-compressed when the name ends in ``.gz``). Nothing is written when ``None``.
    log : Log
        Log to write to.
    verbose : bool
        Write progress to the log.
    """
    if out is None:
        return
    out = Path(out)
    if out.suffix == ".parquet":
        table.to_parquet(out, index=False)
    else:
        table.to_csv(out, sep="\t", index=False)
    log.write(f" -Wrote {len(table)} rows to {out}", verbose=verbose)
