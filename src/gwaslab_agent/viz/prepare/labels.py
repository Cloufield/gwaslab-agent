"""Which variants a plot labels, and with what text (one rule for every plot).

Replaces the v4 annotation arguments of ``plot_mqq`` and friends (``anno=True``,
``anno_set``, ``anno_alias``, ``anno_max_rows``): every plot that labels variants passes
its default candidates (lead variants, the region's lead and highlights, the largest
effects, ...) through :func:`select_labels`, which

1. replaces them with the variants in ``anno_set`` when given (matched on ``SNPID`` or ``rsID``);
2. takes the text from the ``anno`` column, from ``CHR:POS`` (pseudo-column), or from the
   nearest gene (``GENENAME`` when the table has no such column);
3. falls back to ``CHR:POS`` where the text is missing, and uses ``anno_alias`` for the
   variants it names;
4. keeps the ``max_rows`` highest-ranked rows, logging how many were left out.

The result is ordered by rank (most important first), the order the label layers place
labels in.
"""

from __future__ import annotations

from typing import Mapping, Optional, Sequence

import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log

#: Pseudo-column: label with ``CHR:POS``.
CHR_POS = "CHR:POS"
#: Nearest-gene label (``ops.annotate_genes``) when the table has no ``GENENAME`` column.
GENENAME = "GENENAME"
#: Columns matched by ``anno_set`` and ``anno_alias``.
ID_COLUMNS = ("SNPID", "rsID")


def id_mask(rows: pd.DataFrame, ids: Sequence[str], id_columns: Sequence[str] = ID_COLUMNS) -> pd.Series:
    """True for rows whose ``SNPID`` or ``rsID`` is in ``ids``."""
    wanted = set(map(str, ids))
    hit = pd.Series(False, index=rows.index)
    for col in id_columns:
        if col in rows.columns:
            hit |= rows[col].astype("string").isin(wanted).fillna(False).astype(bool)
    return hit


def chr_pos(rows: pd.DataFrame, species: str = "homo sapiens") -> pd.Series:
    """``CHR:POS`` text of each row (``POS`` without decimals; sex and mitochondrial
    chromosomes by name, ``X:1234`` rather than ``23:1234``)."""
    from gwaslab_agent.schema.chromosomes import get_number_to_chr

    names = {str(k): v for k, v in get_number_to_chr(species=species).items()}
    pos = pd.to_numeric(rows["POS"], errors="coerce").astype("Int64").astype("string")
    chrom = rows["CHR"].astype("string")
    return chrom.map(lambda c: names.get(c, c) if c is not pd.NA else c).astype("string") + ":" + pos


def check_anno(anno: Optional[str], columns, *, op_name: str, genename: bool = False,
               anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None) -> None:
    """Fail early on a label column the table lacks (``CHR:POS`` and, if allowed, ``GENENAME`` excepted).

    ``anno_set`` and ``anno_alias`` choose and rename labels, so they need ``anno``.
    """
    if anno is None:
        if anno_set is not None or anno_alias is not None:
            raise UsageError(f"{op_name}: anno_set and anno_alias need anno (the label text column, "
                             f"e.g. anno='rsID' or anno='{CHR_POS}')")
        return
    if anno == CHR_POS or anno in columns or (genename and anno == GENENAME):
        return
    raise InputError(f"{op_name}: anno column {anno!r} is not in the sumstats",
                     hint_op="ops.annotate_genes" if anno.upper().startswith("GENE") else None)


def select_labels(rows: pd.DataFrame, *, anno: str, default: pd.Series, rank: str, max_rows: int,
                  anno_set: Optional[Sequence[str]] = None, anno_alias: Optional[Mapping[str, str]] = None,
                  source: Optional[pd.DataFrame] = None, build: Optional[str] = None,
                  log: Optional[Log] = None, what: str = "Variants",
                  op_name: str = "plot") -> pd.DataFrame:
    """Rows to label, most important first, with their text in column ``label``.

    Parameters
    ----------
    rows : DataFrame
        Every labellable variant of the plot (``CHR``, ``POS``, the ``rank`` column and
        ``SNPID``/``rsID`` for ``anno_set``/``anno_alias``).
    anno : str
        Text column (looked up in ``source`` when ``rows`` lacks it), ``"CHR:POS"``, or
        ``"GENENAME"`` (nearest gene of ``build`` when neither table has the column).
    default : Series of bool
        The plot's own candidates (same index as ``rows``); ignored when ``anno_set``
        is given.
    rank : str
        Column ranking the candidates (larger first), e.g. ``y`` or ``|BETA|``.
    max_rows : int
        At most this many labels (``labels.max``); the rest are logged and left out.
    anno_set : list of str, optional
        Label exactly these variants (``SNPID`` or ``rsID``) instead of ``default``.
    anno_alias : dict, optional
        ``{variant ID: text}`` replacing the text of those variants.
    source : DataFrame, optional
        Full sumstats with the same index as ``rows``, for ``anno`` columns that the
        plot rows do not carry.
    what : str
        Name of the default candidates in the log (``"Lead variants"``).

    Returns
    -------
    DataFrame
        Rows of ``rows`` (sorted by ``rank``, descending) plus ``label``.
    """
    if log is None:
        log = Log()
    if anno_set is not None:
        chosen = rows.loc[id_mask(rows, anno_set)]
        found = set()
        for col in ID_COLUMNS:
            if col in chosen.columns:
                found |= set(chosen[col].astype("string").dropna())
        missing = [v for v in map(str, anno_set) if v not in found]
        log.write(f" -Variants labelled from anno_set: {len(chosen)}"
                  + (f"; not found: {', '.join(missing[:5])}{' ...' if len(missing) > 5 else ''}" if missing else ""))
    else:
        chosen = rows.loc[default.reindex(rows.index, fill_value=False).astype(bool)]
    chosen = chosen.sort_values(rank, ascending=False, kind="stable")
    text = _text(chosen, anno, source, build, log, op_name)
    empty = text.isna() | (text.astype("string").str.len() == 0)
    if empty.any() and {"CHR", "POS"} <= set(chosen.columns):
        log.write(f" -No {anno} for {int(empty.sum())} labelled variant(s): labelled with {CHR_POS}")
        text = text.where(~empty, _chr_pos(chosen, source))
    if anno_alias:
        for col in reversed(ID_COLUMNS):  # SNPID wins over rsID
            if col in chosen.columns:
                alias = chosen[col].astype("string").map({str(k): str(v) for k, v in anno_alias.items()})
                text = alias.where(alias.notna(), text)
    out = chosen.assign(label=text.astype("string"))
    out = out.loc[out["label"].notna() & (out["label"].str.len() > 0)]
    if anno_set is None:
        log.write(f" -{what} labelled with {anno}: {len(out)}")
    if len(out) > max_rows:
        log.write(f" -Only the first {max_rows} are labelled (labels.max); {len(out) - max_rows} not labelled")
        out = out.head(max_rows)
    return out


def _chr_pos(chosen: pd.DataFrame, source: Optional[pd.DataFrame]) -> pd.Series:
    """``CHR:POS`` from the original sumstats when given (plot rows may carry numeric CHR, 23 for X)."""
    if source is not None and {"CHR", "POS"} <= set(source.columns):
        return chr_pos(source.loc[chosen.index])
    return chr_pos(chosen)


def _text(chosen: pd.DataFrame, anno: str, source: Optional[pd.DataFrame], build: Optional[str], log: Log,
          op_name: str) -> pd.Series:
    if anno == CHR_POS:
        return _chr_pos(chosen, source)
    if anno in chosen.columns:
        return chosen[anno].astype("string")
    if source is not None and anno in source.columns:
        return source.loc[chosen.index, anno].astype("string")
    if anno == GENENAME:
        if len(chosen) == 0:
            return pd.Series(dtype="string", index=chosen.index)
        from gwaslab_agent.ops.signals import annotate_genes

        genes = annotate_genes(chosen[["CHR", "POS"]], build=build, log=log)
        return genes["GENE"].astype("string")  # same index as chosen
    raise InputError(f"{op_name}: anno column {anno!r} is not in the sumstats",
                     hint_op="ops.annotate_genes" if anno.upper().startswith("GENE") else None)


__all__ = ["CHR_POS", "GENENAME", "ID_COLUMNS", "check_anno", "chr_pos", "id_mask", "select_labels"]
