"""L0 schema: STATUS at the boundaries (load, GSF, pickles, ``Sumstats.data`` assignment, export).

During the migration (ARCHITECTURE §8 step 18) the ``STATUS`` column of a table in memory
holds the form named by ``MEMORY_FORM``: v4 7-digit codes until the switch-over (phase 6),
when it becomes ``"v5"``. Everything entering a table goes through ``ensure_status_int``,
which casts every STATUS column (``STATUS`` and the ``STATUS_<i>`` of a merged table) to
``Int64`` and converts codes of the other form; ``status_for_output`` writes either form.
"""
from __future__ import annotations

import re
from typing import Optional

import pandas as pd

from gwaslab.schema.dtypes import categorical_safe_str
from gwaslab.schema.status.code import _arrays, new_status
from gwaslab.schema.status.fields import FIELDS, LEGACY_MAX
from gwaslab.schema.status.legacy import from_legacy, to_legacy

#: The form of STATUS in memory: ``"v4"`` (7-digit) until the switch-over, then ``"v5"``.
MEMORY_FORM = "v4"

_STATUS_COLUMN = re.compile(r"STATUS(_\d+)?")


def status_columns(sumstats: pd.DataFrame) -> list:
    """``STATUS`` and the per-study ``STATUS_<i>`` columns of a table."""
    return [c for c in sumstats.columns if isinstance(c, str) and _STATUS_COLUMN.fullmatch(c)]


def unchecked_status() -> int:
    """The code of a variant nothing has been checked for, in the memory form."""
    return 9999999 if MEMORY_FORM == "v4" else int(new_status(1)[0])


def _to_memory(column: pd.Series, name: str, log) -> pd.Series:
    codes, na, _ = _arrays(column)
    # only real codes of the other form; anything else is left for the caller to reject
    v5 = (codes >> FIELDS["version"].shift) > 0
    other = ~na & (v5 if MEMORY_FORM == "v4" else ((codes >= 10 ** 6) & (codes < LEGACY_MAX)))
    if not other.any():
        return column
    if MEMORY_FORM == "v4":
        out = to_legacy(column)
        message = (f" -Converted {int(other.sum())} v5 STATUS codes in {name} to 7-digit codes "
                   "(STATUS stays 7-digit in memory until the v5 switch-over)")
    else:
        out = from_legacy(column)
        message = f" -Converted {int(other.sum())} v4 7-digit STATUS codes in {name} to the v5 layout"
    if log is not None:
        log.write(message)
    return out.set_axis(column.index).rename(column.name)


def ensure_status_int(sumstats: pd.DataFrame, status_col: Optional[str] = None, log=None) -> pd.DataFrame:
    """Schema invariant: every STATUS column is ``Int64`` in the memory form (ARCHITECTURE.md §5.4).

    Applied at the boundaries only: loading (``io/sumstats``, GSF, pickles), every assignment
    of ``Sumstats.data`` / ``Sumstats[...]``, and the table ``casting`` builds. Steps trust it
    and never call it. String or categorical codes are cast; codes of the other form (v5 codes
    while memory is v4) are converted, with a log line when ``log`` is given. The columns are
    replaced in place; a table already in the memory form is not touched.

Parameters
----------
sumstats : pd.DataFrame
    Table that may hold STATUS columns.
status_col : str, optional
    Only this column; ``STATUS`` and every ``STATUS_<i>`` by default.
log : Log, optional
    Receives one line per converted column.

Returns
-------
pd.DataFrame
    ``sumstats``.
"""
    names = [status_col] if status_col is not None else status_columns(sumstats)
    for name in names:
        if name not in sumstats.columns:
            continue
        column = sumstats[name]
        cast = column.dtype != "Int64"
        if cast:
            if column.dtype.name in ("category", "object", "string", "str"):
                column = categorical_safe_str(column)
            column = column.astype("Int64")
        converted = _to_memory(column, name, log)
        if cast or converted is not column:
            sumstats[name] = converted
    return sumstats


def status_for_output(status: pd.Series, legacy_status: bool = False, ea=None, nea=None) -> pd.Series:
    """STATUS to write to a file: v5 codes, or v4 7-digit codes with ``legacy_status=True``.

    ``ea``/``nea`` refine the allele type when 7-digit codes are converted (``from_legacy``).
    """
    if legacy_status:
        return to_legacy(status).set_axis(status.index).rename(status.name)
    return from_legacy(status, ea=ea, nea=nea).set_axis(status.index).rename(status.name)


def frame_for_output(sumstats: pd.DataFrame, legacy_status: bool = False, log=None) -> pd.DataFrame:
    """A shallow copy whose STATUS columns hold the codes to write to a file.

    v5 codes by default (``STATUS`` reads its allele type from EA/NEA), 7-digit codes with
    ``legacy_status=True``. Other columns are shared with ``sumstats``.
    """
    names = status_columns(sumstats)
    if not names:
        return sumstats
    out = sumstats.copy(deep=False)
    for name in names:
        alleles = {}
        if name == "STATUS" and not legacy_status and {"EA", "NEA"} <= set(sumstats.columns):
            alleles = {"ea": sumstats["EA"], "nea": sumstats["NEA"]}
        out[name] = status_for_output(sumstats[name], legacy_status, **alleles)
    if log is not None:
        log.write(f" -STATUS written as {'7-digit (legacy_status=True)' if legacy_status else 'v5'} codes")
    return out
