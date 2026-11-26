"""L0 schema: STATUS at the boundaries (load, GSF, pickles, ``Sumstats.data`` assignment, export).

The ``STATUS`` column of a table in memory holds v5 field codes (ARCHITECTURE §8 step 18). Everything entering a table goes through ``ensure_status_int``, which casts every
STATUS column (``STATUS`` and the ``STATUS_<i>`` of a merged table) to ``Int64`` and converts
v4 7-digit codes; ``status_for_output`` writes v5 codes or, on request, 7-digit codes.
Ops write fields with ``write_status``.
"""
from __future__ import annotations

import re
from typing import Optional

import numpy as np
import pandas as pd

from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.schema.status.code import _arrays, new_status, set_status
from gwaslab_agent.schema.status.fields import LEGACY_BUILD, LEGACY_MAX
from gwaslab_agent.schema.status.legacy import from_legacy, to_legacy

_STATUS_COLUMN = re.compile(r"STATUS(_\d+)?")


def status_columns(sumstats: pd.DataFrame) -> list:
    """``STATUS`` and the per-study ``STATUS_<i>`` columns of a table."""
    return [c for c in sumstats.columns if isinstance(c, str) and _STATUS_COLUMN.fullmatch(c)]


def unchecked_status() -> int:
    """The code of a variant nothing has been checked for."""
    return int(new_status(1)[0])


def _to_memory(column: pd.Series, name: str, log) -> pd.Series:
    codes, na, _ = _arrays(column)
    # only real 7-digit codes; anything else is left for the caller to reject
    legacy = ~na & (codes >= 10 ** 6) & (codes < LEGACY_MAX)
    if not legacy.any():
        return column
    if log is not None:
        log.write(f" -Converted {int(legacy.sum())} v4 7-digit STATUS codes in {name} to v5 codes")
    return from_legacy(column).set_axis(column.index).rename(column.name)


def ensure_status_int(sumstats: pd.DataFrame, status_col: Optional[str] = None, log=None) -> pd.DataFrame:
    """Schema invariant: every STATUS column holds ``Int64`` v5 codes (ARCHITECTURE.md §5.4).

    Applied at the boundaries only: loading (``io/sumstats``, GSF, pickles), every assignment
    of ``Sumstats.data`` / ``Sumstats[...]``, and the table ``casting`` builds. Steps trust it
    and never call it. String or categorical codes are cast; v4 7-digit codes are converted,
    with a log line when ``log`` is given. The columns are replaced in place; a table already
    holding ``Int64`` v5 codes is not touched.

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


def write_status(sumstats: pd.DataFrame, mask=None, *, col: str = "STATUS", data_changed: bool = False,
                 resets: bool = True, **fields) -> None:
    """Write STATUS fields by name in place on the rows of ``mask``; nothing when ``col`` is absent.

    ``mask`` is a boolean array or Series aligned with the rows (all rows when omitted); the
    fields, ``data_changed`` and ``resets`` are those of ``schema.status.set_status``.
    """
    if col not in sumstats.columns:
        return
    if mask is not None:
        mask = mask.to_numpy(dtype=bool, na_value=False) if isinstance(mask, pd.Series) else np.asarray(mask, bool)
        if not mask.any():
            return
    sumstats[col] = set_status(sumstats[col], mask, data_changed=data_changed, resets=resets,
                               **fields).set_axis(sumstats.index).array


def build_value(build: str) -> int:
    """The ``build`` field value of a two-digit build code (``"19"`` → hg19; ``"99"`` → unchecked)."""
    by_code = {v: k for k, v in LEGACY_BUILD.items()}
    return by_code.get(int(build), 0)


def build_summary(status: pd.Series) -> Optional[str]:
    """The two-digit build code the rows of ``status`` agree on.

    Unchecked and unmapped rows are ignored; ``unknown`` counts as ``"99"``. None when no row
    names a build, ``"mixed"`` when rows name more than one.
    """
    from gwaslab_agent.schema.status.code import get_field

    names = set(get_field(status.dropna(), "build").unique()) - {"unchecked", "unmapped"}
    if not names:
        return None
    if len(names) > 1:
        return "mixed"
    from gwaslab_agent.schema.status.fields import FIELDS

    value = FIELDS["build"].values[names.pop()]
    return f"{LEGACY_BUILD[value]:02d}" if value != 4 else "99"
