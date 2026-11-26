"""L0 schema: read and write STATUS fields by name (``is_``, ``set``, ``get``, ``decode``).

Codes are handled as int64 arrays with an NA mask (``STATUS_i`` of a merged study is NA where
the study lacks the variant); NA rows are never written and never match.
"""
from __future__ import annotations

import numbers
from typing import TYPE_CHECKING, Iterable, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.schema.status.fields import (
    BUILT_SNPID,
    FIELDS,
    PRESETS,
    RESETS,
    VERSION,
    VERSIONS,
    Field,
    field_of,
    value_of,
)

if TYPE_CHECKING:
    import polars as pl


def status_field_expr(code: pl.Expr, name: str) -> pl.Expr:
    """Polars expression for the encoded field value, with nulls preserved."""
    field = field_of(name)
    return (code // (1 << field.shift)) & field.mask


def update_status_field_expr(code: pl.Expr, name: str, value: str | pl.Expr) -> pl.Expr:
    """Set a field expression without downstream resets, like set_status(resets=False)."""
    field = field_of(name)
    if isinstance(value, (str, int)):
        value = value_of(field, value)
    encoded = value * (1 << field.shift)
    if field.kind == "bits":
        return code | encoded
    return (code & ~(field.mask << field.shift)) | encoded


def _arrays(status) -> Tuple[np.ndarray, np.ndarray, Optional[pd.Index]]:
    """``(codes int64, na mask, index)`` of a Series, array or scalar."""
    if isinstance(status, pd.Series):
        s = status.astype("Int64")
        return s.to_numpy(dtype="int64", na_value=0), s.isna().to_numpy(), status.index
    arr = pd.array(np.atleast_1d(status), dtype="Int64")
    return arr.to_numpy(dtype="int64", na_value=0), np.asarray(arr.isna()), None


def _series(codes: np.ndarray, na: np.ndarray, index, name="STATUS") -> pd.Series:
    return pd.Series(pd.arrays.IntegerArray(codes.astype("int64"), na.copy()), index=index, name=name)


def new_status(n_or_index, version: int = VERSION) -> pd.Series:
    """Fresh codes: ``version`` in hex digit 15, every field unchecked."""
    if isinstance(version, bool) or not isinstance(version, int) or version not in VERSIONS:
        raise ValueError(f"STATUS version must be an int from 1 to 7, not {version!r}")
    index = pd.RangeIndex(n_or_index) if isinstance(n_or_index, int) else pd.Index(n_or_index)
    codes = np.full(len(index), version << FIELDS["version"].shift, dtype="int64")
    return _series(codes, np.zeros(len(index), bool), index)


def _field_values(codes: np.ndarray, f: Field) -> np.ndarray:
    return (codes >> f.shift) & f.mask


def _bits_of(f: Field, value) -> int:
    if isinstance(value, (str, numbers.Integral)):
        value = [value]
    out = 0
    for v in value:
        out |= value_of(f, v)
    return out


def _condition(codes: np.ndarray, name: str, cond) -> np.ndarray:
    f = field_of(name)
    vals = _field_values(codes, f)
    if f.kind == "bits":
        bits = 0 if isinstance(cond, str) and cond == "none" else _bits_of(f, cond)
        if bits == 0:  # "none", 0, {} or set(): no bit set
            return vals == 0
        return (vals & bits) != 0
    if isinstance(cond, (str, int)):
        return vals == value_of(f, cond)
    return np.isin(vals, [value_of(f, c) for c in cond])


def _match(codes: np.ndarray, conds: dict) -> np.ndarray:
    ok = np.ones(len(codes), bool)
    for name, cond in conds.items():
        if name == "preset":  # one name, or a list of names that must all hold
            for p in [cond] if isinstance(cond, str) else cond:
                ok &= _preset(codes, p)
        else:
            ok &= _condition(codes, name, cond)
    return ok


def _preset(codes: np.ndarray, name: str) -> np.ndarray:
    try:
        alternatives = PRESETS[name]
    except KeyError:
        raise ValueError(f"unknown STATUS preset {name!r}; presets: {', '.join(PRESETS)}") from None
    ok = np.zeros(len(codes), bool)
    for conds in alternatives:
        ok |= _match(codes, conds)
    return ok


def is_status(status, preset=None, **conditions):
    """True where every condition holds (a preset or a list of presets, and field=value or
    field=[values]).

    For a bit field a value name (or list of names) is true when any of those bits is set;
    ``"none"`` (or an empty set) is true when no bit is set. NA codes give False.
    """
    codes, na, index = _arrays(status)
    conds = dict(conditions)
    if preset is not None:
        conds["preset"] = preset
    ok = _match(codes, conds) & ~na
    return pd.Series(ok, index=index) if index is not None else (ok if ok.size != 1 else bool(ok[0]))


def _write(codes: np.ndarray, rows: np.ndarray, f: Field, value: int, add_bits: bool,
           data_changed: bool = False, resets: bool = True) -> np.ndarray:
    """New codes for ``rows``; for a state field, resets downstream fields where it changes."""
    out = codes.copy()
    old = _field_values(codes, f)
    if f.kind == "bits":
        new = (old | value) if add_bits else np.full_like(old, value)
    else:
        new = np.full_like(old, value)
    out[rows] = (codes[rows] & ~(f.mask << f.shift)) | (new[rows] << f.shift)
    # a first check (unchecked -> value) only records what is known: no resets without data_changed
    changed = rows if data_changed else rows & (old != new) & (old != 0)
    for target in RESETS.get(f.name, ()) if f.kind == "state" and resets else ():
        out = _reset(out, changed, target)
    return out


def _reset(codes: np.ndarray, rows: np.ndarray, target: str) -> np.ndarray:
    name, _, only = target.partition(":")
    t = FIELDS[name]
    if only == "built":
        rows = rows & np.isin(_field_values(codes, t), [t.values[v] for v in BUILT_SNPID])
    out = codes.copy()
    out[rows] &= ~(t.mask << t.shift)
    if name == "align":  # strand depends on align
        out = _reset(out, rows, "strand")
    return out


def set_status(status, mask=None, *, replace_bits: bool = False, data_changed: bool = False,
               resets: bool = True, **fields) -> pd.Series:
    """Write fields by name on the rows of ``mask`` (all rows when omitted).

    State fields take one value name; bit fields take a name or a set of names, which are
    added to the bits already set (``replace_bits=True`` replaces them). Writing ``chr``,
    ``pos`` or ``allele`` resets ``align``, ``source``, ``strand``, ``panel``, ``dup`` and built
    SNPIDs on the rows where a checked value changes (not on a first check from ``unchecked``),
    or on every written row with
    ``data_changed=True`` (the op changed the coordinates or alleles themselves); ``align``
    resets ``strand``. ``resets=False`` writes without resets, for an op that records a fix
    which keeps the downstream fields valid (``flip_allele_stats``: align ``rc`` becomes
    ``match`` with ``fixed`` ``rc``).
    """
    codes, na, index = _arrays(status)
    rows = ~na if mask is None else (np.asarray(mask, dtype=bool) & ~na)
    for name, value in fields.items():
        f = field_of(name)
        if name == "version":
            raise ValueError("the STATUS version is written by new_status and the converters only")
        v = _bits_of(f, value) if f.kind == "bits" else value_of(f, value)
        codes = _write(codes, rows, f, v, add_bits=not replace_bits, data_changed=data_changed, resets=resets)
    return _series(codes, na, index if index is not None else pd.RangeIndex(len(codes)))


def _labels(f: Field, vals: np.ndarray) -> list:
    if f.kind == "state":
        names = f.names
        return [names.get(int(v), f"?{int(v)}") for v in vals]
    flags = sorted(f.values.items(), key=lambda kv: kv[1])
    return ["|".join(n for n, b in flags if v & b) or "none" for v in vals]


def get_field(status, name: str) -> pd.Series:
    """One field as a categorical of value names (bit fields: names joined by ``|``)."""
    f = field_of(name)
    codes, na, index = _arrays(status)
    labels = pd.Series(_labels(f, _field_values(codes, f)), index=index, dtype="object")
    labels[na] = None
    cats = list(f.values) if f.kind == "state" else None
    return labels.astype(pd.CategoricalDtype(cats) if cats else "category").rename(name)


def decode_status(status, fields: Optional[Iterable[str]] = None) -> pd.DataFrame:
    """One named categorical column per field (all fields but ``version`` by default)."""
    names = [n for n in (fields or FIELDS) if n != "version" or fields]
    return pd.concat([get_field(status, n) for n in names], axis=1)
