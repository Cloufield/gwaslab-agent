"""L0 schema: GWAS Catalog harmonisation codes (``hm_code`` 1-18) from and to STATUS.

Every code is a function of STATUS alone (ARCHITECTURE §3 ``schema/status``, table
"hm_code"). Codes: https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from gwaslab_agent.schema.status.code import _arrays, _series
from gwaslab_agent.schema.status.fields import FIELDS, VERSION
from gwaslab_agent.schema.status.legacy import _pack, _values

_SWAPPED, _RC, _STRAND_FLIPPED, _LIFTED, _FROM_RSID = 0x01, 0x02, 0x04, 0x10, 0x20

#: hm_code → fields written by ``from_hm_code`` (align, source, strand, fixed, panel; allele for 14).
_FROM = {
    1: dict(strand=2, panel=1), 2: dict(strand=2, panel=1, fixed=_SWAPPED),
    3: dict(strand=3, panel=1, fixed=_STRAND_FLIPPED), 4: dict(strand=3, panel=1, fixed=_STRAND_FLIPPED | _SWAPPED),
    5: dict(strand=8, panel=3), 6: dict(strand=8, panel=3, fixed=_SWAPPED),
    7: dict(strand=9, panel=3, fixed=_STRAND_FLIPPED), 8: dict(strand=9, panel=3, fixed=_STRAND_FLIPPED | _SWAPPED),
    9: dict(strand=10, panel=3),
    10: dict(strand=1, panel=3), 11: dict(strand=1, panel=3, fixed=_SWAPPED),
    12: dict(strand=1, panel=3, fixed=_RC), 13: dict(strand=1, panel=3, fixed=_RC | _SWAPPED),
    14: dict(allele=8), 15: dict(panel=4), 16: dict(panel=5),
    17: dict(strand=7, panel=6), 18: dict(strand=4, panel=3),
}


def _tables() -> dict:
    """Per-field lookup arrays indexed by hm_code (0 = none)."""
    names = ("align", "source", "strand", "fixed", "panel", "allele")
    out = {name: np.zeros(19, dtype="int64") for name in names}
    for code, vals in _FROM.items():
        for name, val in vals.items():
            out[name][code] = val
        if code <= 13:
            out["align"][code], out["source"][code] = 1, 4  # match, panel REF/ALT
    return out


_TABLES = _tables()

def to_hm_code(status) -> pd.Series:
    """The hm_code of each variant; NA where none applies (unchecked, or blocked strand)."""
    codes, na, index = _arrays(status)
    v = {n: _values(codes, n) for n in ("chr", "pos", "allele", "align", "strand", "panel", "fixed")}
    strand, align, fixed = v["strand"], v["align"], v["fixed"]
    flipped = ((fixed & _SWAPPED) > 0) | np.isin(align, [2, 4])
    reverse = ((fixed & _RC) > 0) | np.isin(align, [3, 4])
    palin = {2: 1, 3: 3, 8: 5, 9: 7}
    out = np.zeros(len(codes), dtype="int64")
    settled = (strand == 1) & np.isin(align, [1, 2, 3, 4])
    out = np.where(settled, 10 + flipped + 2 * reverse, out)
    for s, base in palin.items():
        out = np.where(strand == s, base + flipped, out)
    # cannot-harmonise codes win over the above, in the catalogue's order
    for cond, code in [(strand == 10, 9), (strand == 4, 18), (strand == 7, 17), (v["panel"] == 5, 16),
                       ((v["panel"] == 4) | (strand == 5), 15),
                       (np.isin(v["chr"], [2, 3]) | np.isin(v["pos"], [2, 3]) | np.isin(v["allele"], [6, 7, 8]), 14)]:
        out = np.where(cond, code, out)
    na_out = na | (out == 0) | (codes < (1 << FIELDS["version"].shift))
    return _series(out, na_out, index if index is not None else pd.RangeIndex(len(codes)), name="hm_code")


def to_hm_coordinate_conversion(status) -> pd.Series:
    """``rs`` (CHR:POS from rsID), ``lo`` (lifted over) or NA."""
    codes, na, index = _arrays(status)
    fixed = _values(codes, "fixed")
    out = np.where((fixed & _FROM_RSID) > 0, "rs", np.where((fixed & _LIFTED) > 0, "lo", None))
    out = np.where(na, None, out)
    return pd.Series(out, index=index, dtype="object", name="hm_coordinate_conversion")


def from_hm_code(hm_code, coordinate_conversion=None) -> pd.Series:
    """v5 codes for hm_codes (align ``match`` and source ``panel_alleles`` for codes 1-13).

    Keeps the index of a Series ``hm_code``; ``coordinate_conversion`` is matched by position.
    """
    index = hm_code.index if isinstance(hm_code, pd.Series) else None
    hm = pd.Series(hm_code).astype("Int64").reset_index(drop=True)
    na = (hm.isna() | ~hm.isin(list(_FROM))).fillna(True).to_numpy()
    n = len(hm)
    k = np.where(na, 0, hm.fillna(0).astype("int64").to_numpy())
    fields = {name: _TABLES[name][k] for name in _TABLES}
    if coordinate_conversion is not None:
        cc = pd.Series(coordinate_conversion).astype("string").fillna("").reset_index(drop=True)
        fields["fixed"] |= np.where(cc == "rs", _FROM_RSID, np.where(cc == "lo", _LIFTED, 0))
    codes = _pack(version=np.full(n, VERSION), **fields)
    return _series(codes, na, index if index is not None else pd.RangeIndex(n))
