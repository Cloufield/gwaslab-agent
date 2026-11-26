"""L0 schema: convert between v4 7-digit STATUS codes and v5 field codes.

``from_legacy`` reads a v4 code into fields; ``to_legacy`` writes the v4 code of a v5 code.
``to_legacy(from_legacy(c)) == c`` for every code v4 writes, except the merges in
``LEGACY_MERGES`` (values v4 never writes, or combinations v4 cannot produce). Mappings follow
what the v4 writers emit (test/golden/status_v4), not only the v4 docs:

- digit 3 (rsID, SNPID) and digit 4 (CHR, POS) are pairs of valid / invalid / unknown;
- digit 5 ``3`` is a normalized indel, or a SNP trimmed by ``normalize_allele`` (its digit 7
  is then a SNP value); with ``ea``/``nea`` the allele type is read from the alleles;
- digit 6 ``6`` (indel, both alleles on REF) with digit 7 ``3``/``6``/``4`` is an indel whose
  orientation was settled by panel allele frequencies (``source = panel_af``);
- digit 7 ``0`` is "not palindromic" for any single-character allele pair; FASTA-settled
  indels keep ``9`` after ``infer_strand``.
"""
from __future__ import annotations


import numpy as np
import pandas as pd

from gwaslab_agent.schema.status.code import _arrays, _series
from gwaslab_agent.schema.status.fields import FIELDS, LEGACY_BUILD, LEGACY_MAX, VERSION

_V, _I, _U = 1, 2, 0  # valid / invalid / unknown states of the v4 pair digits
# digit 3 → (rsID, SNPID) states and digit 4 → (CHR, POS) states
_D3 = {0: (_V, _V), 1: (_V, _I), 2: (_I, _V), 3: (_I, _I), 4: (_V, _V), 5: (_V, _U), 6: (_U, _V),
       7: (_I, _U), 8: (_U, _I), 9: (_U, _U)}
_D4 = {0: (_V, _V), 1: (_U, _U), 2: (_I, _I), 3: (_I, _V), 4: (_V, _I), 5: (_V, _U), 6: (_U, _V),
       7: (_I, _U), 8: (_U, _I), 9: (_U, _U)}
# state → field value: rsid invalid is 4, snpid invalid is "other" (2); chr/pos keep the state
_RSID_OF, _SNPID_OF, _COORD_OF = np.array([0, 1, 4]), np.array([0, 1, 2]), np.array([0, 1, 2])
_D5 = np.array([1, 2, 3, 9, 9, 5, 7, 8, 0, 0])            # digit 5 → allele
_D6_ALIGN = np.array([1, 1, 1, 2, 3, 4, 5, 6, 7, 0])      # digit 6 → align
_D6_FIXED = np.array([0, 0x01, 0x02, 0, 0, 0, 0, 0, 0, 0])
_D7_STRAND = np.array([1, 2, 3, 0, 0, 3, 0, 4, 5, 0])     # digit 7 → strand (not indel)
_BUILD_FROM = {v: k for k, v in LEGACY_BUILD.items()}

#: v4 codes that do not convert back unchanged: ``(digit, value, when, why)``; ``when`` is
#: ``None`` or ``(other digit, values)`` restricting the case. v4 never writes these.
LEGACY_MERGES = [
    (1, None, None, "build digits other than 13, 19, 38, 97, 98, 99 become 99"),
    (3, 4, None, "rsID and SNPID valid, same as 0"),
    (4, 1, None, "never written"),
    (5, 1, None, "never written; insertion becomes 3"),
    (5, 2, None, "never written; deletion becomes 3"),
    (5, 4, None, "transient: fix_allele turns it into 3"),
    (5, 7, None, "never written; becomes 6"),
    (5, 8, None, "never written"),
    (6, 7, None, "never written; rc ambiguous becomes 8"),
    (7, 3, (6, (0, 1, 2, 3, 4, 5, 7, 8, 9)), "indel orientation from AF needs digit 6 = 6"),
    (7, 4, (6, (0, 1, 2, 3, 4, 5, 7, 8, 9)), "indel orientation from AF needs digit 6 = 6"),
    (7, 6, (6, (0, 1, 2, 3, 4, 5, 7, 8, 9)), "indel orientation from AF needs digit 6 = 6"),
    (7, 0, (6, (6,)), "SNP strand values need digit 6 != 6"),
    (7, 1, (6, (6,)), "SNP strand values need digit 6 != 6"),
    (7, 2, (6, (6,)), "SNP strand values need digit 6 != 6"),
    (7, 5, (6, (6,)), "SNP strand values need digit 6 != 6"),
    (7, 0, (5, (1, 2, 4, 5)), "not palindromic needs single-character alleles"),
]


def _digits(codes: np.ndarray) -> dict:
    return {"build": codes // 10 ** 5, **{d: (codes // 10 ** (7 - d)) % 10 for d in range(3, 8)}}


def _pack(**values) -> np.ndarray:
    out = None
    for name, vals in values.items():
        f = FIELDS[name]
        part = (np.asarray(vals, dtype="int64") & f.mask) << f.shift
        out = part if out is None else out | part
    return out


def _allele_from_alleles(allele, d5, ea, nea):
    """Refine digit-5 values 3, 4 and 6 from the allele strings."""
    ea = pd.Series(ea).astype("string").reset_index(drop=True)
    nea = pd.Series(nea).astype("string").reset_index(drop=True)
    le, ln = ea.str.len().fillna(0).to_numpy(), nea.str.len().fillna(0).to_numpy()
    indel_like = np.isin(d5, [3, 4])
    allele = np.where(indel_like & (le == 1) & (ln == 1), 1, allele)
    allele = np.where(indel_like & (le > ln), 2, allele)
    allele = np.where(indel_like & (le < ln) & (le > 0), 3, allele)
    missing = (ea.isna() | nea.isna()).to_numpy()
    same = (ea == nea).fillna(False).to_numpy()
    allele = np.where((d5 == 6) & same, 6, allele)
    return np.where((d5 == 6) & missing, 8, allele)


def _from_digits(dg: dict, ea=None, nea=None) -> dict:
    d5, d6, d7 = dg[5], dg[6], dg[7]
    rsid = _RSID_OF[np.array([_D3[d][0] for d in range(10)])[dg[3]]]
    snpid = _SNPID_OF[np.array([_D3[d][1] for d in range(10)])[dg[3]]]
    chr_ = _COORD_OF[np.array([_D4[d][0] for d in range(10)])[dg[4]]]
    pos = _COORD_OF[np.array([_D4[d][1] for d in range(10)])[dg[4]]]
    build = np.array([_BUILD_FROM.get(int(b), 0) for b in range(100)])[dg["build"]]
    align, fixed = _D6_ALIGN[d6], _D6_FIXED[d6]
    source = np.where(align > 0, 1, 0)
    indel_amb = d6 == 6
    strand = np.where(indel_amb, np.where(d7 == 9, 0, 1), _D7_STRAND[d7])
    fixed = fixed | np.where(~indel_amb & (d7 == 2), 0x04, 0)
    panel = np.where(d7 == 8, 4, np.where(indel_amb & (d7 == 7), 3, 0))
    by_af = indel_amb & np.isin(d7, [3, 4, 6])
    align = np.where(by_af, np.where(d7 == 6, 2, 1), align)
    source = np.where(by_af, 2, source)
    fixed = fixed | np.where(by_af & (d7 == 4), 0x01, 0)
    allele = _D5[d5]
    snp_value = ~indel_amb & np.isin(d7, [0, 1, 2, 5, 7, 8])  # digit 7 says it is a SNP
    trimmed = (d5 == 3) & snp_value
    allele = np.where(trimmed, 1, allele)
    if ea is not None and nea is not None:
        allele = _allele_from_alleles(allele, d5, ea, nea)
    fixed = fixed | np.where((d5 == 3) & (allele == 1), 0x08, 0)
    return dict(build=build, rsid=rsid, snpid=snpid, chr=chr_, pos=pos, allele=allele, align=align,
                source=source, strand=strand, panel=panel, fixed=fixed)


def _kinds(codes: np.ndarray, na: np.ndarray) -> tuple:
    """``(legacy, current)`` masks; raises ``ValueError`` for codes that are neither."""
    legacy = ~na & (codes >= 10 ** 6) & (codes < LEGACY_MAX)
    current = ~na & ((codes >> FIELDS["version"].shift) > 0)
    bad = ~na & ~legacy & ~current
    if bad.any():
        raise ValueError(f"{int(bad.sum())} STATUS values are neither v4 7-digit nor v5 codes, "
                         f"e.g. {int(codes[bad][0])}")
    return legacy, current


def from_legacy(status, ea=None, nea=None, log=None) -> pd.Series:
    """v5 codes for v4 7-digit codes; v5 codes and NA pass through.

    ``ea``/``nea`` (aligned with ``status``) refine the allele type of digit-5 values 3, 4 and 6.
    Codes that are neither v4 nor v5 raise ``ValueError``.
    """
    codes, na, index = _arrays(status)
    legacy, _ = _kinds(codes, na)
    fields = _from_digits(_digits(np.where(legacy, codes, 9999999)), ea, nea)
    packed = _pack(version=np.full(len(codes), VERSION), **fields)
    out = np.where(legacy, packed, codes)
    if log is not None and legacy.any():
        log.write(f" -Converted {int(legacy.sum())} v4 STATUS codes to the v5 layout")
    return _series(out, na, index if index is not None else pd.RangeIndex(len(codes)))


def _values(codes, name):
    f = FIELDS[name]
    return (codes >> f.shift) & f.mask


def _pair_table(forward: dict, merged: int) -> np.ndarray:
    """Inverse of a pair digit map: ``table[a, b]`` is the digit of states (a, b)."""
    table = np.full((3, 3), 9)
    for d in sorted(forward, reverse=True):  # lowest digit wins
        if d != merged:
            table[forward[d]] = d
    return table


_D3_BACK = _pair_table(_D3, merged=4)
_D4_BACK = _pair_table(_D4, merged=1)


def _d67(v: dict) -> tuple:
    align, fixed, strand, source = v["align"], v["fixed"], v["strand"], v["source"]
    swapped, rc, flipped = (fixed & 0x01) > 0, (fixed & 0x02) > 0, (fixed & 0x04) > 0
    d6 = np.array([9, 0, 3, 4, 5, 6, 8, 8, 9, 9, 9, 9, 9, 9, 9, 9])[align]
    d6 = np.where((align == 1) & rc, 2, np.where((align == 1) & swapped, 1, d6))
    snp_like = ~np.isin(v["allele"], [2, 3, 4, 5, 9])
    by_strand = np.array([9, 0, 1, 5, 7, 8, 9, 8, 1, 5, 9, 9, 9, 9, 9, 9])[strand]
    d7 = np.where((strand == 1) & ~snp_like, 9, by_strand)
    d7 = np.where(np.isin(strand, [3, 9]) & flipped, 2, d7)
    amb = align == 5
    d7 = np.where(amb, np.where(strand == 0, 9, np.where(np.isin(v["panel"], [1, 2, 3]), 7, 8)), d7)
    by_af = (source == 2) & np.isin(align, [1, 2])
    d6 = np.where(by_af, 6, d6)
    d7 = np.where(by_af, np.where(align == 2, 6, np.where(swapped, 4, 3)), d7)
    return d6, d7


def to_legacy(status) -> pd.Series:
    """The v4 7-digit code of each v5 code; v4 7-digit codes and NA pass through.

    Codes that are neither v4 nor v5 raise ``ValueError``, as in ``from_legacy``. Lossy: v4 has
    no ``dup``, ``stats``, ``filled``, ``panel`` (beyond what digit 7 implies), ``source``
    ``ref_sumstats``/``panel_alleles`` or ``fixed`` ``lifted``/``from_rsid``; align ``no_ref``
    becomes unchecked and ``rc_ambiguous`` ``not_on_ref`` (ARCHITECTURE §3 ``schema/status``).
    """
    codes, na, index = _arrays(status)
    legacy, _ = _kinds(codes, na)
    v = {name: _values(codes, name) for name in FIELDS}
    rs = np.array([_U, _V, _V, _U, _I, _V, _U, _U, _U, _U, _U, _U, _U, _U, _U, _U])[v["rsid"]]  # missing: unknown
    sp = np.array([_U, _V, _I, _V, _I, _U, _U, _U, _U, _U, _U, _U, _U, _U, _U, _U])[v["snpid"]]
    ch = np.array([_U, _V, _I, _I] + [_U] * 12)[v["chr"]]
    po = np.array([_U, _V, _I, _I] + [_U] * 12)[v["pos"]]
    d5 = np.array([9, 0, 3, 3, 5, 5, 6, 6, 6, 3, 9, 9, 9, 9, 9, 9])[v["allele"]]
    d5 = np.where((v["allele"] == 1) & ((v["fixed"] & 0x08) > 0), 3, d5)
    d6, d7 = _d67(v)
    build = np.array([LEGACY_BUILD.get(b, 99) for b in range(16)])[v["build"]]
    out = build * 10 ** 5 + _D3_BACK[rs, sp] * 10 ** 4 + _D4_BACK[ch, po] * 1000 + d5 * 100 + d6 * 10 + d7
    out = np.where(legacy, codes, out)
    return _series(out, na, index if index is not None else pd.RangeIndex(len(codes)))


def legacy_view(status) -> pd.Series:
    """v4 codes for display (same as ``to_legacy``)."""
    return to_legacy(status)
