"""``ops.merge.merge_studies`` (polars joins, ARCHITECTURE.md §7.1) against a pandas oracle (§5.7).

The oracle restates the docstring with dictionaries: a variant is (CHR, POS, allele set); its
alleles are those of the first study that has it; in later studies a swapped variant has BETA
and Z negated and EAF complemented; SE, P and N are unchanged. Union or intersection follows
``keep_all_variants``. Studies are random subsets of a pool with random allele swaps, their
own statistics and shuffled rows.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support import edge_cases
from _support.compare import assert_series_close, tolerance, unchanged
from gwaslab.common.log import Log
from gwaslab.ops.merge import merge_studies

# Pool: the 8 base SNPs plus a second allele pair at the first SNP's position (multiallelic)
# and an insertion at a new position. No palindromic pairs: their orientation is ambiguous.
POOL = [(c, p, ea, nea) for c, p, ea, nea in zip(*(edge_cases.base_frame()[k].astype(object)
                                                    for k in ("CHR", "POS", "EA", "NEA")))]
POOL += [(POOL[0][0], POOL[0][1], "C", "T"), (4, 777_777, "AT", "A")]
STATS = ("EAF", "BETA", "SE", "Z", "P", "N")


@st.composite
def studies(draw):
    n_studies = draw(st.integers(2, 3))
    out = []
    for _ in range(n_studies):
        idx = draw(st.lists(st.integers(0, len(POOL) - 1), min_size=1, max_size=len(POOL), unique=True))
        swap = draw(st.lists(st.booleans(), min_size=len(idx), max_size=len(idx)))
        seed = draw(st.integers(0, 2**16))
        out.append((idx, swap, seed))
    return out


def _study(idx, swap, seed) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for i, s in zip(idx, swap):
        c, p, ea, nea = POOL[i]
        if s:
            ea, nea = nea, ea
        beta, se = float(rng.normal(0, 0.1)), float(rng.uniform(0.01, 0.05))
        rows.append({"CHR": c, "POS": p, "EA": ea, "NEA": nea, "EAF": float(rng.uniform(0.05, 0.95)),
                     "BETA": beta, "SE": se, "Z": beta / se, "P": float(rng.uniform(0, 1)),
                     "N": int(rng.integers(1000, 5000))})
    df = pd.DataFrame(rows).sample(frac=1, random_state=seed % 1000).reset_index(drop=True)
    from gwaslab.schema.status import new_status

    df["SNPID"] = pd.array([f"{c}:{p}:{nea}:{ea}" for c, p, ea, nea in
                            zip(df.CHR, df.POS, df.EA, df.NEA)], dtype="string[pyarrow]")
    df = df.astype({"CHR": "Int64", "POS": "Int64", "N": "Int64"})
    df["EA"], df["NEA"] = pd.Categorical(df["EA"]), pd.Categorical(df["NEA"])
    df["STATUS"] = new_status(len(df))
    return df[["SNPID", "CHR", "POS", "EA", "NEA", "STATUS", *STATS]]


def oracle(frames: list[pd.DataFrame], keep_all: bool) -> pd.DataFrame:
    keys: dict[tuple, tuple[str, str]] = {}  # key -> reference (EA, NEA)
    present = []
    for df in frames:
        seen = {}
        for r in df.itertuples(index=False):
            key = (int(r.CHR), int(r.POS), frozenset((r.EA, r.NEA)))
            keys.setdefault(key, (r.EA, r.NEA))
            seen[key] = r
        present.append(seen)
    rows = []
    for key, (ref_ea, ref_nea) in keys.items():
        if not keep_all and not all(key in s for s in present):
            continue
        row = {"CHR": key[0], "POS": key[1], "EA": ref_ea, "NEA": ref_nea}
        for i, seen in enumerate(present, 1):
            r = seen.get(key)
            for col in STATS:
                v = getattr(r, col) if r is not None else np.nan
                if r is not None and r.EA != ref_ea:
                    v = -v if col in ("BETA", "Z") else (1 - v if col == "EAF" else v)
                row[f"{col}_{i}"] = v
        rows.append(row)
    cols = ["CHR", "POS", "EA", "NEA"] + [f"{c}_{i}" for i in range(1, len(frames) + 1) for c in STATS]
    return pd.DataFrame(rows, columns=cols)


def _sorted(df: pd.DataFrame) -> pd.DataFrame:
    df = df.assign(EA=df["EA"].astype(str), NEA=df["NEA"].astype(str))
    return df.sort_values(["CHR", "POS", "EA", "NEA"], kind="stable").reset_index(drop=True)


@settings(max_examples=120, deadline=None)
@given(studies(), st.booleans())
def test_merge_matches_oracle(spec, keep_all):
    frames = [_study(*s) for s in spec]
    with unchanged(*frames):
        merged = merge_studies(frames, keep_all_variants=keep_all, log=Log(verbose=False))
    want = oracle(frames, keep_all)
    got, want = _sorted(merged), _sorted(want)
    assert len(got) == len(want), (len(got), len(want))
    for col in ("CHR", "POS", "EA", "NEA"):
        assert got[col].astype(object).tolist() == want[col].astype(object).tolist(), col
    for i in range(1, len(frames) + 1):
        for col in STATS:
            name = f"{col}_{i}"
            assert_series_close(got[name].astype("float64"), want[name].astype("float64"),
                                tolerance(col, "float64") or (0.0, 0.0), name=name)


def test_merge_sorted_by_position_and_order_independent_keys():
    a, b = _study(list(range(10)), [False] * 10, 1), _study([9, 3, 0], [True, False, True], 2)
    m = merge_studies([a, b], log=Log(verbose=False))
    pos = list(zip(m["CHR"].astype(int), m["POS"].astype(int)))
    assert pos == sorted(pos)
    m_rev = merge_studies([b, a], log=Log(verbose=False))
    key = lambda d: sorted(zip(d.CHR.astype(int), d.POS.astype(int), d.EA.astype(str), d.NEA.astype(str)))  # noqa: E731
    assert len(m) == len(m_rev) == 10
    # the alleles follow the first study, so the reversed merge orients swapped variants the other way
    assert {(c, p) for c, p, _, _ in key(m)} == {(c, p) for c, p, _, _ in key(m_rev)}
