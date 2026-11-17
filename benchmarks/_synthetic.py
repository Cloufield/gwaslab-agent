"""Synthetic sumstats for the §7.1 accelerator benchmarks (ARCHITECTURE.md §8 step 8).

Generator style of ``bench_frames_conversion.py``: fixed seed, realistic SNPID / rsID /
allele / CHR strings, and a small share of dirty values so the fix functions do work.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

BASES = np.array(["A", "C", "G", "T"])
INDELS = np.array(["AT", "CAG", "GTT", "TA", "ACGT", "AAT", "CTC"])
BAD = np.array(["N", "I", "D", "-", "0"])
JUNK_CHR = np.array(["chrUn", "GL000192.1", "NA", "0", "chr6_cox_hap2"])


def _alleles(rng, n, indel_share=0.05, lower_share=0.01, bad_share=0.002):
    out = BASES[rng.integers(0, 4, n)].astype(object)
    idx = rng.random(n) < indel_share
    out[idx] = INDELS[rng.integers(0, len(INDELS), idx.sum())]
    low = rng.random(n) < lower_share
    out[low] = np.char.lower(out[low].astype(str))
    bad = rng.random(n) < bad_share
    out[bad] = BAD[rng.integers(0, len(BAD), bad.sum())]
    return out


def make_sumstats(n: int, *, dirty: bool = True, seed: int = 1, status: int = 1999999) -> pd.DataFrame:
    """A table in the state ``load`` returns it (CHR string when dirty, EA/NEA categorical).

    Rows are in random order, as in most raw files; ~1% share CHR/POS with an earlier row.
    """
    rng = np.random.default_rng(seed)
    chr_num = rng.integers(1, 26, n)
    pos = rng.integers(1, 250_000_000, n)
    dup = rng.random(n) < 0.01
    src = rng.integers(0, n, dup.sum())
    chr_num[dup] = chr_num[src]
    pos[dup] = pos[src]
    ea = _alleles(rng, n)
    nea = _alleles(rng, n)
    chr_label = chr_num.astype(str).astype(object)
    chr_label[chr_num == 23] = "X"
    chr_label[chr_num == 24] = "Y"
    chr_label[chr_num == 25] = "MT"
    if dirty:
        pref = rng.random(n) < 0.3
        chr_label[pref] = np.char.add("chr", chr_label[pref].astype(str))
        junk = rng.random(n) < 0.001
        chr_label[junk] = JUNK_CHR[rng.integers(0, len(JUNK_CHR), junk.sum())]
    snpid = pd.Series(chr_label.astype(str)).str.cat(
        [pd.Series(pos.astype(str)), pd.Series(nea.astype(str)), pd.Series(ea.astype(str))], sep=":")
    rsid = pd.Series(np.char.add("rs", rng.integers(1, 900_000_000, n).astype(str)))
    if dirty:
        sep_ = rng.random(n) < 0.02
        snpid[sep_] = snpid[sep_].str.replace(":", "_")
        snpid[rng.random(n) < 0.001] = "NA"
        mix = rng.random(n) < 0.01
        rsid[mix] = snpid[mix]
        rsid[rng.random(n) < 0.001] = "."
    return pd.DataFrame({
        "SNPID": snpid.astype("string[pyarrow]"),
        "rsID": rsid.astype("string[pyarrow]"),
        "CHR": pd.Series(chr_label).astype("string[pyarrow]") if dirty else pd.Series(chr_num, dtype="Int64"),
        "POS": pd.Series(pos, dtype="Int64"),
        "EA": pd.Categorical(ea),
        "NEA": pd.Categorical(nea),
        "EAF": rng.random(n),
        "BETA": rng.normal(size=n),
        "SE": rng.random(n),
        "P": rng.random(n),
        "N": pd.Series(rng.integers(1000, 500000, n), dtype="Int64"),
        "STATUS": pd.Series(np.full(n, status), dtype="Int64"),
    })
