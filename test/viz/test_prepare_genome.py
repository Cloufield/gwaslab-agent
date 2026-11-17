"""gwaslab.viz.prepare.genome: cumulative genome x, offsets, ticks, spans (§8 step 8b.1)."""

import numpy as np
import pandas as pd
import pytest

from gwaslab.viz.prepare.genome import (
    chromosome_offsets,
    chromosome_spans,
    chromosome_ticks,
    genome_x,
    merge_spans,
)


def _v4_assign(sumstats, chrpad, use_rank=False, chrom="CHR", pos="POS", drop_chr_start=False, _posdiccul=None):
    """Frozen copy of the v4 ``_quick_assign_i_with_rank`` (before 8b.1), as the reference."""
    sumstats = sumstats.sort_values([chrom, pos])
    if sumstats[chrom].nunique() == 1:
        if use_rank is True:
            sumstats["_POS_RANK"] = sumstats.groupby(chrom)[pos].rank("dense", ascending=True)
            sumstats["i"] = sumstats["_POS_RANK"]
        else:
            sumstats["i"] = sumstats[pos]
        sumstats["_ID"] = range(len(sumstats))
        sumstats = sumstats.set_index("_ID")
        chrom_df = sumstats.groupby(chrom)["i"].agg(lambda x: (x.min() + x.max()) / 2)
        sumstats["i"] = np.floor(pd.to_numeric(sumstats["i"], errors="coerce")).astype("Int64")
        return sumstats, chrom_df
    if use_rank is True:
        sumstats["_POS_RANK"] = sumstats.groupby(chrom)[pos].rank("dense", ascending=True)
        pos = "_POS_RANK"
    sumstats["_ID"] = range(len(sumstats))
    sumstats = sumstats.set_index("_ID")
    posdic = sumstats.groupby(chrom)[pos].max()
    chrom_numeric = pd.to_numeric(sumstats[chrom], errors="coerce")
    max_chr = int(chrom_numeric.max(skipna=True))
    if _posdiccul is None:
        posdiccul = posdic.to_dict()
        posdiccul = {i: posdiccul.get(i, 0) for i in range(max_chr + 1)}
        for i in range(1, max_chr + 1):
            posdiccul[i] = posdiccul[i - 1] + posdiccul[i] + sumstats[pos].max() * chrpad
    else:
        posdiccul = _posdiccul
    chrom_int = chrom_numeric.astype("Int64")
    sumstats["_ADD"] = (chrom_int - 1).map(pd.Series(posdiccul))
    if drop_chr_start:
        posdiccul_min = sumstats.groupby(chrom)[pos].min().to_dict()
        posdiccul_min = {i: posdiccul_min.get(i, 0) for i in range(max_chr + 1)}
        for i in range(1, max_chr + 1):
            posdiccul_min[i] = posdiccul_min[i - 1] + posdiccul_min[i]
        sumstats["_ADD"] = sumstats["_ADD"] - (chrom_int - 1).map(pd.Series(posdiccul_min))
    sumstats["i"] = sumstats[pos] + sumstats["_ADD"]
    chrom_df = sumstats.groupby(chrom)["i"].agg(lambda x: (x.min() + x.max()) / 2)
    sumstats["i"] = np.floor(pd.to_numeric(sumstats["i"], errors="coerce")).astype("Int64")
    return sumstats, chrom_df


def _random_sumstats(seed=1, n=3000, chroms=(1, 2, 3, 5, 7, 22, 23)):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({
        "SNPID": [f"v{i}" for i in range(n)],
        "CHR": rng.choice(chroms, n).astype("int64"),
        "POS": rng.integers(1_000, 250_000_000, n).astype("int64"),
        "MLOG10P": rng.exponential(1.0, n),
    })


def test_offsets_hand_example():
    df = pd.DataFrame({"CHR": [1, 1, 3], "POS": [100, 1000, 500]})
    off = chromosome_offsets(df, chrpad=0.1)
    # pad = 0.1 * max POS (1000) = 100; chr2 absent contributes 0 bp but one pad
    assert off == {1: 0, 2: 1100.0, 3: 1200.0}
    x = genome_x(df, chrpad=0.1)
    assert list(x) == [100.0, 1000.0, 1700.0]
    assert df.columns.tolist() == ["CHR", "POS"]  # input not modified


def test_single_chromosome_keeps_bp():
    df = pd.DataFrame({"CHR": [7, 7], "POS": [5000, 10]})
    assert list(genome_x(df)) == [5000.0, 10.0]


def test_shared_offsets_across_studies():
    a = pd.DataFrame({"CHR": [1, 2], "POS": [100, 50]})
    b = pd.DataFrame({"CHR": [1, 2], "POS": [400, 50]})
    off = chromosome_offsets([a, b], chrpad=0.0)
    assert off == {1: 0, 2: 400}
    assert genome_x(a, chrpad=0.0, offsets=off).iloc[1] == genome_x(b, chrpad=0.0, offsets=off).iloc[1] == 450


def test_ticks_and_spans():
    df = pd.DataFrame({"CHR": [1, 1, 2, 2, 3], "POS": [10, 30, 5, 15, 1]})
    x = genome_x(df, chrpad=0.0)
    ticks = chromosome_ticks(df["CHR"], x)
    assert ticks.to_dict() == {1: 20.0, 2: 40.0, 3: 46.0}
    spans = chromosome_spans(df["CHR"], x)
    assert spans.columns.tolist() == ["CHR", "start", "end", "centre", "tone"]
    assert spans["tone"].tolist() == [0, 1, 0]
    assert spans["end"].tolist() == [30.0, 45.0, 46.0]


@pytest.mark.parametrize("use_rank", [False, True])
@pytest.mark.parametrize("drop_chr_start", [False, True])
@pytest.mark.parametrize("chrpad", [0.0, 0.02])
def test_genome_x_identical_to_v4(use_rank, drop_chr_start, chrpad):
    df = _random_sumstats()
    ref, ref_ticks = _v4_assign(df.copy(), chrpad=chrpad, use_rank=use_rank, drop_chr_start=drop_chr_start)
    ordered = df.sort_values(["CHR", "POS"]).reset_index(drop=True)
    x = genome_x(ordered, chrpad=chrpad, use_rank=use_rank, drop_chr_start=drop_chr_start)
    assert (np.floor(x).astype("int64").to_numpy() == ref["i"].astype("int64").to_numpy()).all()
    assert np.allclose(chromosome_ticks(ordered["CHR"], x).to_numpy(), ref_ticks.to_numpy())


def test_genome_x_single_chromosome_matches_v4():
    one = _random_sumstats(chroms=(4,))
    ref, _ = _v4_assign(one.copy(), chrpad=0.02)
    x = genome_x(one.sort_values(["CHR", "POS"]).reset_index(drop=True), chrpad=0.02)
    assert (np.floor(x).astype("int64").to_numpy() == ref["i"].astype("int64").to_numpy()).all()


def test_shared_offsets_apply_to_single_chromosome_study():
    """A study with one chromosome uses the shared offsets (stacked/Miami panels align)."""
    a = pd.DataFrame({"CHR": [1, 2], "POS": [100, 50]})
    b = pd.DataFrame({"CHR": [2, 2], "POS": [10, 50]})
    off = chromosome_offsets([a, b], chrpad=0.0)
    assert genome_x(b, chrpad=0.0, offsets=off).tolist() == [110.0, 150.0]
    assert genome_x(b, chrpad=0.0).tolist() == [10.0, 50.0]


def test_merge_spans():
    s1 = pd.DataFrame({"CHR": [1, 2], "start": [0.0, 100.0], "end": [50.0, 150.0], "centre": [25.0, 125.0],
                       "tone": [0, 1]})
    s2 = pd.DataFrame({"CHR": [2, 3], "start": [90.0, 200.0], "end": [160.0, 220.0], "centre": [125.0, 210.0],
                       "tone": [0, 1]})
    m = merge_spans([s1, s2])
    assert m["CHR"].tolist() == [1, 2, 3]
    assert m["start"].tolist() == [0.0, 90.0, 200.0] and m["end"].tolist() == [50.0, 160.0, 220.0]
    assert m["centre"].tolist() == [25.0, 125.0, 210.0] and m["tone"].tolist() == [0, 1, 0]
    assert merge_spans([]).empty
