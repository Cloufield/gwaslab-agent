"""LD score kernel against brute force and a port of the LDSC 1.0.1 ``--l2`` loop."""

from __future__ import annotations

import numpy as np
import pytest

from gwaslab_agent.algorithm.ld.ldscore import (
    hardcall_maf,
    ld_scores,
    ldsc_window_lefts,
    ldscore_snp_filter,
    pair_counts,
    standardize_hardcalls,
    unbiased_r2,
    window_lefts,
    window_rights,
)
from _support.ldsc_l2_reference import (
    brute_force_l2,
    cor_sum_var_blocks,
    get_block_lefts,
    snp_filter,
    standardize,
)


def _panel(rng, n, m, missing=0.03):
    """SNPs x samples calls with LD between neighbours and some missing calls (-9)."""
    calls = rng.binomial(2, rng.uniform(0.02, 0.5, m)[:, None], (m, n)).astype(np.int8)
    for j in range(1, m):
        copy = rng.random(n) < 0.6
        calls[j, copy] = calls[j - 1, copy]
    calls[rng.random((m, n)) < missing] = -9
    return calls


def _positions(rng, m):
    steps = rng.integers(0, 5000, m)
    steps[rng.random(m) < 0.02] += 200_000  # gaps that empty the window
    return np.cumsum(steps)


def _counts(calls):
    return np.stack([(calls == g).sum(axis=1) for g in (0, 1, 2)] + [(calls < 0).sum(axis=1)], axis=1)


def _reader(x):
    return lambda start, stop: x[start:stop]


def test_unbiased_r2_hand_value():
    # 0.5^2 - (1 - 0.5^2) / (12 - 2) = 0.25 - 0.075
    assert unbiased_r2(np.array([0.5, 1.0, 0.0]), 12) == pytest.approx([0.175, 1.0, -0.1])


@pytest.mark.parametrize("max_dist", [0, 1, 1500, 10_000, 1e12])
def test_window_lefts_match_ldsc(max_dist):
    rng = np.random.default_rng(1)
    coords = np.cumsum(rng.integers(0, 3000, 500))  # with ties
    assert np.array_equal(window_lefts(coords, max_dist), get_block_lefts(coords, max_dist))


def test_window_lefts_reject_unsorted():
    with pytest.raises(ValueError, match="sorted"):
        window_lefts([3, 1, 2], 1)


def test_standardize_and_filter_match_ldsc():
    rng = np.random.default_rng(2)
    calls = _panel(rng, 97, 300, missing=0.1)
    calls[5] = 1  # all heterozygous
    calls[6] = 0  # monomorphic
    calls[7, :] = -9  # all missing
    calls[8, :50] = 1
    calls[8, 50:] = -9  # heterozygous or missing
    upstream = np.where(calls < 0, 9, calls).T
    keep, freq = snp_filter(upstream, maf_min=0.01)
    ours = ldscore_snp_filter(_counts(calls), maf_min=0.01)
    assert np.array_equal(np.flatnonzero(ours), keep)
    assert np.allclose(hardcall_maf(_counts(calls))[keep], np.minimum(freq, 1 - freq))
    assert not ours[[5, 6, 7, 8]].any()
    assert np.allclose(standardize_hardcalls(calls[keep]).T, standardize(upstream[:, keep]), atol=1e-12)


@pytest.mark.parametrize("seed", range(6))
def test_exact_window_equals_brute_force(seed):
    rng = np.random.default_rng(seed)
    n, m = int(rng.integers(20, 150)), int(rng.integers(1, 350))
    x = standardize_hardcalls(_panel(rng, n, m))
    pos = _positions(rng, m)
    annot = rng.binomial(1, 0.3, (m, 3)).astype(float)
    annot[:, 0] = rng.random(m) * (rng.random(m) < 0.2)  # continuous and sparse
    for max_dist in (0, 2000, 30_000, 1e12):
        expected = brute_force_l2(x.T, pos, max_dist, annot)
        lefts = window_lefts(pos, max_dist)
        for chunk_size in (1, 7, 64, 1000):
            got = ld_scores(_reader(x), lefts, annot, n, chunk_size=chunk_size)
            np.testing.assert_allclose(got, expected, rtol=0, atol=1e-9)


@pytest.mark.parametrize("ldsc_chunk", [1, 10, 50])
def test_ldsc_mode_reproduces_ldsc_loop(ldsc_chunk):
    rng = np.random.default_rng(10 + ldsc_chunk)
    for _ in range(4):
        n, m = int(rng.integers(20, 150)), int(rng.integers(1, 400))
        x = standardize_hardcalls(_panel(rng, n, m))
        pos = _positions(rng, m)
        annot = rng.binomial(1, 0.4, (m, 2)).astype(float)
        for max_dist in (0, 5000, 40_000, 1e12):
            expected = cor_sum_var_blocks(x.T.copy(), get_block_lefts(pos, max_dist), ldsc_chunk, annot)
            lefts = ldsc_window_lefts(window_lefts(pos, max_dist), ldsc_chunk)
            got = ld_scores(_reader(x), lefts, annot, n, chunk_size=int(rng.integers(1, 300)))
            np.testing.assert_allclose(got, expected, rtol=0, atol=1e-9)


def _sparse_annot(rng, m):
    """Clustered binary annotation (gene windows) plus a sparse continuous one."""
    binary = np.zeros(m)
    for start in rng.choice(max(m, 1), max(1, m // 60), replace=True):
        binary[start:start + 12] = 1
    return np.column_stack([binary, rng.random(m) * (rng.random(m) < 0.05)])


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("path", ["dense", "targeted", "auto"])
def test_paths_agree_with_brute_force_for_targets_and_sparse_annotations(seed, path):
    rng = np.random.default_rng(100 + seed)
    n, m = int(rng.integers(20, 150)), int(rng.integers(1, 350))
    x = standardize_hardcalls(_panel(rng, n, m))
    pos = _positions(rng, m)
    targets = rng.random(m) < rng.choice([0.05, 0.3, 1.0])
    for annot in (None, _sparse_annot(rng, m)):
        for max_dist in (0, 2000, 30_000, 1e12):
            expected = brute_force_l2(x.T, pos, max_dist, annot)
            for chunk_size in (1, 7, 64, 1000):
                got = ld_scores(_reader(x), window_lefts(pos, max_dist), annot, n, targets=targets,
                                chunk_size=chunk_size, path=path)
                np.testing.assert_allclose(got[targets], expected[targets], rtol=0, atol=1e-9)
                assert np.isnan(got[~targets]).all()


@pytest.mark.parametrize("ldsc_chunk", [10, 50])
def test_targeted_path_reproduces_ldsc_loop(ldsc_chunk):
    rng = np.random.default_rng(20 + ldsc_chunk)
    for _ in range(4):
        n, m = int(rng.integers(20, 150)), int(rng.integers(1, 400))
        x = standardize_hardcalls(_panel(rng, n, m))
        pos = _positions(rng, m)
        annot = _sparse_annot(rng, m)
        targets = rng.random(m) < 0.2
        for max_dist in (0, 5000, 40_000, 1e12):
            expected = cor_sum_var_blocks(x.T.copy(), get_block_lefts(pos, max_dist), ldsc_chunk, annot)
            lefts = ldsc_window_lefts(window_lefts(pos, max_dist), ldsc_chunk)
            got = ld_scores(_reader(x), lefts, annot, n, targets=targets, chunk_size=int(rng.integers(1, 300)),
                            path="targeted")
            np.testing.assert_allclose(got[targets], expected[targets], rtol=0, atol=1e-9)


def test_window_rights_and_pair_counts():
    lefts = window_lefts([0, 1, 2, 10, 11], 1)  # [0, 0, 1, 3, 3]
    assert list(window_rights(lefts)) == [2, 3, 3, 5, 5]
    everything = np.ones(5, dtype=bool)
    # dense: 1 + 2 + 2 + 1 + 2 window pairs; targeted: every SNP with its two-sided window
    assert pair_counts(lefts, everything, everything) == (8, 2 + 3 + 2 + 2 + 2)
    one_target = np.array([False, False, False, True, False])
    one_source = np.array([True, False, False, False, False])
    assert pair_counts(lefts, one_target, everything) == (8, 2)
    assert pair_counts(lefts, everything, one_source) == (3, 2)


def test_auto_path_takes_the_targeted_path_for_few_targets(monkeypatch):
    import gwaslab_agent.algorithm.ld.ldscore as kernel

    rng = np.random.default_rng(8)
    x = standardize_hardcalls(_panel(rng, 60, 300))
    lefts = window_lefts(np.arange(300), 40)
    called = []
    monkeypatch.setattr(kernel, "_targeted", lambda *a: called.append("targeted") or np.zeros((300, 1)))
    monkeypatch.setattr(kernel, "_dense", lambda *a: called.append("dense") or np.zeros((300, 1)))
    ld_scores(_reader(x), lefts, None, 60, targets=np.arange(300) % 10 == 0)
    ld_scores(_reader(x), lefts, None, 60)
    sparse = np.zeros((300, 1))
    sparse[::20] = 1
    ld_scores(_reader(x), lefts, sparse, 60)
    assert called == ["targeted", "dense", "targeted"]


def test_ld_scores_reject_non_finite_annotations():
    with pytest.raises(ValueError, match="finite"):
        ld_scores(_reader(np.zeros((2, 5))), [0, 0], np.array([[1.0], [np.nan]]), 5)


def test_ldsc_mode_differs_from_exact_near_window_edges():
    rng = np.random.default_rng(4)
    x = standardize_hardcalls(_panel(rng, 200, 600))
    lefts = window_lefts(np.cumsum(rng.integers(100, 3000, 600)), 50_000)
    exact = ld_scores(_reader(x), lefts, None, 200)
    ldsc = ld_scores(_reader(x), ldsc_window_lefts(lefts, 50), None, 200)
    assert np.abs(exact - ldsc).max() > 0.01
    assert np.array_equal(ld_scores(_reader(x), ldsc_window_lefts(lefts, 1), None, 200), exact)


def test_single_precision_is_close():
    rng = np.random.default_rng(5)
    x = standardize_hardcalls(_panel(rng, 300, 400))
    lefts = window_lefts(np.arange(400), 50)
    double = ld_scores(_reader(x), lefts, None, 300)
    single = ld_scores(lambda s, e: x[s:e].astype(np.float32), lefts, None, 300, dtype=np.float32)
    np.testing.assert_allclose(single, double, rtol=1e-4, atol=1e-3)


def test_all_zero_annotation_gives_zero():
    rng = np.random.default_rng(6)
    x = standardize_hardcalls(_panel(rng, 50, 120))
    annot = np.zeros((120, 1))
    annot[:10] = 1
    got = ld_scores(_reader(x), window_lefts(np.arange(120), 5), annot, 50, chunk_size=8)
    assert np.all(got[20:] == 0)


@pytest.mark.parametrize("lefts", [[0, 1, 0], [0, 2, 2], [-1, 0, 0]])
def test_ld_scores_reject_invalid_lefts(lefts):
    with pytest.raises(ValueError, match="lefts"):
        ld_scores(_reader(np.zeros((3, 5))), lefts, None, 5)
