"""Correctness of ``algorithm/allele`` (palindrome, complement, indel) (ARCHITECTURE.md §5.7, L0).

Oracle: a SNP pair is palindromic exactly when one allele is the reverse complement of the
other, written here from the base-pairing table.
"""

from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from hypothesis import given, settings
from hypothesis import strategies as st

from _support.hypothesis_budget import examples

from gwaslab_agent.algorithm.allele.complement import _maketrans, reverse_complement
from gwaslab_agent.algorithm.allele.palindrome import is_indel_pair, is_palindromic_alleles, is_palindromic_pair

PAIRING = {"A": "T", "T": "A", "C": "G", "G": "C"}
BASES = "ACGT"
dna = st.text(alphabet=BASES, min_size=1, max_size=30)
PROPS = settings(max_examples=examples(200), deadline=None)


def rc_oracle(seq: str) -> str:
    return "".join(PAIRING[b] for b in reversed(seq))


@PROPS
@given(dna)
def test_reverse_complement_matches_pairing_and_is_an_involution(seq):
    assert reverse_complement(seq) == rc_oracle(seq)
    assert reverse_complement(reverse_complement(seq)) == seq
    assert len(reverse_complement(seq)) == len(seq)


def test_maketrans_handles_both_cases():
    table = _maketrans(PAIRING)
    assert b"ACGTacgt".translate(table) == b"TGCAtgca"


def test_all_snp_pairs():
    """All 16 ordered SNP pairs, scalar and vectorized, against the pairing table."""
    pairs = list(itertools.product(BASES, BASES))
    expected = [PAIRING[a] == b for a, b in pairs]
    assert [is_palindromic_pair(a, b) for a, b in pairs] == expected
    assert [is_palindromic_pair(a.lower(), b) for a, b in pairs] == expected
    ea = np.array([a for a, _ in pairs], dtype=object)
    nea = np.array([b for _, b in pairs], dtype=object)
    assert is_palindromic_alleles(ea, nea).tolist() == expected
    assert is_palindromic_alleles(np.char.lower(ea.astype(str)), nea).tolist() == expected


def test_vectorized_handles_missing_and_categorical():
    ea = pd.Categorical(["A", None, "C", "AT"])
    nea = pd.Categorical(["T", "A", None, "TA"])
    assert is_palindromic_alleles(ea, nea).tolist() == [True, False, False, False]


@PROPS
@given(dna, dna)
def test_palindrome_requires_single_bases(a, b):
    """Multi-base alleles are never classed as palindromic SNPs, even when reverse complements."""
    if len(a) > 1 or len(b) > 1:
        assert not is_palindromic_alleles(np.array([a], dtype=object), np.array([b], dtype=object))[0]


@PROPS
@given(dna, dna)
def test_palindrome_is_symmetric_and_strand_invariant(a, b):
    def pal(x, y):
        return bool(is_palindromic_alleles(np.array([x], dtype=object), np.array([y], dtype=object))[0])

    assert pal(a, b) == pal(b, a)
    assert pal(a, b) == pal(reverse_complement(a), reverse_complement(b))


@PROPS
@given(dna, dna)
def test_indel_is_a_length_difference(a, b):
    assert is_indel_pair(a, b) == (len(a) != len(b))
