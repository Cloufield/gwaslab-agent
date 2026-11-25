"""PLINK variant matching belongs to harmonization."""

import pandas as pd
import pytest

from gwaslab.common.log import Log
from gwaslab.harmonize import plink_match as P
from gwaslab.io.formats.chromosome_mapper import ChromosomeMapper


@pytest.fixture
def log():
    return Log(verbose=False)

# ---------------------------------------------------------------------------
# _plink_chr_to_sumstats_chr / _match_sumstats_with_ref_bim
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("plink_chr, expected", [
    ("1", 1), (" 22 ", 22), (23, 23), ("24", 24), ("25", 23), ("26", 25),
    ("0", None), ("27", None), ("X", None), ("", None), (None, None), (float("nan"), None),
])
def test_plink_chr_to_sumstats_chr(plink_chr, expected):
    mapper = ChromosomeMapper(species="homo sapiens", log=Log(verbose=False))
    assert P._plink_chr_to_sumstats_chr(plink_chr, mapper) == expected


def test_plink_chr_to_sumstats_chr_float():
    mapper = ChromosomeMapper(species="homo sapiens", log=Log(verbose=False))
    assert P._plink_chr_to_sumstats_chr(7.0, mapper) == 7


def _ref(rows):
    return pd.DataFrame(rows, columns=["CHR_bim", "SNPID", "POS_bim", "EA_bim", "NEA_bim"])


def test_match_empty_reference(log):
    ss = pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [10]})
    assert P._match_sumstats_with_ref_bim(ss, _ref([]), False, log) == 0
    assert ss["SNPID_bim"].tolist() == ["a"]


@pytest.mark.docs_case("gwaslab.harmonize.plink_match")
def test_match_with_alleles_same_swapped_and_mismatch(log, docs_case):
    """Match by chromosome, position and either allele order. Keep the original ID when alleles do not match."""
    ss = pd.DataFrame({"SNPID": ["s1", "s2", "s3", "s4", "s5"],
                       "CHR": [1, 1, 1, 23, 2],
                       "POS": [100, 200, 300, 400, 500],
                       "EA": ["a", "C", "G", "A", None],
                       "NEA": ["G", "t", "T", "G", "C"]})
    ref = _ref([["1", "rs1", 100, "A", "G"],
                ["1", "rs2", 200, "T", "C"],
                ["1", "rs3", 300, "A", "C"],
                ["25", "rsX", 400, "G", "A"],
                ["2", "rs5", 500, "A", "C"],
                ["MT", "bad", 1, "A", "C"]])
    docs_case.describe(
        {"Summary statistics": ss.to_dict("records"), "PLINK reference": ref.to_dict("records")},
        {"Matched variants": 3, "IDs in input order": ["rs1", "rs2", "s3", "rsX", "s5"]},
    )
    matched = P._match_sumstats_with_ref_bim(ss, ref, True, log)
    docs_case.verify({"Matched variants": matched, "IDs in input order": ss["SNPID_bim"].tolist()})
    assert "1 BIM variants have unconvertible" in log.log_text


def test_match_with_allele_needs_both_ref_alleles(log):
    ss = pd.DataFrame({"SNPID": ["s1"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"]})
    ref = _ref([["1", "dup0", 100, None, "G"], ["1", "dup1", 100, "G", "A"]])
    assert P._match_sumstats_with_ref_bim(ss, ref, True, log) == 1
    assert ss["SNPID_bim"].tolist() == ["dup1"]


def test_match_position_only_uses_first_variant(log):
    ss = pd.DataFrame({"SNPID": ["s1", "s2"], "CHR": [1, 2], "POS": [100.0, 5.0]})
    ref = _ref([["1", "first", "100", "A", "G"], ["1", "second", "100", "C", "T"]])
    assert P._match_sumstats_with_ref_bim(ss, ref, False, log) == 1
    assert ss["SNPID_bim"].tolist() == ["first", "s2"]


def test_match_no_valid_or_no_overlap(log):
    ss = pd.DataFrame({"SNPID": ["s1"], "CHR": [1], "POS": [100]})
    assert P._match_sumstats_with_ref_bim(ss, _ref([["chrZ", "z", 100, "A", "G"]]), False, log) == 0
    assert P._match_sumstats_with_ref_bim(ss, _ref([["1", "r", 999, "A", "G"]]), False, log) == 0
    assert "No valid chromosomes" in log.log_text
    assert "No matching CHR/POS" in log.log_text


@pytest.mark.parametrize("storage", ["python", "pyarrow"])
def test_match_preserves_rows_storage_and_first_compatible_id(storage, log):
    # Repeated DataFrame labels and repeated genomic coordinates are independent.
    ss = pd.DataFrame({
        "SNPID": pd.array(["same", "swapped", "other", "no_ea", "no_pos", "no_chr"], dtype=f"string[{storage}]"),
        "CHR": ["1", "1", "1", "1", "1", None],
        "POS": pd.array([20, 20, 20, 20, None, 20], dtype="Int64"),
        "EA": ["g", "A", "T", None, "G", "G"],
        "NEA": ["a", "G", "A", "A", "A", "A"],
    }, index=[8, 8, 3, 1, 2, 4])
    ref = _ref([["1", "other-pair", 20, "A", "T"], ["1", "first", 20, "A", "G"],
                ["1", "later", 20, "G", "A"], ["1", "missing", 20, None, "A"]])
    assert P._match_sumstats_with_ref_bim(ss, ref, True, log) == 3
    assert ss["SNPID_bim"].tolist() == ["first", "first", "other-pair", "no_ea", "no_pos", "no_chr"]
    assert ss["SNPID_bim"].dtype == ss["SNPID"].dtype
    assert ss.index.tolist() == [8, 8, 3, 1, 2, 4]
