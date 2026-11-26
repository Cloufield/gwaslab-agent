"""PLINK variant matching belongs to harmonization."""

import pandas as pd
import pytest

from gwaslab_agent.common.log import Log
from gwaslab_agent.harmonize import plink_match as P
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper


@pytest.fixture
def log():
    return Log(verbose=False)

# ---------------------------------------------------------------------------
# _plink_chr_to_sumstats_chr / _match_sumstats_with_ref_bim
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("plink_chr, expected", [
    ("1", 1), (" 22 ", 22), (23, 23), ("24", 24), ("25", 23), ("26", 25),
    ("0", None), ("27", None), ("", None), (None, None), (float("nan"), None),
    # Named labels (PLINK --output-chr) through the project's chromosome mapping
    ("X", 23), ("chrX", 23), ("x", 23), ("Y", 24), ("chrY", 24), ("XY", 23), ("PAR1", 23), ("PAR2", 23),
    ("MT", 25), ("M", 25), ("chrM", 25), ("chr1", 1), ("CHR22", 22), ("chrZ", None), ("chr", None),
    ("1.5", None),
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
    out, count = P._match_sumstats_with_ref_bim(ss, _ref([]), False, log)
    assert count == 0
    assert out["SNPID_bim"].tolist() == ["a"]
    assert "SNPID_bim" not in ss.columns


@pytest.mark.docs_case("gwaslab_agent.harmonize.plink_match")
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
                ["chrZ", "bad", 1, "A", "C"]])
    docs_case.describe(
        {"Summary statistics": ss.to_dict("records"), "PLINK reference": ref.to_dict("records")},
        {"Matched variants": 3, "IDs in input order": ["rs1", "rs2", "s3", "rsX", "s5"]},
    )
    out, matched = P._match_sumstats_with_ref_bim(ss, ref, True, log)
    docs_case.verify({"Matched variants": matched, "IDs in input order": out["SNPID_bim"].tolist()})
    assert "1 BIM variants have unconvertible" in log.log_text


def test_match_with_allele_needs_both_ref_alleles(log):
    ss = pd.DataFrame({"SNPID": ["s1"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"]})
    ref = _ref([["1", "dup0", 100, None, "G"], ["1", "dup1", 100, "G", "A"]])
    out, count = P._match_sumstats_with_ref_bim(ss, ref, True, log)
    assert count == 1
    assert out["SNPID_bim"].tolist() == ["dup1"]


def test_match_position_only_uses_first_variant(log):
    ss = pd.DataFrame({"SNPID": ["s1", "s2"], "CHR": [1, 2], "POS": [100.0, 5.0]})
    ref = _ref([["1", "first", "100", "A", "G"], ["1", "second", "100", "C", "T"]])
    before = ss.copy(deep=True)
    out, count = P._match_sumstats_with_ref_bim(ss, ref, False, log)
    assert count == 1
    assert out["SNPID_bim"].tolist() == ["first", "s2"]
    pd.testing.assert_frame_equal(ss, before)  # POS stays float in the input


def test_match_no_valid_or_no_overlap(log):
    ss = pd.DataFrame({"SNPID": ["s1"], "CHR": [1], "POS": [100]})
    assert P._match_sumstats_with_ref_bim(ss, _ref([["chrZ", "z", 100, "A", "G"]]), False, log)[1] == 0
    assert P._match_sumstats_with_ref_bim(ss, _ref([["1", "r", 999, "A", "G"]]), False, log)[1] == 0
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
    before = ss.copy(deep=True)
    out, count = P._match_sumstats_with_ref_bim(ss, ref, True, log)
    assert count == 3
    pd.testing.assert_frame_equal(ss, before)
    assert out["SNPID_bim"].tolist() == ["first", "first", "other-pair", "no_ea", "no_pos", "no_chr"]
    assert out["SNPID_bim"].dtype == ss["SNPID"].dtype
    assert out.index.tolist() == [8, 8, 3, 1, 2, 4]


def test_match_named_chromosomes(log):
    """A PLINK reference written with chromosome names (X, chrX, MT) matches numeric study CHR."""
    ss = pd.DataFrame({"SNPID": ["x1", "x2", "m1", "y1"], "CHR": [23, 23, 25, 24], "POS": [10, 20, 30, 40]})
    ref = _ref([["X", "rsX1", 10, "A", "G"], ["chrX", "rsX2", 20, "A", "G"],
                ["MT", "rsM", 30, "A", "G"], ["Y", "rsY", 40, "A", "G"]])
    out, count = P._match_sumstats_with_ref_bim(ss, ref, False, log)
    assert count == 4
    assert out["SNPID_bim"].tolist() == ["rsX1", "rsX2", "rsM", "rsY"]
