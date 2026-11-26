"""
Test suite for get_lead and get_top functions with comprehensive corner cases.

Tests cover:
- All variants are significant
- Single row
- Duplicated positions
- Empty DataFrame
- No significant variants
- Identical P values
- NaN values
- Multiple chromosomes
- Edge cases for get_top
"""

import os
import sys
import unittest
import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from gwaslab_agent.sumstats.sumstats import Sumstats


class TestGetLeadCornerCases(unittest.TestCase):
    """Test corner cases for get_lead function."""
    
    def test_single_row(self):
        """Test get_lead with a single row."""
        df = pd.DataFrame({
            "CHR": [1],
            "POS": [1000000],
            "P": [1e-10],
            "MLOG10P": [10.0],
            "SNPID": ["1:1000000_A_G"],
            "EA": ["A"],
            "NEA": ["G"]
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P", 
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        self.assertEqual(len(result), 1)
        self.assertEqual(result.iloc[0]["SNPID"], "1:1000000_A_G")
    
    def test_all_significant(self):
        """Test get_lead when all variants are significant."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1, 2, 2],
            "POS": [1000000, 1001000, 2000000, 500000, 1500000],
            "P": [1e-10, 1e-9, 1e-8, 1e-11, 1e-9],
            "MLOG10P": [10.0, 9.0, 8.0, 11.0, 9.0],
            "SNPID": [f"1:{pos}_A_G" if chr == 1 else f"2:{pos}_A_G" 
                     for chr, pos in zip([1, 1, 1, 2, 2], [1000000, 1001000, 2000000, 500000, 1500000])],
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=1e-7, window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # chr1: 1.000 and 1.001 Mb form one locus, 2 Mb is 999 kb away; chr2: 1 Mb apart
        self.assertEqual(result["SNPID"].tolist(),
                         ["1:1000000_A_G", "1:2000000_A_G", "2:500000_A_G", "2:1500000_A_G"])
    
    def test_duplicated_positions(self):
        """Test get_lead with duplicated positions."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1, 1],
            "POS": [1000000, 1000000, 1000000, 2000000],
            "P": [1e-10, 1e-9, 1e-8, 1e-11],
            "MLOG10P": [10.0, 9.0, 8.0, 11.0],
            "SNPID": ["1:1000000_A_G", "1:1000000_T_C", "1:1000000_G_A", "1:2000000_A_G"],
            "EA": ["A", "T", "G", "A"],
            "NEA": ["G", "C", "A", "G"]
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # the three variants at 1 Mb form one locus led by the smallest P
        self.assertEqual(result["SNPID"].tolist(), ["1:1000000_A_G", "1:2000000_A_G"])
        self.assertEqual(result.iloc[0]["P"], 1e-10)
    
    def test_no_significant_variants(self):
        """Test get_lead when no variants are significant."""
        df = pd.DataFrame({
            "CHR": [1, 1, 2],
            "POS": [1000000, 2000000, 500000],
            "P": [0.1, 0.05, 0.01],
            "MLOG10P": [1.0, 1.3, 2.0],
            "SNPID": ["1:1000000_A_G", "1:2000000_A_G", "2:500000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        # Should return empty DataFrame or None
        if result is not None:
            self.assertEqual(len(result), 0)
    
    def test_identical_p_values(self):
        """Test get_lead with identical P values."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 1001000, 2000000],
            "P": [1e-10, 1e-10, 1e-10],
            "MLOG10P": [10.0, 10.0, 10.0],
            "SNPID": ["1:1000000_A_G", "1:1001000_A_G", "1:2000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # a tie goes to the smaller POS
        self.assertEqual(result["SNPID"].tolist(), ["1:1000000_A_G", "1:2000000_A_G"])
    
    def test_nan_values(self):
        """Test get_lead with NaN values in P and MLOG10P."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1, 1],
            "POS": [1000000, 2000000, 3000000, 4000000],
            "P": [1e-10, np.nan, 1e-9, 1e-8],
            "MLOG10P": [10.0, np.nan, 9.0, 8.0],
            "SNPID": [f"1:{pos}_A_G" for pos in [1000000, 2000000, 3000000, 4000000]],
            "EA": ["A"] * 4,
            "NEA": ["G"] * 4
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # the NaN row is not significant; the other three are 1 Mb apart
        self.assertEqual(result["POS"].tolist(), [1000000, 3000000, 4000000])
        self.assertFalse(result["P"].isna().any())
    
    def test_multiple_chromosomes(self):
        """Test get_lead across multiple chromosomes."""
        df = pd.DataFrame({
            "CHR": [1, 1, 2, 2, 3],
            "POS": [1000000, 2000000, 500000, 1500000, 800000],
            "P": [1e-10, 1e-9, 1e-11, 1e-8, 1e-9],
            "MLOG10P": [10.0, 9.0, 11.0, 8.0, 9.0],
            "SNPID": [f"{chr}:{pos}_A_G" for chr, pos in 
                      zip([1, 1, 2, 2, 3], [1000000, 2000000, 500000, 1500000, 800000])],
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # every significant variant is more than 500 kb from its neighbour
        self.assertEqual(len(result), 5)
        self.assertEqual(result["CHR"].tolist(), [1, 1, 2, 2, 3])
    
    def test_empty_dataframe(self):
        """Test get_lead with empty DataFrame."""
        df = pd.DataFrame(columns=["CHR", "POS", "P", "MLOG10P", "SNPID", "EA", "NEA"])
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, verbose=False)
        # Should return empty DataFrame or None
        if result is not None:
            self.assertEqual(len(result), 0)
    
    def test_use_p_flag(self):
        """Test get_lead with use_p=True flag."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 1001000, 2000000],
            "P": [1e-10, 1e-9, 1e-8],
            "MLOG10P": [10.0, 9.0, 8.0],
            "SNPID": ["1:1000000_A_G", "1:1001000_A_G", "1:2000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=500, use_p=True, verbose=False)
        self.assertIsNotNone(result)
        self.assertEqual(result["SNPID"].tolist(), ["1:1000000_A_G", "1:2000000_A_G"])
    
    def test_small_window_size(self):
        """Test get_lead with very small window size."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 1000100, 2000000],  # First two within 1kb
            "P": [1e-10, 1e-9, 1e-8],
            "MLOG10P": [10.0, 9.0, 8.0],
            "SNPID": ["1:1000000_A_G", "1:1000100_A_G", "1:2000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                     snpid="SNPID", ea="EA", nea="NEA", verbose=False)
        result = gl.get_lead(sig_level=5e-8, window_kb=1, verbose=False)
        self.assertIsNotNone(result)
        # With 1kb window, first two should be in same cluster
        self.assertEqual(result["SNPID"].tolist(), ["1:1000000_A_G", "1:2000000_A_G"])


class TestGetTopCornerCases(unittest.TestCase):
    """Test corner cases for get_top function."""
    
    def test_single_row(self):
        """Test get_top with a single row."""
        df = pd.DataFrame({
            "CHR": [1],
            "POS": [1000000],
            "DENSITY": [10.5],
            "SNPID": ["1:1000000_A_G"],
            "EA": ["A"],
            "NEA": ["G"]
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID", 
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        self.assertEqual(len(result), 1)
        self.assertEqual(result.iloc[0]["SNPID"], "1:1000000_A_G")
    
    def test_all_same_density(self):
        """Test get_top when all variants have the same density."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 1001000, 2000000],
            "DENSITY": [5.0, 5.0, 5.0],
            "SNPID": ["1:1000000_A_G", "1:1001000_A_G", "1:2000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # Should still select leads even with identical density
        self.assertGreater(len(result), 0)
    
    def test_duplicated_positions(self):
        """Test get_top with duplicated positions."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1, 1],
            "POS": [1000000, 1000000, 1000000, 2000000],
            "DENSITY": [10.0, 8.0, 9.0, 11.0],
            "SNPID": ["1:1000000_A_G", "1:1000000_T_C", "1:1000000_G_A", "1:2000000_A_G"],
            "EA": ["A", "T", "G", "A"],
            "NEA": ["G", "C", "A", "G"]
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # Should handle duplicates and select the one with highest density
        self.assertGreater(len(result), 0)
        pos_1m_results = result[result["POS"] == 1000000]
        if len(pos_1m_results) > 0:
            # Should have the highest density
            self.assertEqual(pos_1m_results.iloc[0]["DENSITY"], 10.0)
    
    def test_no_variants_above_threshold(self):
        """Test get_top when no variants pass the threshold."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 2000000, 3000000],
            "DENSITY": [1.0, 2.0, 3.0],
            "SNPID": ["1:1000000_A_G", "1:2000000_A_G", "1:3000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", min_value=100.0, window_kb=500, verbose=False)
        # Should return None or empty DataFrame when threshold too high
        if result is not None:
            self.assertEqual(len(result), 0)
    
    def test_nan_values(self):
        """Test get_top with NaN values in the metric column."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1, 1],
            "POS": [1000000, 2000000, 3000000, 4000000],
            "DENSITY": [10.0, np.nan, 9.0, 8.0],
            "SNPID": [f"1:{pos}_A_G" for pos in [1000000, 2000000, 3000000, 4000000]],
            "EA": ["A"] * 4,
            "NEA": ["G"] * 4
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # Should only include variants with valid density values
        self.assertGreater(len(result), 0)
        # Should not include NaN values
        self.assertFalse(result["DENSITY"].isna().any())
    
    def test_multiple_chromosomes(self):
        """Test get_top across multiple chromosomes."""
        df = pd.DataFrame({
            "CHR": [1, 1, 2, 2, 3],
            "POS": [1000000, 2000000, 500000, 1500000, 800000],
            "DENSITY": [10.0, 9.0, 11.0, 8.0, 9.5],
            "SNPID": [f"{chr}:{pos}_A_G" for chr, pos in 
                      zip([1, 1, 2, 2, 3], [1000000, 2000000, 500000, 1500000, 800000])],
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # Should handle multiple chromosomes correctly
        self.assertGreater(len(result), 0)
        unique_chrs = result["CHR"].unique()
        self.assertGreater(len(unique_chrs), 0)
    
    def test_empty_dataframe(self):
        """Test get_top with empty DataFrame."""
        df = pd.DataFrame(columns=["CHR", "POS", "DENSITY", "SNPID", "EA", "NEA"])
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        # Should return None or empty DataFrame
        if result is not None:
            self.assertEqual(len(result), 0)
    
    def test_custom_metric_column(self):
        """Test get_top with a custom metric column."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 1001000, 2000000],
            "CUSTOM_METRIC": [100.0, 90.0, 80.0],
            "SNPID": ["1:1000000_A_G", "1:1001000_A_G", "1:2000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="CUSTOM_METRIC", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        self.assertGreater(len(result), 0)
        self.assertIn("CUSTOM_METRIC", result.columns)
    
    def test_small_window_size(self):
        """Test get_top with very small window size."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1],
            "POS": [1000000, 1000100, 2000000],  # First two within 1kb
            "DENSITY": [10.0, 9.0, 8.0],
            "SNPID": ["1:1000000_A_G", "1:1000100_A_G", "1:2000000_A_G"],
            "EA": ["A"] * 3,
            "NEA": ["G"] * 3
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=1, verbose=False)
        self.assertIsNotNone(result)
        # With 1kb window, first two should be in same cluster
        self.assertGreater(len(result), 0)
    
    def test_all_variants_high_density(self):
        """Test get_top when all variants have high density."""
        df = pd.DataFrame({
            "CHR": [1, 1, 1, 2, 2],
            "POS": [1000000, 1001000, 2000000, 500000, 1500000],
            "DENSITY": [50.0, 45.0, 40.0, 55.0, 48.0],
            "SNPID": [f"{chr}:{pos}_A_G" if chr == 1 else f"{chr}:{pos}_A_G"
                     for chr, pos in zip([1, 1, 1, 2, 2], [1000000, 1001000, 2000000, 500000, 1500000])],
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5
        })
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", snpid="SNPID",
                     ea="EA", nea="NEA", verbose=False)
        result = gl.get_top(by="DENSITY", window_kb=500, verbose=False)
        self.assertIsNotNone(result)
        # Should cluster variants within window and select top ones
        self.assertGreater(len(result), 0)
        self.assertLessEqual(len(result), len(df))


if __name__ == "__main__":
    unittest.main()



def test_get_top_clusters_per_trait():
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.signals import get_top

    # one variant tested for two genes: each gene keeps its own top variant
    df = pd.DataFrame({"SNPID": ["a", "a", "b"], "CHR": [1, 1, 1], "POS": [100, 100, 200],
                       "TRAIT": ["G1", "G2", "G2"], "SCORE": [5.0, 1.0, 3.0]})
    out = get_top(df, by="SCORE", min_value=0, log=Log(verbose=False))
    assert sorted(zip(out["TRAIT"], out["SNPID"])) == [("G1", "a"), ("G2", "b")]
    assert len(get_top(df.drop(columns="TRAIT"), by="SCORE", min_value=0, log=Log(verbose=False))) == 1


def _lead_table(rows):
    return pd.DataFrame(rows, columns=["SNPID", "CHR", "POS", "P"])


def test_get_lead_window_boundary_is_inclusive():
    """Two significant variants exactly window_kb apart stay one locus; one bp more splits them."""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.signals import get_lead

    log = Log(verbose=False)
    for gap, expected in ((500_000, ["a"]), (500_001, ["a", "b"])):
        df = _lead_table([["a", 1, 1_000_000, 1e-10], ["b", 1, 1_000_000 + gap, 1e-9]])
        assert get_lead(df, window_kb=500, log=log)["SNPID"].tolist() == expected


def test_get_lead_float32_mlog10p_matches_p_path():
    """Float32 MLOG10P rounds P=5.0000001e-8 onto the threshold; the leads still match the P path."""
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.signals import get_lead

    log = Log(verbose=False)
    df = _lead_table([["a", 1, 100, 5e-8], ["b", 2, 100, 5.0000001e-8]])
    assert np.float32(-np.log10(5e-8)) == np.float32(-np.log10(5.0000001e-8))
    p_path = get_lead(df, use_p=True, log=log)["SNPID"].tolist()
    assert p_path == ["a"]
    for dtype in ("float64", "float32"):
        with_m = df.assign(MLOG10P=(-np.log10(df["P"])).astype(dtype))
        assert get_lead(with_m, log=log)["SNPID"].tolist() == p_path
    # without P, MLOG10P decides (float64 comparison)
    only_m = df.drop(columns="P").assign(MLOG10P=[-np.log10(5e-8), -np.log10(5.0000001e-8)])
    assert get_lead(only_m, log=log)["SNPID"].tolist() == ["a"]


def test_get_lead_empty_result_keeps_schema():
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.signals import get_lead

    log = Log(verbose=False)
    df = _lead_table([["a", "chr1", 100, 1e-3]]).assign(BETA=0.1, SE=0.01)
    hit = get_lead(df.assign(P=1e-10), wc_correction=True, log=log)
    empty = get_lead(df, wc_correction=True, anno=True, log=log)
    assert len(empty) == 0
    assert list(empty.columns) == ["SNPID", "CHR", "POS", "P", "BETA", "SE", "LOCATION", "GENE", "BETA_WC"]
    assert str(empty["CHR"].dtype) == str(hit["CHR"].dtype) == "Int64"
    assert str(empty["BETA_WC"].dtype) == "float64" and str(empty["LOCATION"].dtype) == "int64"


def test_get_lead_winners_curse_per_lead_guard():
    """A lead with NaN SE or SE=0 gets NaN BETA_WC and a warning; the others are corrected."""
    from gwaslab_agent.algorithm.finemapping.winners_curse import winners_curse_correct
    from gwaslab_agent.common.errors import InputError
    from gwaslab_agent.common.log import Log
    from gwaslab_agent.ops.signals import get_lead

    log = Log(verbose=False)
    df = _lead_table([["a", 1, 100, 1e-10], ["b", 2, 100, 1e-10], ["c", 3, 100, 1e-10]]).assign(
        BETA=[0.30, 0.2, 0.2], SE=[0.05, np.nan, 0.0])
    out = get_lead(df, wc_correction=True, log=log)
    assert out["SNPID"].tolist() == ["a", "b", "c"]
    assert out["BETA_WC"].iloc[0] == pytest.approx(winners_curse_correct(0.30, 0.05), rel=1e-12)
    assert out["BETA_WC"].iloc[0] == pytest.approx(0.228284, abs=1e-6)
    assert out["BETA_WC"].iloc[1:].isna().all()
    assert "Winner's curse correction undefined for 2 variant" in log.log_text
    with pytest.raises(InputError):
        get_lead(df, wc_correction=True, sig_level=1e-20, log=log)
