"""Tests for per-locus LD preparation."""

import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from gwaslab.analysis.finemap_inputs import extract_variants_in_locus
from gwaslab.analysis.ld_matrix import _write_single_ld
from gwaslab.common.log import Log


class TestExtractVariantsInLocus(unittest.TestCase):
    """Test extract_variants_in_locus function."""
    
    def setUp(self):
        """Set up test data."""
        self.sumstats = pd.DataFrame({
            "CHR": [1, 1, 1, 1, 2, 2],
            "POS": [1000000, 1005000, 1010000, 2000000, 500000, 1500000],
            "SNPID": ["1:1000000_A_G", "1:1005000_T_C", "1:1010000_G_A", 
                     "1:2000000_A_G", "2:500000_T_C", "2:1500000_G_A"],
            "EA": ["A", "T", "G", "A", "T", "G"],
            "NEA": ["G", "C", "A", "G", "C", "A"],
            "P": [1e-8, 1e-7, 1e-9, 1e-6, 1e-7, 1e-8]
        })
    
    def test_extract_variants_within_window(self):
        """Test extracting variants within a window."""
        locus = (1, 1005000)  # CHR 1, POS 1005000
        window_kb = 500  # 500kb window
        
        result = extract_variants_in_locus(self.sumstats, window_kb, locus)
        
        # Should include variants at 1000000, 1005000, 1010000 (within 500kb)
        # Should exclude 2000000 (too far), and chr2 variants
        self.assertEqual(len(result), 3)
        self.assertTrue(all(result["CHR"] == 1))
        self.assertTrue(all(result["POS"] >= 1005000 - 500000))
        self.assertTrue(all(result["POS"] < 1005000 + 500000))
    
    def test_extract_variants_small_window(self):
        """Test extracting variants with a small window."""
        locus = (1, 1005000)
        window_kb = 1  # 1kb window
        
        result = extract_variants_in_locus(self.sumstats, window_kb, locus)
        
        # Should only include variant at 1005000 (within 1kb)
        self.assertEqual(len(result), 1)
        self.assertEqual(result.iloc[0]["POS"], 1005000)
    
    def test_extract_variants_no_matches(self):
        """Test extracting variants when no variants match."""
        locus = (3, 1000000)  # Different chromosome
        window_kb = 500
        
        result = extract_variants_in_locus(self.sumstats, window_kb, locus)
        
        self.assertEqual(len(result), 0)
    
    def test_extract_variants_at_boundary(self):
        """Test extracting variants at window boundary."""
        locus = (1, 1005000)
        window_kb = 500
        
        result = extract_variants_in_locus(self.sumstats, window_kb, locus)
        
        # Boundary: 1005000 - 500000 = 500000, 1005000 + 500000 = 1505000
        # Should include 1000000 (>= 500000), 1005000, 1010000 (< 1505000)
        self.assertGreaterEqual(len(result), 1)
        self.assertTrue(1005000 in result["POS"].values)


class TestExportSnplistAndLocusSumstats(unittest.TestCase):
    """Test the single-study summary statistics and SNP order export."""
    
    def setUp(self):
        """Set up test data."""
        self.temp_dir = Path(tempfile.mkdtemp())
        self.matched_sumstats = pd.DataFrame({
            "SNPID": ["1:1000000_A_G", "1:1005000_T_C", "1:1010000_G_A"],
            "CHR": [1, 1, 1],
            "POS": [1000000, 1005000, 1010000],
            "EA": ["A", "T", "G"],
            "NEA": ["G", "C", "A"],
            "BETA": [0.1, 0.2, 0.3],
            "SE": [0.01, 0.02, 0.03],
            "Z": [10.0, 10.0, 10.0]
        })
        
        self.row = pd.Series({
            "SNPID": "1:1000000_A_G",
            "CHR": 1,
            "POS": 1000000
        })
        
        self.study = "test_study"
        self.window_kb = 500
        self.log = Log()
    
    def tearDown(self):
        """Clean up temporary files."""
        if self.temp_dir.exists():
            shutil.rmtree(self.temp_dir)
    
    def _export(self, variants, *, suffixes=("",)):
        inputs = [(self.row, variants, np.eye(len(variants)), "")]
        _, files, _ = _write_single_ld(inputs, out=self.temp_dir, study=self.study, window_kb=self.window_kb,
                                       statistic="r", suffixes=suffixes, log=self.log)
        row = files.iloc[0]
        return Path(row["SNPID_LIST"]), Path(row["LOCUS_SUMSTATS"]).with_suffix("")

    def test_export_basic_columns(self):
        """Test exporting basic columns."""
        snplist_path, sumstats_path = self._export(self.matched_sumstats)
        
        # Check files exist
        self.assertTrue(snplist_path.exists())
        self.assertTrue(sumstats_path.exists())
        self.assertTrue(sumstats_path.with_suffix(".sumstats.gz").exists())
        
        # Check SNP list content
        snplist = pd.read_csv(snplist_path, header=None)
        self.assertEqual(len(snplist), len(self.matched_sumstats))
        self.assertTrue(all(snplist[0] == self.matched_sumstats["SNPID"]))
        
        # Check sumstats content
        sumstats = pd.read_csv(sumstats_path, sep="\t")
        self.assertIn("SNPID", sumstats.columns)
        self.assertIn("CHR", sumstats.columns)
        self.assertIn("POS", sumstats.columns)
        self.assertIn("EA", sumstats.columns)
        self.assertIn("NEA", sumstats.columns)
    
    def test_export_with_beta_se(self):
        """Test exporting with BETA and SE columns."""
        _, sumstats_path = self._export(self.matched_sumstats)
        
        sumstats = pd.read_csv(sumstats_path, sep="\t")
        # Should include BETA and SE if present
        if "BETA" in self.matched_sumstats.columns and "SE" in self.matched_sumstats.columns:
            self.assertIn("BETA", sumstats.columns)
            self.assertIn("SE", sumstats.columns)
    
    def test_export_with_z_column(self):
        """Test exporting with Z column."""
        _, sumstats_path = self._export(self.matched_sumstats)
        
        sumstats = pd.read_csv(sumstats_path, sep="\t")
        if "Z" in self.matched_sumstats.columns:
            self.assertIn("Z", sumstats.columns)
    
    def test_export_with_suffixes(self):
        """Test exporting with column suffixes."""
        matched_sumstats_suffix = self.matched_sumstats.copy()
        matched_sumstats_suffix["BETA_suffix"] = matched_sumstats_suffix["BETA"]
        matched_sumstats_suffix["SE_suffix"] = matched_sumstats_suffix["SE"]
        matched_sumstats_suffix["Z_suffix"] = matched_sumstats_suffix["Z"]
        
        _, sumstats_path = self._export(matched_sumstats_suffix, suffixes=("", "_suffix"))
        
        sumstats = pd.read_csv(sumstats_path, sep="\t")
        # Should include suffixed columns
        if "BETA_suffix" in matched_sumstats_suffix.columns:
            self.assertIn("BETA_suffix", sumstats.columns)
            self.assertIn("SE_suffix", sumstats.columns)
