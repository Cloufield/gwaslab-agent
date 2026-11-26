import os
import sys
import unittest
import pandas as pd
import numpy as np
import tempfile
import shutil

import matplotlib
matplotlib.use("Agg")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from gwaslab_agent.io.formats.ldsc_results import read_ldsc
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.plots.rg_heatmap import plot_rg
from matplotlib.figure import Figure


class TestReadLDSCAndPlotRG(unittest.TestCase):
    def setUp(self):
        """Set up test fixtures"""
        self.test_ref_dir = os.path.join(ROOT, "test", "ref", "ldsc_logs")
        
        # Paths to simulated LDSC log files
        self.h2_log_1 = os.path.join(self.test_ref_dir, "simulated_h2_1.log")
        self.h2_log_2 = os.path.join(self.test_ref_dir, "simulated_h2_2.log")
        self.rg_log = os.path.join(self.test_ref_dir, "simulated_rg.log")
        self.rg_log_multiple = os.path.join(self.test_ref_dir, "simulated_rg_multiple.log")

    def test_read_ldsc_h2_mode_single_file(self):
        """Test reading single LDSC h2 log file"""
        result = read_ldsc([self.h2_log_1], mode="h2")
        
        # Check result is a DataFrame
        self.assertIsInstance(result, pd.DataFrame, "Result should be a DataFrame")
        
        # Check expected columns
        expected_columns = ['Filename', 'h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2', 
                           'Intercept', 'Intercept_se', 'Ratio', 'Ratio_se']
        self.assertEqual(list(result.columns), expected_columns, 
                        "Result should have expected columns")
        
        # Check single row
        self.assertEqual(len(result), 1, "Should have one row")
        
        # Check values
        self.assertEqual(result.iloc[0]['Filename'], 'simulated_h2_1.log')
        self.assertEqual(result.iloc[0]['h2_obs'], '0.1583')
        self.assertEqual(result.iloc[0]['h2_se'], '0.0281')
        self.assertEqual(result.iloc[0]['Lambda_gc'], '1.1523')
        self.assertEqual(result.iloc[0]['Mean_chi2'], '1.2843')
        self.assertEqual(result.iloc[0]['Intercept'], '1.0563')
        self.assertEqual(result.iloc[0]['Intercept_se'], '0.0114')
        self.assertEqual(result.iloc[0]['Ratio'], '0.1981')
        self.assertEqual(result.iloc[0]['Ratio_se'], '0.0402')

    def test_read_ldsc_h2_mode_multiple_files(self):
        """Test reading multiple LDSC h2 log files"""
        result = read_ldsc([self.h2_log_1, self.h2_log_2], mode="h2")
        
        # Check result is a DataFrame
        self.assertIsInstance(result, pd.DataFrame, "Result should be a DataFrame")
        
        # Check two rows
        self.assertEqual(len(result), 2, "Should have two rows")
        
        # Check filenames
        filenames = result['Filename'].tolist()
        self.assertIn('simulated_h2_1.log', filenames)
        self.assertIn('simulated_h2_2.log', filenames)
        
        # Check values from second file
        row2 = result[result['Filename'] == 'simulated_h2_2.log'].iloc[0]
        self.assertEqual(row2['h2_obs'], '0.0743')
        self.assertEqual(row2['h2_se'], '0.0123')

    def test_read_ldsc_rg_mode_single_pair(self):
        """Test reading LDSC rg log file with single trait pair"""
        result = read_ldsc([self.rg_log], mode="rg")
        
        # Check result is a DataFrame
        self.assertIsInstance(result, pd.DataFrame, "Result should be a DataFrame")
        
        # Check expected columns
        expected_columns = ['p1', 'p2', 'rg', 'se', 'z', 'p', 'h2_obs', 'h2_obs_se',
                           'h2_int', 'h2_int_se', 'gcov_int', 'gcov_int_se']
        self.assertEqual(list(result.columns), expected_columns,
                        "Result should have expected columns")
        
        # Check single row
        self.assertEqual(len(result), 1, "Should have one row")
        
        # Check values
        self.assertEqual(result.iloc[0]['p1'], 'trait1.sumstats.gz')
        self.assertEqual(result.iloc[0]['p2'], 'trait2.sumstats.gz')
        self.assertAlmostEqual(float(result.iloc[0]['rg']), 0.1601, places=4)
        self.assertAlmostEqual(float(result.iloc[0]['se']), 0.1821, places=4)
        self.assertAlmostEqual(float(result.iloc[0]['p']), 0.3792, places=4)

    def test_read_ldsc_rg_mode_multiple_pairs(self):
        """Test reading LDSC rg log file with multiple trait pairs"""
        result = read_ldsc([self.rg_log_multiple], mode="rg")
        
        # Check result is a DataFrame
        self.assertIsInstance(result, pd.DataFrame, "Result should be a DataFrame")
        
        # Check three rows
        self.assertEqual(len(result), 3, "Should have three rows")
        
        # Check that numeric columns are properly converted
        self.assertTrue(pd.api.types.is_numeric_dtype(result['rg']))
        self.assertTrue(pd.api.types.is_numeric_dtype(result['p']))
        
        # Check values from first pair
        row1 = result[(result['p1'] == 'trait1.sumstats.gz') & 
                     (result['p2'] == 'trait2.sumstats.gz')].iloc[0]
        self.assertAlmostEqual(float(row1['rg']), 0.1601, places=4)
        
        # Check values from second pair
        row2 = result[(result['p1'] == 'trait1.sumstats.gz') & 
                     (result['p2'] == 'trait3.sumstats.gz')].iloc[0]
        self.assertAlmostEqual(float(row2['rg']), 0.4523, places=4)
        self.assertAlmostEqual(float(row2['p']), 0.0002, places=4)

    def test_plot_rg_basic(self):
        """plot_rg returns one Figure (v5)."""
        rg_data = read_ldsc([self.rg_log_multiple], mode="rg")
        fig = plot_rg(rg_data)
        self.assertIsInstance(fig, Figure)

    def test_plot_rg_with_options(self):
        rg_data = read_ldsc([self.rg_log_multiple], mode="rg")
        for correction in ("fdr", "bonferroni", "none"):
            self.assertIsInstance(plot_rg(rg_data, sig_level=0.01, correction=correction, show_rg="all"), Figure)

    def test_plot_rg_cells_stars_values_and_missing(self):
        """Stars per passed rule, written rg values, scale colours and crossed-out NaN cells."""
        from matplotlib.colors import to_rgb
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style()
        low, mid, high = (np.array(to_rgb(c)) for c in st["diverging.colors"])
        table = pd.DataFrame({"p1": ["a", "a", "b"], "p2": ["b", "c", "c"], "rg": [0.5, -0.2, np.nan],
                              "p": [1e-10, 0.5, 0.01]})
        # a-b passes raw, FDR and Bonferroni at 0.05 (3 stars); a-c passes none; b-c has no rg
        ax = plot_rg(table, order=["a", "b", "c"]).axes[0]
        self.assertEqual(sorted((t.get_text(), t.xy) for t in ax.texts), [("***", (0.0, 1.0)), ("***", (1.0, 2.0))])
        crosses = sorted({(float(min(l.get_xdata())), float(max(l.get_xdata()))) for l in ax.lines})
        self.assertEqual(crosses, [(0.5, 1.5), (1.5, 2.5)])  # cells (1, 2) and (2, 1)
        self.assertTrue(all(np.allclose(to_rgb(l.get_color()), to_rgb(st["thresholds.color"])) for l in ax.lines))
        self.assertEqual(len(ax.lines), 4)  # two strokes per crossed cell
        colours = [np.array(c[:3]) for c in ax.collections[0].get_facecolors()]
        expected = {1.0: high, 0.5: (mid + high) / 2, -0.2: mid + 0.2 * (low - mid)}
        for value, rgb in expected.items():  # linear through low, middle, high (256-step colour map)
            self.assertTrue(any(np.allclose(c, rgb, atol=2 / 255) for c in colours), value)
        values = plot_rg(table, order=["a", "b", "c"], show_rg="all").axes[0]
        self.assertEqual(sorted(t.get_text() for t in values.texts), ["-0.20", "-0.20", "0.50***", "0.50***"])

    def test_plot_rg_with_single_pair(self):
        rg_data = read_ldsc([self.rg_log], mode="rg")
        self.assertIsInstance(plot_rg(rg_data), Figure)

    def test_plot_rg_dataframe_validation(self):
        """Missing rg/p columns raise InputError."""
        invalid_data = pd.DataFrame({"p1": ["trait1"], "p2": ["trait2"]})
        with self.assertRaises(InputError):
            plot_rg(invalid_data)

    def test_plot_rg_with_na_values(self):
        rg_data = read_ldsc([self.rg_log_multiple], mode="rg")
        rg_data_with_na = rg_data.copy()
        rg_data_with_na.loc[0, "p"] = np.nan
        self.assertIsInstance(plot_rg(rg_data_with_na), Figure)

    def test_read_ldsc_empty_filelist(self):
        """Test read_ldsc with empty file list"""
        result = read_ldsc([], mode="h2")
        
        # Should return empty DataFrame with correct columns
        self.assertIsInstance(result, pd.DataFrame)
        expected_columns = ['Filename', 'h2_obs', 'h2_se', 'Lambda_gc', 'Mean_chi2', 
                           'Intercept', 'Intercept_se', 'Ratio', 'Ratio_se']
        self.assertEqual(list(result.columns), expected_columns)
        self.assertEqual(len(result), 0)

if __name__ == "__main__":
    unittest.main()

