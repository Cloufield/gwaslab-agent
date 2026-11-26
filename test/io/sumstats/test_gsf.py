"""
Test suite for GSF (GWASLab Standard Format) I/O functions.
Tests loading and saving single-study GSF files.
"""
import os
import sys
import unittest
import tempfile
import shutil
from pathlib import Path

import pandas as pd
import pytest
import numpy as np

# Add parent directory to path
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import gwaslab_agent as gl
from gwaslab_agent.sumstats.sumstats import Sumstats
from gwaslab_agent.io.sumstats.gsf import read_gsf
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log


def make_test_sumstats(n_variants=100):
    """Create test sumstats DataFrame."""
    np.random.seed(42)
    rows = []
    for i in range(n_variants):
        chr_ = np.random.choice([1, 2, 3, 7, 22])
        pos_ = 1000000 + i * 1000
        snpid = f"{chr_}:{pos_}_A_G"
        rows.append({
            "CHR": chr_,
            "POS": pos_,
            "EA": "A",
            "NEA": "G",
            "SNPID": snpid,
            "rsID": f"rs{i+1}",
            "EAF": np.random.uniform(0.1, 0.9),
            "BETA": np.random.normal(0, 0.1),
            "SE": np.random.uniform(0.01, 0.1),
            "P": np.random.uniform(1e-8, 1.0),
            "N": np.random.randint(1000, 100000),
        })
    return pd.DataFrame(rows)


class TestGSFIO(unittest.TestCase):
    """Test GSF I/O functionality."""
    
    @classmethod
    def setUpClass(cls):
        """Set up test fixtures once for all tests."""
        cls.test_dir = Path(__file__).parents[2]
        cls.temp_dir = cls.test_dir / "tmp" / f"gwaslab_gsf_test_{os.getpid()}"
        cls.temp_dir.mkdir(parents=True, exist_ok=True)
    
    @classmethod
    def tearDownClass(cls):
        """Clean up test fixtures."""
        if cls.temp_dir.exists():
            shutil.rmtree(cls.temp_dir)
    
    def setUp(self):
        """Set up for each test."""
        # Create test sumstats
        df = make_test_sumstats(n_variants=100)
        self.sumstats = Sumstats(sumstats=df, verbose=False)
        self.sumstats.set_build(build="19", verbose=False)
        # Add some metadata
        self.sumstats.meta["test_meta"] = {"key": "value", "number": 42}
    
    def tearDown(self):
        """Clean up after each test."""
        # Remove any test files
        for file in self.temp_dir.glob("*"):
            if file.is_file():
                file.unlink()
            elif file.is_dir():
                shutil.rmtree(file)
    
    def test_to_gsf_basic(self):
        """Test saving a single-study GSF file."""
        gsf_path = self.temp_dir / "test_basic.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Check file exists
        self.assertTrue(gsf_path.exists(), "GSF file should be created")
        self.assertGreater(gsf_path.stat().st_size, 0, "GSF file should not be empty")
    
    def test_load_gsf_basic(self):
        """Test basic load_gsf() functionality."""
        gsf_path = self.temp_dir / "test_load_basic.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load back
        loaded = gl.load_gsf(str(gsf_path), verbose=False)
        
        # Check data integrity
        self.assertEqual(len(loaded.data), len(self.sumstats.data), "Number of variants should match")
        self.assertListEqual(list(loaded.data.columns), list(self.sumstats.data.columns), "Columns should match")
        
        # Compare values (dtypes may differ: categories become strings in GSF)
        for col in self.sumstats.data.columns:
            if isinstance(self.sumstats.data[col].dtype, pd.CategoricalDtype):
                # Convert category to string for comparison
                original_values = self.sumstats.data[col].astype(str).values
            else:
                original_values = self.sumstats.data[col].values
            
            if pd.api.types.is_string_dtype(loaded.data[col]):
                loaded_values = loaded.data[col].astype(str).values
            else:
                loaded_values = loaded.data[col].values
            
            np.testing.assert_array_equal(loaded_values, original_values, 
                                        err_msg=f"Column {col} values should match")
    
    def test_metadata_preservation(self):
        """Test that metadata is preserved in GSF files."""
        gsf_path = self.temp_dir / "test_metadata.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load back
        loaded = gl.load_gsf(str(gsf_path), verbose=False)
        
        # Check metadata
        self.assertIn("test_meta", loaded.meta, "Custom metadata should be preserved")
        self.assertEqual(loaded.meta["test_meta"]["key"], "value", "Metadata values should match")
        self.assertEqual(loaded.meta["test_meta"]["number"], 42, "Metadata numbers should match")
        self.assertEqual(loaded._build, "19", "Genome build should be preserved")
    
    def test_load_gsf_column_selection(self):
        """Test loading specific columns."""
        gsf_path = self.temp_dir / "test_columns.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load only specific columns
        columns = ["CHR", "POS", "P", "BETA"]
        loaded = gl.load_gsf(str(gsf_path), columns=columns, verbose=False)
        
        # Check columns
        self.assertEqual(set(loaded.data.columns), set(columns), "Only selected columns should be loaded")
        self.assertEqual(len(loaded.data), len(self.sumstats.data), "Number of variants should match")
    
    def test_load_gsf_filter_equality(self):
        """Test filtering with equality operator."""
        gsf_path = self.temp_dir / "test_filter_eq.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Filter for CHR == 7
        loaded = gl.load_gsf(str(gsf_path), filters="CHR == 7", verbose=False)
        
        # Check filter worked
        self.assertTrue(all(loaded.data["CHR"] == 7), "All variants should have CHR == 7")
        expected_count = len(self.sumstats.data[self.sumstats.data["CHR"] == 7])
        self.assertEqual(len(loaded.data), expected_count, "Filtered count should match")
    
    def test_load_gsf_filter_inequality(self):
        """Test filtering with inequality operators."""
        gsf_path = self.temp_dir / "test_filter_ineq.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Filter for P < 0.05
        loaded = gl.load_gsf(str(gsf_path), filters="P < 0.05", verbose=False)
        
        # Check filter worked
        self.assertTrue(all(loaded.data["P"] < 0.05), "All variants should have P < 0.05")
        expected_count = len(self.sumstats.data[self.sumstats.data["P"] < 0.05])
        self.assertEqual(len(loaded.data), expected_count, "Filtered count should match")
    
    def test_load_gsf_filter_and(self):
        """Test filtering with AND operator."""
        gsf_path = self.temp_dir / "test_filter_and.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Filter for CHR == 7 & P < 0.05
        loaded = gl.load_gsf(str(gsf_path), filters="CHR == 7 & P < 0.05", verbose=False)
        
        # Check filter worked
        self.assertTrue(all(loaded.data["CHR"] == 7), "All variants should have CHR == 7")
        self.assertTrue(all(loaded.data["P"] < 0.05), "All variants should have P < 0.05")
        expected = self.sumstats.data[(self.sumstats.data["CHR"] == 7) & (self.sumstats.data["P"] < 0.05)]
        self.assertEqual(len(loaded.data), len(expected), "Filtered count should match")
    
    def test_load_gsf_filter_in(self):
        """Test filtering with 'in' operator."""
        gsf_path = self.temp_dir / "test_filter_in.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Filter for CHR in [1, 2, 3]
        loaded = gl.load_gsf(str(gsf_path), filters="CHR in [1, 2, 3]", verbose=False)
        
        # Check filter worked
        self.assertTrue(all(loaded.data["CHR"].isin([1, 2, 3])), "All variants should have CHR in [1, 2, 3]")
        expected = self.sumstats.data[self.sumstats.data["CHR"].isin([1, 2, 3])]
        self.assertEqual(len(loaded.data), len(expected), "Filtered count should match")
    
    def test_load_gsf_filter_combined(self):
        """Test filtering with column selection and filters."""
        gsf_path = self.temp_dir / "test_filter_combined.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load with both column selection and filter
        columns = ["CHR", "POS", "P", "BETA"]
        loaded = gl.load_gsf(str(gsf_path), columns=columns, filters="P < 0.01", verbose=False)
        
        # Check both worked
        self.assertEqual(set(loaded.data.columns), set(columns), "Only selected columns should be loaded")
        self.assertTrue(all(loaded.data["P"] < 0.01), "All variants should have P < 0.01")
    
    def test_to_gsf_partitioned(self):
        """Test saving partitioned GSF files."""
        gsf_dir = self.temp_dir / "test_partitioned"
        gsf_dir.mkdir(exist_ok=True)
        
        # Save partitioned by CHR
        self.sumstats.save(fmt="gsf", out=str(gsf_dir), partition_cols=["CHR"], verbose=False)
        
        # Check partition directories exist
        self.assertTrue(gsf_dir.exists(), "Partition directory should exist")
        # Check that some partition files exist
        parquet_files = list(gsf_dir.rglob("*.parquet"))
        self.assertGreater(len(parquet_files), 0, "Partition files should be created")
    
    def test_load_gsf_partitioned(self):
        """Test loading partitioned GSF files."""
        gsf_dir = self.temp_dir / "test_partitioned_load"
        gsf_dir.mkdir(exist_ok=True)
        
        # Save partitioned by CHR
        self.sumstats.save(fmt="gsf", out=str(gsf_dir), partition_cols=["CHR"], verbose=False)
        
        # Load back
        loaded = gl.load_gsf(str(gsf_dir), verbose=False)
        
        # Check data integrity
        self.assertEqual(len(loaded.data), len(self.sumstats.data), "Number of variants should match")
        
        # Sort both dataframes by SNPID for comparison (order may differ after partitioning)
        # Use SNPID as a unique identifier
        if "SNPID" in loaded.data.columns and "SNPID" in self.sumstats.data.columns:
            loaded_sorted = loaded.data.sort_values(by="SNPID").reset_index(drop=True)
            original_sorted = self.sumstats.data.sort_values(by="SNPID").reset_index(drop=True)
            
            # Compare column by column (handling dtype differences)
            for col in original_sorted.columns:
                if col in loaded_sorted.columns:
                    if isinstance(original_sorted[col].dtype, pd.CategoricalDtype):
                        original_values = original_sorted[col].astype(str).values
                    else:
                        original_values = original_sorted[col].values
                    
                    if pd.api.types.is_string_dtype(loaded_sorted[col]):
                        loaded_values = loaded_sorted[col].astype(str).values
                    else:
                        loaded_values = loaded_sorted[col].values
                    
                    np.testing.assert_array_equal(loaded_values, original_values,
                                                err_msg=f"Column {col} should match in partitioned data")
        else:
            # Fallback: just check that we got the right number of rows
            self.assertEqual(len(loaded.data), len(self.sumstats.data), 
                          "Partitioned data should have same number of rows")
    
    def test_to_gsf_compression(self):
        """Test different compression options."""
        compressions = ["zstd", "snappy", "gzip"]
        
        for comp in compressions:
            gsf_path = self.temp_dir / f"test_compression_{comp}.gsf"
            self.sumstats.save(fmt="gsf", out=str(gsf_path), compression=comp, verbose=False)
            
            # Check file exists
            self.assertTrue(gsf_path.exists(), f"GSF file with {comp} compression should be created")
            
            # Load back and verify
            loaded = gl.load_gsf(str(gsf_path), verbose=False)
            self.assertEqual(len(loaded.data), len(self.sumstats.data), 
                           f"Data integrity should be preserved with {comp} compression")
    
    def test_load_gsf_filter_type_casting(self):
        """Test that filters work even when columns are stored as strings."""
        gsf_path = self.temp_dir / "test_type_cast.gsf"
        
        # Create sumstats with CHR as category (will be converted to string in GSF)
        df = self.sumstats.data.copy()
        df["CHR"] = df["CHR"].astype("category")
        sumstats_cat = Sumstats(sumstats=df, verbose=False)
        sumstats_cat.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Try to filter with numeric comparison (should handle type casting)
        loaded = gl.load_gsf(str(gsf_path), filters="CHR == 7", verbose=False)
        
        # Check filter worked (even though CHR was stored as string)
        if len(loaded.data) > 0:
            self.assertTrue(all(loaded.data["CHR"] == 7), "Filter should work with type casting")
    
    def test_load_gsf_empty_filter(self):
        """Test loading without filters returns all data."""
        gsf_path = self.temp_dir / "test_no_filter.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load without filter
        loaded = gl.load_gsf(str(gsf_path), verbose=False)
        
        # Should have all data
        self.assertEqual(len(loaded.data), len(self.sumstats.data), "Should load all data without filter")
    
    def test_load_gsf_nonexistent_file(self):
        """Test that loading non-existent file raises error."""
        gsf_path = self.temp_dir / "nonexistent.gsf"
        
        with self.assertRaisesRegex(InputError, "GSF file or directory not found: .*nonexistent.gsf"):
            gl.load_gsf(str(gsf_path), verbose=False)
    
    def test_load_gsf_invalid_filter(self):
        """Test that invalid filter syntax raises error."""
        gsf_path = self.temp_dir / "test_invalid_filter.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Invalid filter syntax
        with self.assertRaises((ValueError, IOError)):
            gl.load_gsf(str(gsf_path), filters="invalid filter syntax", verbose=False)
    
    def test_to_gsf_large_dataset(self):
        """Test saving and loading larger dataset."""
        # Create larger dataset
        df = make_test_sumstats(n_variants=1000)
        large_sumstats = Sumstats(sumstats=df, verbose=False)
        
        gsf_path = self.temp_dir / "test_large.gsf"
        large_sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load back
        loaded = gl.load_gsf(str(gsf_path), verbose=False)
        
        # Check integrity
        self.assertEqual(len(loaded.data), len(large_sumstats.data), "Large dataset should load correctly")
    
    def test_to_gsf_preserves_dtypes(self):
        """Test that data types are preserved appropriately."""
        gsf_path = self.temp_dir / "test_dtypes.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Load back
        loaded = gl.load_gsf(str(gsf_path), verbose=False)
        
        # Check that numeric columns are numeric
        self.assertTrue(pd.api.types.is_numeric_dtype(loaded.data["CHR"]), "CHR should be numeric")
        self.assertTrue(pd.api.types.is_numeric_dtype(loaded.data["POS"]), "POS should be numeric")
        self.assertTrue(pd.api.types.is_numeric_dtype(loaded.data["P"]), "P should be numeric")
        self.assertTrue(pd.api.types.is_numeric_dtype(loaded.data["BETA"]), "BETA should be numeric")
    
    def test_round_trip_restores_canonical_dtypes(self):
        """EA/NEA come back categorical (not string[python]) so allele ops work after load."""
        gsf_path = self.temp_dir / "test_roundtrip_dtypes.gsf"
        self.sumstats.basic_check(verbose=False)
        before = self.sumstats.data.dtypes
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        loaded = gl.load_gsf(str(gsf_path), verbose=False)
        for col in ("EA", "NEA"):
            self.assertIsInstance(loaded.data[col].dtype, pd.CategoricalDtype, f"{col} should be categorical")
        for col in ("CHR", "POS", "STATUS"):
            self.assertEqual(str(loaded.data[col].dtype), str(before[col]), f"{col} dtype changed")
        loaded.normalize_allele(verbose=False)
        self.assertEqual(len(loaded.data), len(self.sumstats.data))

    def test_save_returns_written_paths(self):
        """io.save returns a mapping from file roles to paths."""
        out = self.temp_dir / "test_save"
        written = self.sumstats.save(fmt="gwaslab", out=out, tab_fmt="tsv", gzip=True, verbose=False)
        self.assertIn("sumstats", written)
        self.assertTrue(written["sumstats"].exists())
        written_gsf = self.sumstats.save(fmt="gsf", out=self.temp_dir / "test_save.gsf", verbose=False)
        self.assertTrue(written_gsf["sumstats"].exists())

    def test_load_gsf_filter_multiple_conditions(self):
        """Test filtering with multiple conditions."""
        gsf_path = self.temp_dir / "test_multi_filter.gsf"
        self.sumstats.save(fmt="gsf", out=str(gsf_path), verbose=False)
        
        # Filter with multiple conditions; P < 0.5 keeps the expected selection non-empty
        loaded = gl.load_gsf(str(gsf_path), filters="CHR == 7 & P < 0.5 & BETA > 0", verbose=False)

        data = self.sumstats.data
        expected = data.loc[(data["CHR"] == 7) & (data["P"] < 0.5) & (data["BETA"] > 0), "SNPID"]
        self.assertGreater(len(expected), 0)
        self.assertEqual(sorted(loaded.data["SNPID"]), sorted(expected))
        self.assertTrue(all(loaded.data["CHR"] == 7), "CHR condition should be met")
        self.assertTrue(all(loaded.data["P"] < 0.5), "P condition should be met")
        self.assertTrue(all(loaded.data["BETA"] > 0), "BETA condition should be met")




def test_round_trip_keeps_column_order_and_dtypes(tmp_path):
    """Saving and loading a GSF returns the same table: order, float32 EAF/INFO, categories."""
    df = pd.DataFrame({"SNPID": ["1:100:G:A", "1:200:T:C"], "CHR": [1, 1], "POS": [100, 200], "EA": ["A", "C"],
                       "NEA": ["G", "T"], "BETA": [0.1, 0.2], "SE": [0.1, 0.1], "P": [0.5, 0.1]})
    s = gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)
    s.data["EAF"] = np.array([0.3, 0.4], dtype="float32")
    s.data["INFO"] = np.array([0.9, 1.0], dtype="float32")
    s.data.insert(0, "MYCOL", [1.5, 2.5])  # a user column first
    s.save(fmt="gsf", out=str(tmp_path / "x.gsf"), verbose=False)
    back = gl.load_gsf(str(tmp_path / "x.gsf"), verbose=False)
    pd.testing.assert_frame_equal(back.data, s.data)


def test_round_trip_keeps_fractional_reported_sample_sizes(tmp_path):
    study = gl.Sumstats(pd.DataFrame({"CHR": [1, 1], "POS": [100, 200]}), fmt="gwaslab", build="19", verbose=False)
    study.data["N"] = pd.array([68458.9, pd.NA], dtype="Float64")
    path = tmp_path / "fractional-sample-sizes.gsf"
    study.save(fmt="gsf", out=path, verbose=False)
    pd.testing.assert_series_equal(gl.load(path, verbose=False).data["N"], study.data["N"])


if __name__ == "__main__":
    unittest.main()


def test_typed_sumstats_roundtrip_and_renamed_gsf(tmp_path):
    from gwaslab_agent import io

    text = tmp_path / "study.tsv"
    text.write_text("SNPID\tCHR\tPOS\tEA\tNEA\tP\nrs1\t1\t100\tA\tC\t0.01\n")
    study = io.read_sumstats(text, format="gwaslab", build="19")
    assert study.data["SNPID"].tolist() == ["rs1"]
    assert study.metadata["gwaslab"]["genome_build"] == "19"
    target = io.write_sumstats(tmp_path / "study.gsf", study)
    renamed = target.rename(tmp_path / "study.parquet")
    restored = io.read_sumstats(renamed, columns=["SNPID", "P"], filters="CHR == 1")
    assert restored.data["SNPID"].tolist() == ["rs1"]
    assert restored.metadata["gwaslab"]["genome_build"] == "19"


def test_public_read_rejects_conflicting_gsf_build(tmp_path):
    import pytest

    from gwaslab_agent import io
    from gwaslab_agent.common.errors import InputError

    target = io.write_sumstats(
        tmp_path / "study.gsf", pd.DataFrame({"CHR": [1], "POS": [2]}),
        metadata={"gwaslab": {"species": "homo sapiens", "genome_build": "19", "ancestry": "EAS"}},
    )
    assert io.read_sumstats(target, build="GRCh37").metadata["gwaslab"]["ancestry"] == "EAS"
    with pytest.raises(InputError, match="Conflicting build"):
        io.read_sumstats(target, build="GRCh38")


def test_gsf_filters_must_be_a_string(tmp_path):
    import pytest

    from gwaslab_agent import io
    from gwaslab_agent.common.errors import UsageError

    path = tmp_path / "s.gsf"
    io.write_sumstats(path, pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [1], "EA": ["A"], "NEA": ["G"],
                                          "P": [1e-9]}))
    with pytest.raises(UsageError, match="filter string"):
        io.read_sumstats(path, filters=[("P", "<", 1e-8)])
    assert io.read_sumstats(path, filters="P < 1e-8").data["SNPID"].tolist() == ["a"]


def _filter_fixture(tmp_path):
    """Four variants on chromosomes 1-4 with P 1e-9, 0.5, 0.995, 0.02; saved as GSF."""
    df = pd.DataFrame({"SNPID": ["1:10:A:G", "2:20:A:G", "3:30:A:G", "4:40:A:G"], "CHR": [1, 2, 3, 4],
                       "POS": [10, 20, 30, 40], "EA": ["G"] * 4, "NEA": ["A"] * 4,
                       "BETA": [0.5, -0.1, 0.2, 0.3], "SE": [0.1] * 4, "P": [1e-9, 0.5, 0.995, 0.02]})
    path = tmp_path / "f.gsf"
    gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False).save(fmt="gsf", out=str(path), verbose=False)
    return path


@pytest.mark.parametrize("filters, expected_pos", [
    ("P < 5e-8 | P > 0.99", [10, 30]),           # OR: either tail
    ("CHR == 1 | CHR == 2", [10, 20]),           # OR on one column
    ("CHR == 1 | CHR == 2 | CHR == 4", [10, 20, 40]),
    ("CHR >= 2 & P < 0.6", [20, 40]),            # AND
    ("CHR == 1 | CHR >= 2 & P < 0.1", [10, 40]),  # & binds tighter: 1 | (>=2 & P<0.1)
    ("CHR >= 2 & P < 0.1 | CHR == 3", [30, 40]),  # (>=2 & P<0.1) | 3
    ("CHR in [1, 3] & BETA > 0.3 | CHR == 2", [10, 20]),
])
def test_filter_combines_or_and(tmp_path, filters, expected_pos):
    path = _filter_fixture(tmp_path)
    loaded = gl.load_gsf(str(path), filters=filters, verbose=False)
    assert sorted(loaded.data["POS"].tolist()) == expected_pos


def test_filter_failing_after_cast_raises(tmp_path):
    """A string column compared to a number is filtered after casting; a failing filter raises."""
    from gwaslab_agent.common.errors import InputError

    path = tmp_path / "s.gsf"
    pd.DataFrame({"CHR": ["1", "2", "3"], "P": [0.1, 0.2, 0.3]}).to_parquet(path)
    df, _ = read_gsf(path, filters="CHR >= 2 | P < 0.15", log=Log(verbose=False))
    assert df["P"].tolist() == [0.1, 0.2, 0.3]  # 1 via P, 2 and 3 via CHR
    df, _ = read_gsf(path, filters="CHR >= 2 & P < 0.25", log=Log(verbose=False))
    assert df["P"].tolist() == [0.2]
    with pytest.raises(InputError, match="after type casting"):
        read_gsf(path, filters="CHR >= 2 & MISSING == 1", log=Log(verbose=False))


def test_newer_format_version_warns(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq

    table = pa.table({"SNPID": ["a"], "P": [0.1]}).replace_schema_metadata(
        {"gwaslab_format": "gsf", "gwaslab_version": "2.0"})
    pq.write_table(table, tmp_path / "new.gsf")
    log = Log(verbose=False)
    df, _ = read_gsf(tmp_path / "new.gsf", log=log)
    assert len(df) == 1
    assert "GSF format version 2.0 is newer than this reader supports (1.0)" in log.log_text

    table = table.replace_schema_metadata({"gwaslab_format": "gsf", "gwaslab_version": "1.0"})
    pq.write_table(table, tmp_path / "cur.gsf")
    log = Log(verbose=False)
    read_gsf(tmp_path / "cur.gsf", log=log)
    assert "newer than this reader" not in log.log_text


def test_gl_load_gsf_applies_or_rejects_options(tmp_path):
    from gwaslab_agent.common.errors import InputError

    path = _filter_fixture(tmp_path)  # stored build 19, study Study_1
    loaded = gl.load(str(path), build="19", study="NEW", nrows=1, trait="height", verbose=False)
    assert len(loaded.data) == 1 and loaded.data["POS"].tolist() == [10]
    assert loaded.meta["gwaslab"]["study_name"] == "NEW"
    assert loaded.meta["gwaslab"]["trait"] == "height"
    assert gl.load(str(path), build="hg19", verbose=False)._build == "19"
    with pytest.raises(InputError, match="Conflicting build"):
        gl.load(str(path), build="38", verbose=False)
    with pytest.raises(InputError, match="snpid, sep cannot be used with GSF"):
        gl.load(str(path), snpid="SNP", sep=",", verbose=False)


def test_gl_load_gsf_sets_build_when_stored_build_is_unknown(tmp_path):
    df = pd.DataFrame({"SNPID": ["1:10:A:G"], "CHR": [1], "POS": [10], "EA": ["G"], "NEA": ["A"], "P": [0.1]})
    path = tmp_path / "u.gsf"
    gl.Sumstats(df, fmt="gwaslab", verbose=False).save(fmt="gsf", out=str(path), verbose=False)
    loaded = gl.load(str(path), build="38", verbose=False)
    expected = gl.Sumstats(df, fmt="gwaslab", build="38", verbose=False)
    assert loaded._build == "38"
    assert loaded.data["STATUS"].tolist() == expected.data["STATUS"].tolist()
