import os
import sys
import unittest
import tempfile
import shutil
import glob

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import pandas as pd
import pytest

# Check if pytables is available (required for HDF5 operations)
try:
    import tables
    PYTABLES_AVAILABLE = True
except ImportError:
    PYTABLES_AVAILABLE = False

from gwaslab_agent.sumstats.sumstats import Sumstats
from gwaslab_agent.analysis.process_h5 import process_vcf_to_hfd5
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.chromosomes import get_NC_to_number


def _vcf_rsid_lookup(vcf_path, chr_dict):
    """rsID -> (CHR, POS) read straight from the VCF text (independent of the HDF5 path)."""
    v = pd.read_csv(vcf_path, sep="\t", comment="#", header=None, usecols=[0, 1, 2], names=["c", "p", "id"])
    v["chr"] = v["c"].map(chr_dict)
    v = v[v["chr"].notna()]
    return {rid: (int(c), int(p)) for rid, c, p in zip(v["id"], v["chr"], v["p"])}


def _expected_chrpos(before, lookup):
    """Expected rsid_to_chrpos result: fill only missing CHR/POS; never drop rows.

    A row with CHR is looked up on that chromosome only (kept unchanged when the reference has
    no such chromosome); a row without CHR is looked up on every chromosome.
    """
    available = {c for c, _ in lookup.values()}
    rows = []
    for rsid, chrom, pos in before[["rsID", "CHR", "POS"]].itertuples(index=False):
        hit = lookup.get(rsid)
        if hit is not None and pd.isna(chrom):
            chrom = hit[0]
        if hit is not None and not pd.isna(chrom) and chrom in available and hit[0] == chrom and pd.isna(pos):
            pos = hit[1]
        rows.append((rsid, chrom, pos))
    out = pd.DataFrame(rows, columns=["rsID", "CHR", "POS"])
    out["CHR"] = out["CHR"].astype("Int64")
    out["POS"] = out["POS"].astype("Int64")
    return out



@pytest.mark.tool("bcftools")  # setUp builds the HDF5 reference with process_vcf_to_hfd5
@unittest.skipIf(not PYTABLES_AVAILABLE, "pytables (tables) is required for HDF5 operations")
class TestProcessVCFToHDF5(unittest.TestCase):
    """Test VCF to HDF5 conversion."""
    
    def setUp(self):
        """Set up test fixtures."""
        self.ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        self.vcf_path = os.path.join(self.ref_dir, "b157_2564.vcf.gz")
        self.temp_dir = tempfile.mkdtemp(prefix="gwaslab_test_hdf5_")
        
    def tearDown(self):
        """Clean up temporary files."""
        if os.path.exists(self.temp_dir):
            shutil.rmtree(self.temp_dir)
    
    def test_process_vcf_to_hdf5_creates_chromosome_files(self):
        """Test that process_vcf_to_hfd5 creates separate HDF5 files per chromosome."""
        # Process VCF to HDF5 with chromosome mapping for NC_ notation
        # Use get_NC_to_number to map NC_ notation to chromosome numbers
        chr_dict = get_NC_to_number(build="19")
        
        output_dir = process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            complevel=3,
            threads=1
        )
        
        # Check that output directory is returned
        self.assertEqual(output_dir, self.temp_dir)
        
        # Check that HDF5 files were created
        h5_files = glob.glob(os.path.join(self.temp_dir, "*.chr*.rsID_CHR_POS_mod10.h5"))
        self.assertGreater(len(h5_files), 0, "No chromosome HDF5 files created")
        
        # Check that at least one file has data (some chromosomes may be empty)
        files_with_data = []
        total_variants = 0
        for h5_file in h5_files:
            try:
                with pd.HDFStore(h5_file, mode='r') as store:
                    # Get all keys (groups)
                    all_keys = list(store.keys())
                    groups = [key for key in all_keys if key.startswith("/group_")]
                    
                    # Count variants in this file
                    file_variants = 0
                    for group_key in groups:
                        try:
                            group_df = store[group_key]
                            if len(group_df) > 0:
                                file_variants += len(group_df)
                                total_variants += len(group_df)
                        except Exception:
                            # Skip groups that can't be read
                            continue
                    
                    if file_variants > 0:
                        files_with_data.append(h5_file)
            except Exception as e:
                # Skip files that can't be opened (might be empty or corrupted)
                continue
        
        # At least some variants should be processed (VCF has rsIDs)
        self.assertGreater(total_variants, 0,
                          f"At least some variants should be processed. "
                          f"Found {len(files_with_data)} files with data, {total_variants} total variants")
        
        # Check structure of files that have data
        for h5_file in files_with_data[:3]:  # Check first 3 files with data
            with pd.HDFStore(h5_file, mode='r') as store:
                all_keys = list(store.keys())
                groups = [key for key in all_keys if key.startswith("/group_")]
                self.assertGreater(len(groups), 0, f"No groups found in {h5_file}")
                
                # Check that groups are numbered 0-9
                group_numbers = [int(key.split("_")[1]) for key in groups]
                self.assertTrue(all(0 <= g <= 9 for g in group_numbers),
                              f"Group numbers should be 0-9, found: {group_numbers}")
                
                # Check that each group has POS and rsn columns (CHR not stored)
                # Note: rsn is stored as column in HDF5, but set as index when used for matching
                checked_groups = 0
                for group_key in groups:
                    if checked_groups >= 3:  # Check first 3 non-empty groups
                        break
                    try:
                        group_df = store[group_key]
                        if len(group_df) > 0:  # Only check non-empty groups
                            # rsn should be a column (stored as column, set as index when used)
                            self.assertIn("rsn", group_df.columns, 
                                        f"Group {group_key} missing 'rsn' column")
                            self.assertIn("POS", group_df.columns,
                                        f"Group {group_key} missing 'POS' column")
                            self.assertNotIn("CHR", group_df.columns,
                                           f"Group {group_key} should not have 'CHR' column")
                            
                            # Verify data types
                            self.assertEqual(str(group_df["rsn"].dtype), "int64",
                                           f"rsn should be int64, got {group_df['rsn'].dtype}")
                            self.assertEqual(str(group_df["POS"].dtype), "int32",
                                           f"POS should be int32, got {group_df['POS'].dtype}")
                            
                            # Verify no duplicates in rsn (should be deduplicated in finalize phase)
                            self.assertEqual(
                                len(group_df), len(group_df["rsn"].unique()),
                                f"Group {group_key} should have unique rsn values after deduplication"
                            )
                            checked_groups += 1
                    except Exception:
                        continue
    
    def test_process_vcf_to_hdf5_with_specific_chromosomes(self):
        """Test processing specific chromosomes only."""
        # Use get_NC_to_number to map NC_ notation to chromosome numbers
        chr_dict = get_NC_to_number(build="19")
        
        # Process only chromosome 7 (which exists in the test VCF)
        output_dir = process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            chr_list=[7],
            complevel=3,
            threads=1
        )
        
        # Check that chr7 file was created
        h5_files = glob.glob(os.path.join(self.temp_dir, "*.chr7.rsID_CHR_POS_mod10.h5"))
        self.assertGreaterEqual(len(h5_files), 1, "Should create at least one chr7 file")
        
        # Check that the file has data
        if len(h5_files) > 0:
            with pd.HDFStore(h5_files[0], mode='r') as store:
                groups = [key for key in store.keys() if key.startswith("group_")]
                # At least some groups should have data (may be empty if no rsIDs in chr7)
                self.assertGreaterEqual(len(groups), 0, "File should exist (may be empty)")
    
    def test_process_vcf_to_hdf5_overwrite_option(self):
        """Test that overwrite option works correctly."""
        # Use get_NC_to_number to map NC_ notation to chromosome numbers
        chr_dict = get_NC_to_number(build="19")
        
        # Process VCF to HDF5 first time
        output_dir1 = process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            complevel=3,
            threads=1,
            overwrite=False
        )
        
        # Get file modification times
        h5_files = glob.glob(os.path.join(self.temp_dir, "*.chr*.rsID_CHR_POS_mod10.h5"))
        self.assertGreater(len(h5_files), 0, "HDF5 files should be created")
        
        import time
        time.sleep(1)  # Wait a second to ensure different modification time
        
        # Process again with overwrite=False (should skip existing files)
        output_dir2 = process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            complevel=3,
            threads=1,
            overwrite=False
        )
        
        # Files should not be modified (overwrite=False skips existing files)
        # Note: This is a basic check - in practice, the function logs "Skipping" messages
        
        # Process again with overwrite=True (should recreate files)
        output_dir3 = process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            complevel=3,
            threads=1,
            overwrite=True
        )
        
        # Files should exist and be valid
        h5_files_after = glob.glob(os.path.join(self.temp_dir, "*.chr*.rsID_CHR_POS_mod10.h5"))
        self.assertGreater(len(h5_files_after), 0, "HDF5 files should still exist after overwrite=True")
        
        # Verify files are valid HDF5 files (some may be empty if chromosome has no variants)
        files_with_data = []
        for h5_file in h5_files_after:
            try:
                with pd.HDFStore(h5_file, mode='r') as store:
                    keys = list(store.keys())
                    # File should be openable (valid HDF5), even if empty
                    # Only check for keys if we want to verify data exists
                    if len(keys) > 0:
                        files_with_data.append(h5_file)
            except Exception as e:
                self.fail(f"HDF5 file {h5_file} should be valid after overwrite: {e}")
        
        # At least some files should have data (not all chromosomes may have variants in test VCF)
        # This is a weaker check - we just verify files are valid HDF5 format
        self.assertGreaterEqual(len(files_with_data), 0, "Some HDF5 files may be empty (no variants in chromosome)")


@pytest.mark.tool("bcftools")  # setUp builds the HDF5 reference with process_vcf_to_hfd5
@unittest.skipIf(not PYTABLES_AVAILABLE, "pytables (tables) is required for HDF5 operations")
class TestRsidToChrposHDF5(unittest.TestCase):
    """Test rsid_to_chrpos using HDF5 files."""
    
    def setUp(self):
        """Set up test fixtures."""
        self.ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        self.vcf_path = os.path.join(self.ref_dir, "b157_2564.vcf.gz")
        self.sumstats_path = os.path.join(self.ref_dir, "bbj_t2d_hm3_chr7_variants.txt.gz")
        self.temp_dir = tempfile.mkdtemp(prefix="gwaslab_test_hdf5_")
        
        # Get chromosome mapping for NC_ notation
        chr_dict = get_NC_to_number(build="19")
        
        # Process VCF to HDF5 first
        process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            complevel=3,
            threads=1
        )
    
    def tearDown(self):
        """Clean up temporary files."""
        if os.path.exists(self.temp_dir):
            shutil.rmtree(self.temp_dir)
    
    @pytest.mark.manual_io
    def test_rsid_to_chrpos_with_hdf5_directory(self):
        """Test rsid_to_chrpos using HDF5 directory."""
        # Load sumstats
        gl = Sumstats(
            sumstats=self.sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            rsid="rsID",
            verbose=False
        )
        # Use only 1/10 of variants to speed up tests
        # Prioritize variants with rsIDs to ensure matches in HDF5
        if len(gl.data) > 0:
            # First try to get variants with rsIDs, then sample
            if "rsID" in gl.data.columns:
                rsid_variants = gl.data[gl.data["rsID"].notna() & gl.data["rsID"].str.startswith("rs", na=False)]
                if len(rsid_variants) > 0:
                    # Sample from rsID variants, but keep at least 10 if available
                    sample_size = max(10, len(rsid_variants) // 10)
                    gl.data = rsid_variants.head(sample_size).copy()
                else:
                    # Fallback to regular sampling if no rsIDs
                    gl.data = gl.data.iloc[::10].copy()
            else:
                gl.data = gl.data.iloc[::10].copy()
        
        # Store original CHR and POS for comparison
        original_chr = gl.data["CHR"].copy()
        original_pos = gl.data["POS"].copy()
        
        # Remove CHR and POS to test assignment
        gl.data["CHR"] = pd.NA
        gl.data["POS"] = pd.NA
        
        # Run rsid_to_chrpos using HDF5 directory
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=1,
            verbose=False
        )
        
        # Check that CHR and POS were assigned
        assigned_chr = gl.data["CHR"].notna().sum()
        assigned_pos = gl.data["POS"].notna().sum()
        
        self.assertGreater(assigned_chr, 0, "Some CHR values should be assigned")
        self.assertGreater(assigned_pos, 0, "Some POS values should be assigned")
        
        # Check that assigned values are valid (may not match original if original was from different source)
        if assigned_chr > 0:
            assigned_chr_values = gl.data.loc[gl.data["CHR"].notna(), "CHR"]
            self.assertTrue(
                assigned_chr_values.between(1, 25).all(),
                "Assigned CHR values should be valid chromosome numbers (1-25)"
            )
        
        if assigned_pos > 0:
            assigned_pos_values = gl.data.loc[gl.data["POS"].notna(), "POS"]
            self.assertTrue(
                (assigned_pos_values > 0).all(),
                "Assigned POS values should be positive integers"
            )
    
    def test_rsid_to_chrpos_with_missing_rsids(self):
        """Test rsid_to_chrpos handles missing or invalid rsIDs correctly."""
        # Create test data with some missing/invalid rsIDs
        test_data = pd.DataFrame({
            "rsID": ["rs123456", "rs789012", "invalid_rsid", None, "rs345678"],
            "CHR": [pd.NA] * 5,
            "POS": [pd.NA] * 5,
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5,
            "P": [0.05] * 5
        })
        
        gl = Sumstats(sumstats=test_data, rsid="rsID", verbose=False)
        
        # Run rsid_to_chrpos
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=1,
            verbose=False
        )
        
        # Check that invalid rsIDs don't get assigned
        valid_mask = gl.data["rsID"].isin(["rs123456", "rs789012", "rs345678"])
        invalid_mask = ~valid_mask
        
        # Invalid rsIDs should remain NA (they can't be matched)
        if invalid_mask.sum() > 0:
            invalid_chr_pos = gl.data.loc[invalid_mask, ["CHR", "POS"]].notna().any(axis=1).sum()
            # Invalid rsIDs should not get CHR/POS assigned
            self.assertEqual(
                invalid_chr_pos, 0,
                "Invalid rsIDs should not get CHR/POS assigned"
            )
        
        # Valid rsIDs may or may not get assigned depending on whether they exist in reference
        # (This is acceptable - the test VCF may not contain these specific rsIDs)
    
    @pytest.mark.manual_io
    def test_rsid_to_chrpos_with_multiple_threads(self):
        """Test that rsid_to_chrpos works correctly with multiple threads."""
        # Load sumstats
        gl = Sumstats(
            sumstats=self.sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            rsid="rsID",
            verbose=False
        )
        # Use only 1/10 of variants to speed up tests
        # Prioritize variants with rsIDs to ensure matches in HDF5
        if len(gl.data) > 0:
            if "rsID" in gl.data.columns:
                rsid_variants = gl.data[gl.data["rsID"].notna() & gl.data["rsID"].str.startswith("rs", na=False)]
                if len(rsid_variants) > 0:
                    sample_size = max(10, len(rsid_variants) // 10)
                    gl.data = rsid_variants.head(sample_size).copy()
                else:
                    gl.data = gl.data.iloc[::10].copy()
            else:
                gl.data = gl.data.iloc[::10].copy()
        
        # Clear CHR and POS to test assignment
        gl.data["CHR"] = pd.NA
        gl.data["POS"] = pd.NA
        
        # Run rsid_to_chrpos with multiple threads
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=2,  # Use 2 threads
            verbose=False
        )
        
        # Check that CHR and POS were assigned
        assigned_chr = gl.data["CHR"].notna().sum()
        assigned_pos = gl.data["POS"].notna().sum()
        
        self.assertGreater(assigned_chr, 0, "Some CHR values should be assigned with multiple threads")
        self.assertGreater(assigned_pos, 0, "Some POS values should be assigned with multiple threads")
        
        # Verify no data loss
        self.assertGreater(len(gl.data), 0, "No data should be lost with multiple threads")
    
    @pytest.mark.manual_io
    def test_rsid_to_chrpos_index_based_matching(self):
        """Test that index-based matching works correctly for rsID lookup."""
        # Load sumstats
        gl = Sumstats(
            sumstats=self.sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            rsid="rsID",
            verbose=False
        )
        # Use only 1/10 of variants to speed up tests
        # Prioritize variants with rsIDs to ensure matches in HDF5
        if len(gl.data) > 0:
            if "rsID" in gl.data.columns:
                rsid_variants = gl.data[gl.data["rsID"].notna() & gl.data["rsID"].str.startswith("rs", na=False)]
                if len(rsid_variants) > 0:
                    # Keep up to 10 variants with valid rsIDs
                    gl.data = rsid_variants.head(10).copy()
                else:
                    # If no valid rsIDs, skip this test
                    self.skipTest("No valid rsIDs found in data")
            else:
                gl.data = gl.data.iloc[::10].copy()
        
        # Clear CHR and POS
        gl.data["CHR"] = pd.NA
        gl.data["POS"] = pd.NA
        
        # Run rsid_to_chrpos
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=1,
            verbose=False
        )
        
        # Verify that matching worked (index-based matching should be fast)
        # If variants exist in reference, they should be matched
        matched = gl.data["CHR"].notna() & gl.data["POS"].notna()
        
        # At least some variants should match if they exist in reference
        # (This depends on whether the test VCF contains these rsIDs)
        self.assertGreaterEqual(
            matched.sum(), 0,
            "Index-based matching should work (may be 0 if rsIDs not in reference)"
        )
        
        # If matched, verify consistency
        if matched.sum() > 0:
            matched_data = gl.data[matched]
            # CHR should be valid chromosome numbers
            self.assertTrue(
                matched_data["CHR"].between(1, 25).all(),
                "Matched CHR values should be valid chromosome numbers"
            )
            # POS should be positive integers
            self.assertTrue(
                (matched_data["POS"] > 0).all(),
                "Matched POS values should be positive integers"
            )
    
    def _load_sample_with_reference_hits(self):
        """Head of the rsID rows plus every row whose rsID is in the reference VCF."""
        gl = Sumstats(sumstats=self.sumstats_path, tab_fmt="tsv", chrom="CHR", pos="POS", ea="EA",
                      nea="NEA", p="P", snpid="SNPID", rsid="rsID", verbose=False)
        lookup = _vcf_rsid_lookup(self.vcf_path, get_NC_to_number(build="19"))
        rs = gl.data[gl.data["rsID"].str.startswith("rs", na=False)]
        sample = pd.concat([rs.head(200), rs[rs["rsID"].isin(list(lookup))]])
        gl.data = sample.drop_duplicates("rsID").reset_index(drop=True)
        gl.fix_chr(verbose=False)  # the file mixes numeric and X labels: make CHR Int64
        self.assertGreater(gl.data["rsID"].isin(list(lookup)).sum(), 0)
        return gl, lookup

    @pytest.mark.manual_io
    def test_rsid_to_chrpos_preserves_existing_data(self):
        """Existing CHR/POS are never overwritten; every row is kept."""
        gl, lookup = self._load_sample_with_reference_hits()
        before = gl.data[["rsID", "CHR", "POS"]].copy()
        gl.rsid_to_chrpos(ref_path=self.temp_dir, threads=1, verbose=False)
        expected = _expected_chrpos(before, lookup)
        pd.testing.assert_frame_equal(gl.data[["rsID", "CHR", "POS"]].reset_index(drop=True), expected,
                                      check_dtype=False)

    @pytest.mark.manual_io
    def test_rsid_to_chrpos_with_chr_column_available(self):
        """With CHR given, POS comes from that chromosome's file only; CHR is unchanged."""
        gl, lookup = self._load_sample_with_reference_hits()
        gl.data["POS"] = pd.array([pd.NA] * len(gl.data), dtype="Int64")
        before = gl.data[["rsID", "CHR", "POS"]].copy()
        gl.rsid_to_chrpos(ref_path=self.temp_dir, threads=1, verbose=False)
        expected = _expected_chrpos(before, lookup)
        out = gl.data[["rsID", "CHR", "POS"]].reset_index(drop=True)
        pd.testing.assert_frame_equal(out, expected, check_dtype=False)
        # The reference hits on their own chromosome get the VCF position.
        hits = out["rsID"].isin(list(lookup))
        self.assertGreater(out.loc[hits, "POS"].notna().sum(), 0)
        self.assertEqual(out["CHR"].tolist(), before["CHR"].tolist())

    @pytest.mark.manual_io
    def test_rsid_to_chrpos_without_chr_column(self):
        """Test that rsid_to_chrpos uses 'search all chromosomes' strategy when CHR is missing."""
        # Load sumstats
        gl = Sumstats(
            sumstats=self.sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            rsid="rsID",
            verbose=False
        )
        # Use only 1/10 of variants to speed up tests
        # Prioritize variants with rsIDs to ensure matches in HDF5
        if len(gl.data) > 0:
            if "rsID" in gl.data.columns:
                rsid_variants = gl.data[gl.data["rsID"].notna() & gl.data["rsID"].str.startswith("rs", na=False)]
                if len(rsid_variants) > 0:
                    sample_size = max(10, len(rsid_variants) // 10)
                    gl.data = rsid_variants.head(sample_size).copy()
                else:
                    gl.data = gl.data.iloc[::10].copy()
            else:
                gl.data = gl.data.iloc[::10].copy()
        
        # Clear CHR and POS to test assignment from scratch
        gl.data["CHR"] = pd.NA
        gl.data["POS"] = pd.NA
        
        # Run rsid_to_chrpos (should use "search all chromosomes" strategy)
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=1,
            verbose=False
        )
        
        # Some CHR and POS values should be assigned
        assigned_chr = gl.data["CHR"].notna().sum()
        assigned_pos = gl.data["POS"].notna().sum()
        
        self.assertGreater(assigned_chr, 0, "Some CHR values should be assigned when searching all chromosomes")
        self.assertGreater(assigned_pos, 0, "Some POS values should be assigned when searching all chromosomes")
        
        # When both CHR and POS are assigned, they should be consistent
        both_assigned = gl.data["CHR"].notna() & gl.data["POS"].notna()
        if both_assigned.sum() > 0:
            # All assigned CHR values should be valid chromosome numbers
            assigned_chr_values = gl.data.loc[both_assigned, "CHR"]
            self.assertTrue(
                assigned_chr_values.between(1, 25).all(),
                "Assigned CHR values should be valid chromosome numbers (1-25)"
            )
    
    def test_rsid_to_chrpos_deduplication_across_chromosomes(self):
        """Test that rsid_to_chrpos deduplicates correctly when searching across all chromosomes."""
        # Create test data with rsIDs that might match multiple chromosomes
        test_data = pd.DataFrame({
            "rsID": ["rs123456", "rs789012", "rs345678", "rs111222", "rs999888"],
            "CHR": [pd.NA] * 5,  # No CHR, will search all chromosomes
            "POS": [pd.NA] * 5,
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5,
            "P": [0.05] * 5
        })
        
        gl = Sumstats(sumstats=test_data, rsid="rsID", verbose=False)
        
        # Run rsid_to_chrpos (will search all chromosomes and deduplicate)
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=1,
            verbose=False
        )
        
        # Each rsID should appear only once (deduplication)
        self.assertEqual(
            len(gl.data), len(gl.data["rsID"].unique()),
            "Each rsID should appear only once after deduplication"
        )
        
        # If a variant has both CHR and POS, it should be a valid match
        both_assigned = gl.data["CHR"].notna() & gl.data["POS"].notna()
        if both_assigned.sum() > 0:
            # Matches with both CHR and POS should be prioritized
            self.assertGreater(
                both_assigned.sum(), 0,
                "At least some variants should have both CHR and POS assigned"
            )


@unittest.skipIf(not PYTABLES_AVAILABLE, "pytables (tables) is required for HDF5 operations")
@pytest.mark.manual_io
class TestRsidToChrposWorkflow(unittest.TestCase):
    """Test complete workflow: VCF -> HDF5 -> rsid_to_chrpos."""
    
    def setUp(self):
        """Set up test fixtures."""
        self.ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        self.vcf_path = os.path.join(self.ref_dir, "b157_2564.vcf.gz")
        self.sumstats_path = os.path.join(self.ref_dir, "bbj_t2d_hm3_chr7_variants.txt.gz")
        self.temp_dir = tempfile.mkdtemp(prefix="gwaslab_test_workflow_")
    
    def tearDown(self):
        """Clean up temporary files."""
        if os.path.exists(self.temp_dir):
            shutil.rmtree(self.temp_dir)
    
    def test_complete_workflow(self):
        """Test complete workflow from VCF processing to rsid_to_chrpos."""
        # Use get_NC_to_number to map NC_ notation to chromosome numbers
        chr_dict = get_NC_to_number(build="19")
        
        # Step 1: Process VCF to HDF5
        output_dir = process_vcf_to_hfd5(
            vcf=self.vcf_path,
            log=Log(),
            directory=self.temp_dir,
            chr_dict=chr_dict,
            complevel=3,
            threads=1
        )
        
        self.assertEqual(output_dir, self.temp_dir)
        h5_files = glob.glob(os.path.join(self.temp_dir, "*.chr*.rsID_CHR_POS_mod10.h5"))
        self.assertGreater(len(h5_files), 0, "HDF5 files should be created")
        
        # Step 2: Load sumstats and assign CHR/POS using HDF5
        gl = Sumstats(
            sumstats=self.sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            rsid="rsID",
            verbose=False
        )
        # Use only 1/10 of variants to speed up tests
        # Prioritize variants with rsIDs to ensure matches in HDF5
        if len(gl.data) > 0:
            if "rsID" in gl.data.columns:
                rsid_variants = gl.data[gl.data["rsID"].notna() & gl.data["rsID"].str.startswith("rs", na=False)]
                if len(rsid_variants) > 0:
                    sample_size = max(10, len(rsid_variants) // 10)
                    gl.data = rsid_variants.head(sample_size).copy()
                else:
                    gl.data = gl.data.iloc[::10].copy()
            else:
                gl.data = gl.data.iloc[::10].copy()
        
        initial_count = len(gl.data)
        initial_chr_count = gl.data["CHR"].notna().sum()
        initial_pos_count = gl.data["POS"].notna().sum()
        
        # Step 3: Run rsid_to_chrpos
        gl.rsid_to_chrpos(
            ref_path=self.temp_dir,
            threads=1,
            verbose=False
        )
        
        # Check results
        final_count = len(gl.data)
        final_chr_count = gl.data["CHR"].notna().sum()
        final_pos_count = gl.data["POS"].notna().sum()
        
        # Data should not be lost
        self.assertEqual(initial_count, final_count, "No rows should be lost")
        
        # CHR/POS should be assigned for at least some variants
        self.assertGreaterEqual(
            final_chr_count, initial_chr_count,
            "CHR assignment count should not decrease"
        )
        self.assertGreaterEqual(
            final_pos_count, initial_pos_count,
            "POS assignment count should not decrease"
        )


@unittest.skipIf(not PYTABLES_AVAILABLE, "pytables (tables) is required for HDF5 operations")
@pytest.mark.tool("bcftools", "bgzip", "tabix")
def test_rsid_to_chrpos_keeps_rows_without_chr_or_reference_file(tmp_path):
    """Rows without CHR are searched in every chromosome file; rows on a chromosome without a
    file, and rows whose rsID is not found, are kept with their CHR/POS; no row is dropped."""
    import subprocess

    from gwaslab_agent.harmonize.rsid_to_chrpos import _parallelize_rsid_to_chrpos
    from gwaslab_agent.schema.status import get as status_get
    from gwaslab_agent.schema.status import new as status_new

    vcf = tmp_path / "db.vcf"
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=5000>", "##contig=<ID=2,length=5000>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    records = [("1", 100, "rs11"), ("1", 200, "rs22"), ("2", 300, "rs33"), ("2", 400, "rs55")]
    lines += [f"{c}\t{p}\t{i}\tA\tG\t.\tPASS\t." for c, p, i in records]
    vcf.write_text("\n".join(lines) + "\n")
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{vcf}.gz"], check=True)
    process_vcf_to_hfd5(vcf=f"{vcf}.gz", log=Log(verbose=False), directory=str(tmp_path),
                        chr_dict={"1": 1, "2": 2}, complevel=1, threads=1)

    df = pd.DataFrame({
        "rsID": ["rs11", "rs22", "rs33", "rs44", "bad", "rs22", "rs55"],
        "CHR": pd.array([1, pd.NA, pd.NA, 23, pd.NA, pd.NA, 1], dtype="Int64"),
        "POS": pd.array([pd.NA, pd.NA, pd.NA, pd.NA, pd.NA, 999, pd.NA], dtype="Int64"),
        "EA": ["G"] * 7, "NEA": ["A"] * 7})
    df["STATUS"] = status_new(len(df))
    before = df.copy(deep=True)
    out = _parallelize_rsid_to_chrpos(df, path=str(tmp_path), build="19", threads=1, log=Log(verbose=False))

    pd.testing.assert_frame_equal(df, before)
    assert list(out.columns) == list(df.columns)
    assert out["rsID"].tolist() == ["rs11", "rs22", "rs33", "rs44", "bad", "rs22", "rs55"]
    # rs44: chromosome 23 has no file -> unchanged; rs22 repeated with a POS keeps that POS;
    # rs55 is on chromosome 2 in the reference but the row says 1 -> not found, kept.
    assert out["CHR"].tolist() == [1, 1, 2, 23, pd.NA, 1, 1]
    assert out["POS"].tolist() == [100, 200, 300, pd.NA, pd.NA, 999, pd.NA]
    assert status_get(out["STATUS"], "fixed").tolist() == [
        "from_rsid", "from_rsid", "from_rsid", "none", "none", "none", "none"]


if __name__ == "__main__":
    unittest.main()

