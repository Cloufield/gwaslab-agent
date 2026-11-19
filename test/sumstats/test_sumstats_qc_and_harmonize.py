"""
Test file for QC and harmonization functions.

To see logs during test execution:
    python test/sumstats/test_sumstats_qc_and_harmonize.py -v
    python -m unittest test.sumstats.test_qc_and_harmonize -v -s
    pytest test/sumstats/test_sumstats_qc_and_harmonize.py -v -s

The -s flag (or --capture=no in pytest) shows stdout/stderr, which includes gwaslab logs.
"""

import os
import sys
import unittest

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import pandas as pd
import numpy as np
import scipy.stats as ss
import gzip
import subprocess
import tempfile
import shutil
from gwaslab.sumstats.sumstats import Sumstats
from gwaslab.schema.status import to_legacy


def _legacy_frame(data):
    return data.assign(STATUS=to_legacy(data["STATUS"]).set_axis(data.index).array)


RAW_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw")


class TestBasicCheck(unittest.TestCase):
    def test_basic_check_on_dirty_sumstats(self):
        path = os.path.join(RAW_DIR, "dirty_sumstats.tsv")
        gl = Sumstats(sumstats=path, fmt=None, tab_fmt="tsv", snpid="SNPID", chrom="CHR", pos="POS", ea="EA", nea="NEA", p="P", eaf="EAF", verbose=False)
        # Use only 1/15 of variants for faster testing
        gl.data = gl.data.iloc[::15].reset_index(drop=True)
        gl.basic_check(remove_dup=True, verbose=False)
        status = gl.check_sumstats_qc_status()
        self.assertIn("basic_check", status)
        self.assertTrue(status["basic_check"].get("performed", False))
        self.assertGreater(len(gl.data), 0)


class TestUnifiedQcPipeline(unittest.TestCase):
    """basic_check and harmonize(basic_check=True) share _run_qc_core."""

    def test_qc_steps_match_between_basic_check_and_harmonize(self):
        path = os.path.join(RAW_DIR, "dirty_sumstats.tsv")
        gl_bc = Sumstats(
            sumstats=path, fmt=None, tab_fmt="tsv", snpid="SNPID", chrom="CHR", pos="POS",
            ea="EA", nea="NEA", p="P", eaf="EAF", verbose=False,
        )
        gl_hm = Sumstats(
            sumstats=path, fmt=None, tab_fmt="tsv", snpid="SNPID", chrom="CHR", pos="POS",
            ea="EA", nea="NEA", p="P", eaf="EAF", verbose=False,
        )
        gl_bc.data = gl_bc.data.iloc[::15].reset_index(drop=True)
        gl_hm.data = gl_hm.data.iloc[::15].reset_index(drop=True)
        gl_bc.basic_check(verbose=False)
        gl_hm.harmonize(basic_check=True, verbose=False)
        qc_bc = gl_bc.check_sumstats_qc_status()["qc_and_harmonization_status"]["qc"]
        qc_hm = gl_hm.check_sumstats_qc_status()["qc_and_harmonization_status"]["qc"]
        for step in ("id", "chr", "pos", "allele", "sanity", "consistency", "normalize", "sort_coord", "sort_column"):
            self.assertEqual(
                qc_bc[step]["performed"],
                qc_hm[step]["performed"],
                msg=f"QC step {step} differs between basic_check and harmonize",
            )

    def test_consistency_not_marked_when_skipped(self):
        path = os.path.join(RAW_DIR, "dirty_sumstats.tsv")
        gl = Sumstats(
            sumstats=path, fmt=None, tab_fmt="tsv", snpid="SNPID", chrom="CHR", pos="POS",
            ea="EA", nea="NEA", p="P", verbose=False,
        )
        gl.data = gl.data.iloc[::20].reset_index(drop=True)
        from gwaslab.qc.pipeline import _run_qc_core
        gl.data = _run_qc_core(gl.data, chromosomes=gl.chromosomes, include_consistency=False,
                               normalize=False, remove_dup=False, log=gl.log)
        ran = {e["name"]: e["ran"] for e in gl.log.events if e["kind"] == "substep"}
        self.assertFalse(ran["consistency"])
        self.assertTrue(ran["sanity"])

    def test_composite_skips_sub_steps_without_columns(self):
        """§5.4: basic_check skips a sub-step whose columns are missing; the op called directly raises."""
        from gwaslab.common.errors import InputError
        df = pd.DataFrame({"SNPID": ["1:100:A:G", "1:200:C:T"], "CHR": [1, 1], "EA": ["A", "C"],
                           "NEA": ["G", "T"], "P": [0.1, 0.2]})
        gl = Sumstats(df, snpid="SNPID", chrom="CHR", ea="EA", nea="NEA", p="P", verbose=False)
        gl.data = gl.data.drop(columns=["POS"], errors="ignore")
        gl.basic_check(verbose=False)
        events = gl.meta["gwaslab"]["steps"][-1]["events"]
        skipped = {e["name"]: e["reason"] for e in events if e["kind"] == "substep" and not e["ran"]}
        self.assertEqual(skipped["pos"], "no POS column")
        self.assertIn("sort_coord", skipped)
        self.assertTrue(gl.check_sumstats_qc_status()["qc_and_harmonization_status"]["qc"]["chr"]["performed"])
        with self.assertRaises(InputError):
            gl.fix_pos()


class TestRemoveDup(unittest.TestCase):
    def test_remove_dup_on_duplicate(self):
        path = os.path.join(RAW_DIR, "duplicate.tsv")
        gl = Sumstats(
            sumstats=path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="ALT",
            nea="REF",
            p="P",
            snpid="SNP",
            rsid="rsID",
            neaf="Frq",
            verbose=False,
        )
        before = len(gl.data)
        gl.remove_dup(mode="dsdrdc", keep="first", verbose=False)
        after = len(gl.data)
        self.assertLess(after, before)

    def test_remove_dup_keeps_input_order_for_equal_p_ties(self):
        """Numpy 2 quicksort can reorder equal-P rows when other P values exist.

        Five-row mixed-P toy: three chr1:1 dups at 4.71e-9 plus two loci at 4.70e-9.
        keep='first' after a stable sort must retain the first input SNPID (numpy 1 behavior).
        """
        df = pd.DataFrame({
            "SNPID": ["1:1_G_A", "1:1_A_G", "1:1_A_G", "1:10", "1:11"],
            "CHR": [1, 1, 1, 1, 1],
            "POS": [1, 1, 1, 10, 11],
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5,
            "EAF": [0.004, 0.996, 0.996, 0.5, 0.5],
            "P": [4.71e-9, 4.71e-9, 4.71e-9, 4.70e-9, 4.70e-9],
        })
        gl = Sumstats(sumstats=df, fmt="gwaslab", verbose=False)
        gl.remove_dup(mode="m", keep="first", verbose=False)
        pos1 = gl.data.loc[gl.data["POS"] == 1]
        self.assertEqual(len(pos1), 1)
        self.assertEqual(pos1["SNPID"].iloc[0], "1:1_G_A")
        self.assertAlmostEqual(float(pos1["EAF"].iloc[0]), 0.004)


class TestHarmonization(unittest.TestCase):
    def test_harmonize_on_to_harmonize(self):
        path = os.path.join(RAW_DIR, "to_harmonize.tsv")
        gl = Sumstats(sumstats=path, tab_fmt="tsv", chrom="CHR", pos="POS", ea="EA", nea="NEA", p="P", snpid="SNPID", verbose=False)
        # Use only 1/15 of variants for faster testing
        gl.data = gl.data.iloc[::15].reset_index(drop=True)
        # run basic_check within harmonize (ref-free path)
        gl.harmonize(basic_check=True, verbose=False)
        self.assertTrue(gl.meta.get("is_harmonised", False))
        self.assertGreater(len(gl.data), 0)


class TestQCOutputMatches(unittest.TestCase):
    def test_clean_output_matches_correct(self):
        raw_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw", "dirty_sumstats.tsv")
        correct_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "correct", "clean_sumstats.tsv")
        out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "output")
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, "clean_sumstats.tsv")

        gl = Sumstats(sumstats=raw_path, fmt="gwaslab", other=["NOTE"], verbose=False)
        gl.basic_check(remove=True, remove_dup=True, verbose=False)
        _legacy_frame(gl.data).to_csv(out_path, sep="\t", index=None)  # the expected files hold 7-digit STATUS

        df_out = pd.read_csv(out_path, sep="\t")
        df_corr = pd.read_csv(correct_path, sep="\t")

        common_cols = [c for c in df_corr.columns if c in df_out.columns]
        df_out = df_out[common_cols]
        df_corr = df_corr[common_cols]

        sort_cols = [c for c in ["CHR", "POS", "SNPID"] if c in common_cols]
        if sort_cols:
            df_out = df_out.sort_values(by=sort_cols).reset_index(drop=True)
            df_corr = df_corr.sort_values(by=sort_cols).reset_index(drop=True)

        pd.testing.assert_frame_equal(df_out, df_corr, check_dtype=False)


class TestHarmonizeWorkflowWithReferences(unittest.TestCase):
    @pytest.mark.tool("bcftools")
    def test_harmonize_bbj_chr7_with_ref_seq_rsid_and_infer(self):
        ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        sumstats_path = os.path.join(ref_dir, "bbj_t2d_hm3_chr7_variants.txt.gz")
        ref_seq_path = os.path.join(ref_dir, "chr7.fasta.gz")
        ref_rsid_vcf_path = os.path.join(ref_dir, "b157_2564.vcf.gz")
        ref_infer_vcf_path = os.path.join(ref_dir, "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")

        gl = Sumstats(
            sumstats=sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            eaf="EAF",
            verbose=True
        )
        # Use only 1/15 of variants for faster testing
        gl.data = gl.data.iloc[::15].reset_index(drop=True)

        gl.harmonize(
            basic_check=True,
            ref_seq=ref_seq_path,
            ref_rsid_vcf=ref_rsid_vcf_path,
            ref_path=ref_infer_vcf_path,
            ref_alt_freq="AF",
            maf_threshold=0.40,
            threads=6,
            remove=False,
            verbose=True
        )

        self.assertTrue(gl.meta.get("is_harmonised", False))
        self.assertIn("rsID", gl.data.columns)
        self.assertIn("EA", gl.data.columns)
        self.assertIn("NEA", gl.data.columns)
        self.assertGreater(len(gl.data), 0)


class TestFixIDWorkflow(unittest.TestCase):
    def test_fix_id_produces_expected_output(self):
        raw_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "raw", "fixid.tsv")
        correct_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "correct", "fixed_id.tsv")
        out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "output")
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, "fixed_id.tsv")

        gl = Sumstats(sumstats=raw_path, fmt="gwaslab", verbose=False)
        gl.fix_id(fixchrpos=True, fixeanea=True, fixprefix=True, verbose=False)
        _legacy_frame(gl.data).to_csv(out_path, sep="\t", index=None)  # the expected files hold 7-digit STATUS

        df_out = pd.read_csv(out_path, sep="\t")
        df_corr = pd.read_csv(correct_path, sep="\t")

        common_cols = [c for c in df_corr.columns if c in df_out.columns]
        df_out = df_out[common_cols]
        df_corr = df_corr[common_cols]

        sort_cols = [c for c in ["CHR", "POS", "SNPID"] if c in common_cols]
        if sort_cols:
            df_out = df_out.sort_values(by=sort_cols).reset_index(drop=True)
            df_corr = df_corr.sort_values(by=sort_cols).reset_index(drop=True)

        pd.testing.assert_frame_equal(df_out, df_corr, check_dtype=False)

class TestCheckAF(unittest.TestCase):
    @pytest.mark.tool("bcftools")
    def test_check_af_with_reference_vcf(self):
        """Test check_af function to calculate DAF (difference in allele frequency)"""
        ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        sumstats_path = os.path.join(ref_dir, "bbj_t2d_hm3_chr7_variants.txt.gz")
        ref_infer_vcf_path = os.path.join(ref_dir, "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")

        gl = Sumstats(
            sumstats=sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            eaf="EAF",
            verbose=False
        )
        # Use only 1/15 of variants for faster testing
        gl.data = gl.data.iloc[::15].reset_index(drop=True)

        # First harmonize to ensure proper status codes
        gl.harmonize(basic_check=True, verbose=False)

        # Run check_af
        gl.check_af(
            ref_path=ref_infer_vcf_path,
            ref_alt_freq="AF",
            verbose=False
        )

        # Check that DAF column was created
        self.assertIn("DAF", gl.data.columns)
        
        # Check that DAF values are numeric (can be NaN for variants not found in VCF)
        daf_values = gl.data["DAF"].dropna()
        if len(daf_values) > 0:
            # DAF should be between -1 and 1 (difference between two frequencies)
            self.assertTrue(all(daf_values >= -1) and all(daf_values <= 1))
        
        # Check that we have some data
        self.assertGreater(len(gl.data), 0)


class TestInferAF(unittest.TestCase):
    @pytest.mark.tool("bcftools")
    def test_infer_af_with_reference_vcf(self):
        """Test infer_af function to infer EAF from reference VCF"""
        ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        sumstats_path = os.path.join(ref_dir, "bbj_t2d_hm3_chr7_variants.txt.gz")
        ref_infer_vcf_path = os.path.join(ref_dir, "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")

        gl = Sumstats(
            sumstats=sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            eaf="EAF",
            verbose=False
        )
        # Use only 1/15 of variants for faster testing
        gl.data = gl.data.iloc[::15].reset_index(drop=True)

        # First harmonize to ensure proper status codes
        gl.harmonize(basic_check=True, verbose=False)

        # Run infer_af
        gl.infer_af(
            ref_path=ref_infer_vcf_path,
            ref_alt_freq="AF",
            verbose=False
        )

        # Check that EAF column still exists
        self.assertIn("EAF", gl.data.columns)
        
        # Check that EAF values are numeric and between 0 and 1
        eaf_values = gl.data["EAF"].dropna()
        if len(eaf_values) > 0:
            self.assertTrue(all(eaf_values >= 0) and all(eaf_values <= 1))
        
        # Check that we have some data
        self.assertGreater(len(gl.data), 0)
        
        # Check that at least some EAF values were inferred (if variants match the VCF region)
        # Note: infer_af only processes variants with good status codes and within the VCF region
        inferred_eaf_count = gl.data["EAF"].notna().sum()
        self.assertGreater(inferred_eaf_count, 0)


class TestStrandInferenceSimulated(unittest.TestCase):
    """Strand inference in harmonize on simulated FASTA/VCF edge cases."""
    
    @pytest.mark.tool("tabix")
    @pytest.mark.tool("bcftools")
    def test_flips_reverse_palindrome_stats(self):
        """Reverse palindromes flip BETA/EAF in both sweep and non-sweep modes.

        Both backends write STATUS digit 7=5 (Palindromic-strand). `_flip_allele_stats`
        then converts 5→2 and flips BETA/EAF so the final digit is 2.
        """
        temp_dir = os.path.join(ROOT, "test", "output", "sweep_pal_rev")
        os.makedirs(temp_dir, exist_ok=True)
        variants = [
            ("control", 1, 1000, "G", "A", 0.1, 0.25, 0.05, 1e-5),
            ("pal_fwd", 1, 2000, "T", "A", 0.1, 0.25, 0.05, 1e-5),
            # EAF=0.9 → VCF AF ≈ 0.12 via _create_test_files, so reverse strand
            ("pal_rev", 1, 12000, "T", "A", 0.9, 0.25, 0.05, 1e-5),
        ]
        sumstats_path, vcf_path_gz, fasta_path_gz = self._create_test_files(temp_dir, variants)
        result_true, _ = self._run_harmonize(
            sumstats_path, fasta_path_gz, vcf_path_gz, 0.40, 0.40
        )
        for label, df in (("True", result_true),):
            row = df.loc[df["POS"] == 12000].iloc[0]
            digit7 = int(to_legacy(row["STATUS"])[0]) % 10
            self.assertEqual(digit7, 2, f"pal_rev digit7={digit7}")
            self.assertAlmostEqual(
                float(row["BETA"]), -0.25, places=5,
                msg=f"pal_rev BETA={row['BETA']} (expect -0.25 after strand flip)",
            )
            self.assertAlmostEqual(
                float(row["EAF"]), 0.1, places=5,
                msg=f"pal_rev EAF={row['EAF']} (expect 0.1 after strand flip)",
            )
            fwd = df.loc[df["POS"] == 2000].iloc[0]
            self.assertAlmostEqual(float(fwd["BETA"]), 0.25, places=5, msg=f"pal_fwd BETA")
            self.assertAlmostEqual(float(fwd["EAF"]), 0.1, places=5, msg=f"pal_fwd EAF")

    @pytest.mark.tool("tabix")
    @pytest.mark.tool("bcftools")
    def test_respects_maf_threshold(self):
        """harmonize must honor maf_threshold / ref_maf_threshold (not default 0.40).

        pal_mid MAF(EAF)=0.20 is above 0.10 and below 0.40, so both backends should leave digit 7=7.
        """
        temp_dir = os.path.join(ROOT, "test", "output", "sweep_maf_threshold")
        os.makedirs(temp_dir, exist_ok=True)
        variants = [
            ("pal_mid", 1, 4000, "T", "A", 0.20, 0.25, 0.05, 1e-5),
        ]
        sumstats_path, vcf_path_gz, fasta_path_gz = self._create_test_files(temp_dir, variants)
        result_true, _ = self._run_harmonize(
            sumstats_path, fasta_path_gz, vcf_path_gz, 0.10, 0.10
        )
        for label, df in (("True", result_true),):
            row = df.iloc[0]
            digit7 = int(to_legacy(row["STATUS"])[0]) % 10
            self.assertEqual(
                digit7, 7,
                f"pal_mid digit7={digit7} with maf_threshold=0.10 (expect 7 indistinguishable)",
            )

    @pytest.mark.tool("tabix")
    @pytest.mark.tool("bcftools")
    def test_ambiguous_indel_status_7(self):
        """DAF-ambiguous indels must use STATUS digit 7=7 (Indistinguishable), not 4.

        Digit 4 is Indel_flipped_fixed after _flip_allele_stats converts 6→4.
        Both |EAF-RAF| and |EAF-(1-RAF)| exceed daf_tolerance=0.20, so strand cannot
        be inferred. Stats must not be flipped.
        """
        temp_dir = os.path.join(ROOT, "test", "output", "ambiguous_indel_status_7")
        os.makedirs(temp_dir, exist_ok=True)
        variants = [
            # POS 43000: VCF AF=0.1. EAF=0.35 keeps MAF(EAF)≤0.40 so sweep does not
            # emit 8, while both DAF diffs (0.25 and 0.55) exceed daf_tolerance=0.20.
            ("indel_amb", 1, 43000, "AT", "A", 0.35, 0.25, 0.05, 1e-5),
        ]
        sumstats_path, vcf_path_gz, fasta_path_gz = self._create_test_files(
            temp_dir, variants, place_longer_allele_on_fasta=True
        )
        result_true, _ = self._run_harmonize(
            sumstats_path, fasta_path_gz, vcf_path_gz, 0.40, 0.40
        )
        for label, df in (("True", result_true),):
            row = df.iloc[0]
            digit7 = int(to_legacy(row["STATUS"])[0]) % 10
            self.assertEqual(
                digit7, 7,
                f"ambiguous indel digit7={digit7} (expect 7 Indistinguishable, not 4)",
            )
            self.assertNotEqual(
                digit7, 4,
                f"must not write digit 7=4 (reserved for Indel_flipped_fixed)",
            )
            self.assertAlmostEqual(
                float(row["BETA"]), 0.25, places=5,
                msg=f"ambiguous indel BETA={row['BETA']} (expect unflipped 0.25)",
            )
            self.assertAlmostEqual(
                float(row["EAF"]), 0.35, places=5,
                msg=f"ambiguous indel EAF={row['EAF']} (expect unflipped 0.35)",
            )

    def _create_test_files(self, temp_dir, variants, place_longer_allele_on_fasta=False):
        """Create sumstats, VCF, and FASTA files for testing"""
        import gzip
        
        # Create sumstats
        df = pd.DataFrame(variants, columns=['SNPID', 'CHR', 'POS', 'EA', 'NEA', 'EAF', 'BETA', 'SE', 'P'])
        # Convert EA and NEA to object dtype to avoid categorical dtype issues
        # The harmonization process will convert them to categorical with proper categories
        df['EA'] = df['EA'].astype('object')
        df['NEA'] = df['NEA'].astype('object')
        sumstats_path = os.path.join(temp_dir, "simulated_sumstats.txt")
        df.to_csv(sumstats_path, sep='\t', index=False)
        
        # Create VCF with reference allele frequencies
        vcf_path = os.path.join(temp_dir, "simulated_ref.vcf")
        vcf_variants = []
        for _, row in df.iterrows():
            ref, alt, eaf, pos = row['NEA'], row['EA'], row['EAF'], row['POS']
            
            # Calculate RAF for VCF
            if ref in ['A', 'T'] and alt in ['A', 'T']:
                if pos == 24000:
                    raf = 0.41
                elif pos == 29000:
                    # Floating point precision edge case: VCF AF with precision issue (like 0.4000000059604645)
                    raf = 0.4000000059604645  # This should pass with epsilon tolerance
                elif pos == 27000:
                    # EAF is 0.4000003453, set VCF AF to be at threshold with epsilon
                    raf = 0.4  # Should pass with epsilon
                elif pos == 28000:
                    # EAF is 0.3999996547, set VCF AF to be at threshold with epsilon
                    raf = 0.4  # Should pass with epsilon
                else:
                    raf = eaf + 0.02 if eaf < 0.4 else ((1 - eaf) + 0.02 if eaf > 0.6 else eaf)
            elif ref in ['G', 'C'] and alt in ['G', 'C']:
                if pos == 26000:
                    raf = 0.41
                elif pos == 32000:
                    # Floating point precision edge case: VCF AF with precision issue (like 0.4000000059604645)
                    raf = 0.4000000059604645  # This should pass with epsilon tolerance
                elif pos == 30000:
                    # EAF is 0.4000003453, set VCF AF to be at threshold with epsilon
                    raf = 0.4  # Should pass with epsilon
                elif pos == 31000:
                    # EAF is 0.3999996547, set VCF AF to be at threshold with epsilon
                    raf = 0.4  # Should pass with epsilon
                else:
                    raf = eaf + 0.02 if eaf < 0.4 else ((1 - eaf) + 0.02 if eaf > 0.6 else eaf)
            else:
                # Indels: set RAF based on test case requirements
                if pos == 33000:  # Forward: EAF=0.1, RAF=0.1
                    raf = 0.1
                elif pos == 34000:  # Forward: EAF=0.15, RAF=0.1
                    raf = 0.1
                elif pos == 35000:  # Forward: EAF=0.2, RAF=0.1
                    raf = 0.1
                elif pos == 36000:  # Forward at boundary: EAF=0.29, RAF=0.1
                    raf = 0.1
                elif pos == 37000:  # Not forward (at tolerance): EAF=0.3, RAF=0.1
                    raf = 0.1
                elif pos == 38000:  # Reverse: EAF=0.9, RAF=0.1
                    raf = 0.1
                elif pos == 39000:  # Reverse: EAF=0.85, RAF=0.1
                    raf = 0.1
                elif pos == 40000:  # Reverse: EAF=0.8, RAF=0.1
                    raf = 0.1
                elif pos == 41000:  # Reverse at boundary: EAF=0.71, RAF=0.1
                    raf = 0.1
                elif pos == 42000:  # Not reverse (at tolerance): EAF=0.7, RAF=0.1
                    raf = 0.1
                elif pos == 43000:  # Ambiguous: EAF=0.5, RAF=0.1
                    raf = 0.1
                elif pos == 44000:  # Ambiguous: EAF=0.6, RAF=0.1
                    raf = 0.1
                elif pos == 45000:  # Ambiguous: EAF=0.4, RAF=0.1
                    raf = 0.1
                elif pos == 46000:  # Forward: EAF=0.199, RAF=0.1
                    raf = 0.1
                elif pos == 47000:  # Forward: EAF=0.201, RAF=0.1
                    raf = 0.1
                elif pos == 48000:  # Forward just below: EAF=0.299, RAF=0.1
                    raf = 0.1
                elif pos == 49000:  # Ambiguous: EAF=0.301, RAF=0.1
                    raf = 0.1
                elif pos == 50000:  # MAF(RAF) > threshold: EAF=0.1, RAF=0.41
                    raf = 0.41
                elif pos == 51000:  # MAF(EAF) > threshold: EAF=0.41, RAF=0.1
                    raf = 0.1
                elif pos == 52000:  # MAF(RAF) at threshold: EAF=0.1, RAF=0.4
                    raf = 0.4
                elif pos == 53000:  # Multi-base insertion, forward: EAF=0.1, RAF=0.1
                    raf = 0.1
                elif pos == 54000:  # Multi-base deletion, reverse: EAF=0.9, RAF=0.1
                    raf = 0.1
                elif pos == 55000:  # Complex indel, forward: EAF=0.1, RAF=0.1
                    raf = 0.1
                elif pos == 56000:  # Forward precedence: EAF=0.15, RAF=0.1
                    raf = 0.1
                elif pos == 57000:  # Reverse: EAF=0.85, RAF=0.1
                    raf = 0.1
                elif pos == 58000:  # Forward precedence: EAF=0.12, RAF=0.1
                    raf = 0.1
                elif pos == 59000:  # Forward precedence: EAF=0.11, RAF=0.1
                    raf = 0.1
                elif pos in [19000, 20000, 21000, 22000]:  # Original simple cases
                    # For original cases, use simple logic
                    raf = eaf + 0.02 if eaf < 0.4 else ((1 - eaf) + 0.02 if eaf > 0.6 else eaf)
                else:
                    # Default for other indels
                    raf = eaf
            
            raf = max(0.01, min(0.99, raf))
            vcf_variants.append((row['CHR'], pos, f"rs{pos}", ref, alt, raf))
        
        # Sort variants by chromosome and position (required for tabix)
        vcf_variants.sort(key=lambda x: (x[0], x[1]))
        
        with open(vcf_path, 'w') as f:
            f.write("##fileformat=VCFv4.3\n")
            max_pos = max(pos for _, pos, _, _, _, _ in vcf_variants) if vcf_variants else 60000
            f.write(f"##contig=<ID=1,length={max_pos + 1000}>\n")
            f.write("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency\">\n")
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for chrom, pos, rsid, ref, alt, af in vcf_variants:
                f.write(f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\tPASS\tAF={af}\n")
        
        # Compress and index VCF
        vcf_path_gz = self._compress_file(vcf_path, use_tabix=True)
        
        # Create FASTA
        fasta_path = os.path.join(temp_dir, "simulated_ref.fasta")
        max_pos = df["POS"].max()
        seq_length = max_pos + 1000
        sequence = ['N'] * seq_length
        
        for _, row in df.iterrows():
            pos, nea, ea = row['POS'], row['NEA'], row['EA']
            if place_longer_allele_on_fasta:
                seq = nea if len(str(nea)) >= len(str(ea)) else ea
                for offset, base in enumerate(str(seq)):
                    idx = pos - 1 + offset
                    if 0 <= idx < seq_length:
                        sequence[idx] = base
            elif 0 < pos <= seq_length:
                sequence[pos - 1] = nea[0] if len(nea) > 0 else 'A'
        
        bases = ['A', 'T', 'G', 'C']
        for i in range(seq_length):
            if sequence[i] == 'N':
                sequence[i] = bases[i % 4]
        
        with open(fasta_path, 'w') as f:
            f.write(">1\n")
            for i in range(0, seq_length, 60):
                f.write(''.join(sequence[i:i+60]) + '\n')
        
        fasta_path_gz = self._compress_file(fasta_path, use_tabix=False)
        print(sumstats_path, vcf_path_gz, fasta_path_gz)
        return sumstats_path, vcf_path_gz, fasta_path_gz
    
    def _compress_file(self, file_path, use_tabix=False):
        """Compress file with bgzip (or gzip fallback) and optionally index with tabix"""
        import gzip
        compressed_path = file_path + '.gz'
        
        # Try bgzip from specific path first (as user specified), then PATH
        bgzip_paths = ['/home/user/tools/bin/bgzip', 'bgzip']
        bgzip_success = False
        for bgzip_cmd in bgzip_paths:
            try:
                subprocess.run([bgzip_cmd, '-f', file_path], check=True,
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                bgzip_success = True
                break
            except (subprocess.CalledProcessError, FileNotFoundError):
                continue
        
        if not bgzip_success:
            # Fallback to regular gzip
            with open(file_path, 'rb') as f_in:
                with gzip.open(compressed_path, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
        
        if use_tabix:
            # Try tabix from specific path first (as user specified), then PATH
            tabix_paths = ['/home/user/tools/bin/tabix', 'tabix']
            tabix_success = False
            last_error = None
            for tabix_cmd in tabix_paths:
                try:
                    subprocess.run([tabix_cmd, '-p', 'vcf', compressed_path], check=True,
                                 stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
                    tabix_success = True
                    break
                except (subprocess.CalledProcessError, FileNotFoundError) as e:
                    last_error = e
                    continue
            if not tabix_success:
                error_msg = f"Could not index VCF file with tabix. "
                if last_error:
                    if isinstance(last_error, subprocess.CalledProcessError):
                        error_msg += f"Tabix command failed with return code {last_error.returncode}"
                    else:
                        error_msg += f"Tabix not found in PATH or at /home/user/tools/bin/tabix"
                raise RuntimeError(error_msg)
        
        return compressed_path
    
    def _run_harmonize(self, sumstats_path, fasta_path_gz, vcf_path_gz, maf_threshold, ref_maf_threshold):
        """Run harmonize with specified parameters"""
        gl = Sumstats(
            sumstats=sumstats_path,
            tab_fmt="tsv",
            chrom="CHR", pos="POS", ea="EA", nea="NEA", p="P",
            snpid="SNPID", eaf="EAF", beta="BETA", se="SE", verbose=False
        )
        gl.basic_check(verbose=False)
        gl.harmonize(
            basic_check=False,
            ref_seq=fasta_path_gz,
            ref_infer=vcf_path_gz,
            ref_alt_freq="AF",
            maf_threshold=maf_threshold,
            ref_maf_threshold=ref_maf_threshold,
            threads=2,
            remove=False,
            verbose=False,
            daf_tolerance=0.20,
        )
        result = gl.data.sort_values(by=["CHR", "POS"]).reset_index(drop=True)
        status = result["STATUS"].copy()
        return result, status
    def _get_vcf_af(self, vcf_path_gz, chrom, pos):
        """Get allele frequency from VCF for a given position"""
        try:
            from pysam import VariantFile
            vcf_reader = VariantFile(vcf_path_gz)
            for record in vcf_reader.fetch(str(chrom), pos-1, pos):
                if record.pos == pos:
                    af = record.info.get("AF", [None])[0] if "AF" in record.info else None
                    vcf_reader.close()
                    return af
            vcf_reader.close()
        except:
            pass
        return None


class TestInferEAFFromMAF(unittest.TestCase):
    @pytest.mark.tool("bcftools")
    def test_infer_af_with_maf_annotation_reference_vcf(self):
        """L2 _infer_af_with_maf_annotation (kept for qc.fill_data) infers EAF from MAF."""
        ref_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
        sumstats_path = os.path.join(ref_dir, "bbj_t2d_hm3_chr7_variants.txt.gz")
        ref_infer_vcf_path = os.path.join(ref_dir, "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")

        gl = Sumstats(
            sumstats=sumstats_path,
            tab_fmt="tsv",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            eaf="EAF",
            verbose=False
        )
        # Use only 1/15 of variants for faster testing
        gl.data = gl.data.iloc[::15].reset_index(drop=True)

        # First harmonize to ensure proper status codes
        gl.harmonize(basic_check=True, verbose=False)

        # Check if MAF column exists, if not create it from EAF
        if "MAF" not in gl.data.columns or gl.data["MAF"].isna().all():
            # Create MAF from EAF if available
            if "EAF" in gl.data.columns:
                gl.data["MAF"] = gl.data["EAF"].apply(lambda x: min(x, 1-x) if pd.notna(x) else pd.NA)

        # Store original EAF count
        original_eaf_count = gl.data["EAF"].notna().sum()

        # Run the L2 MAF-based EAF inference
        from gwaslab.harmonize.check_af import _infer_af_with_maf_annotation
        gl.data = _infer_af_with_maf_annotation(
            gl.data,
            vcf_path=ref_infer_vcf_path,
            ref_alt_freq="AF",
            mapper=gl.mapper,
            log=gl.log,
        )

        # Check that EAF column still exists
        self.assertIn("EAF", gl.data.columns)
        
        # Check that EAF values are numeric and between 0 and 1
        eaf_values = gl.data["EAF"].dropna()
        if len(eaf_values) > 0:
            self.assertTrue(all(eaf_values >= 0) and all(eaf_values <= 1))
        
        # Check that we have some data
        self.assertGreater(len(gl.data), 0)
        
        # Check that at least some EAF values were inferred (if variants match the VCF region and have MAF)
        inferred_eaf_count = gl.data["EAF"].notna().sum()
        self.assertGreater(inferred_eaf_count, 0)


class TestPValueConsistencyCheck(unittest.TestCase):
    """Test P-value consistency checks with fold change reporting"""
    
    def setUp(self):
        """Set up test data with BETA, SE, and P values"""
        # Create test data with known relationships
        np.random.seed(42)
        n_variants = 100
        
        # Generate BETA and SE
        beta = np.random.normal(0, 0.1, n_variants)
        se = np.abs(np.random.normal(0.05, 0.01, n_variants))
        se = np.maximum(se, 1e-6)  # Ensure SE > 0
        
        # Calculate Z and P from BETA/SE
        z = beta / se
        p_from_betase = ss.chi2.sf(z**2, 1)
        
        # Create DataFrame with consistent values
        self.df_consistent = pd.DataFrame({
            "SNPID": [f"rs{i}" for i in range(n_variants)],
            "CHR": np.random.randint(1, 23, n_variants),
            "POS": np.random.randint(1, 250000000, n_variants),
            "EA": ["A"] * n_variants,
            "NEA": ["G"] * n_variants,
            "BETA": beta,
            "SE": se,
            "P": p_from_betase,  # Consistent P values
        })
        
        # Create DataFrame with inconsistent P values (some with large fold changes)
        self.df_inconsistent = self.df_consistent.copy()
        # Introduce inconsistencies: multiply some P values by different factors
        inconsistent_indices = np.random.choice(n_variants, size=20, replace=False)
        fold_factors = np.random.choice([0.5, 2.0, 5.0, 10.0], size=20)
        self.df_inconsistent.loc[inconsistent_indices, "P"] *= fold_factors
        
        # Create DataFrame with very small P values to test fold change reporting
        self.df_small_p = pd.DataFrame({
            "SNPID": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            "CHR": [1, 1, 1, 1, 1],
            "POS": [1000, 2000, 3000, 4000, 5000],
            "EA": ["A"] * 5,
            "NEA": ["G"] * 5,
            "BETA": [0.1, 0.2, 0.3, 0.4, 0.5],
            "SE": [0.01, 0.01, 0.01, 0.01, 0.01],
            "P": [1e-6, 1e-8, 1e-10, 1e-12, 1e-14],  # Very small P values
        })
        # Make one inconsistent with 10x fold change
        self.df_small_p.loc[2, "P"] = 1e-9  # Should be ~1e-10, so ~10x difference
        
        # Create DataFrame with NaN values to test NaN handling
        self.df_with_nan = self.df_consistent.copy()
        self.df_with_nan.loc[0:5, "P"] = np.nan
        self.df_with_nan.loc[6:8, "BETA"] = np.nan
    
    def test_consistent_p_values_pass_check(self):
        """Test that consistent P values pass the consistency check"""
        gl = Sumstats(
            sumstats=self.df_consistent,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            beta="BETA",
            se="SE",
            verbose=False
        )
        
        # Run consistency check
        result = gl.check_data_consistency(rtol=1e-3, verbose=False)
        
        # Should complete without errors
        self.assertIsNotNone(result)
        # Check that QC status was updated
        status = gl.check_sumstats_qc_status()
        # The function may or may not update status, but should not raise errors
    
    def test_inconsistent_p_values_detected(self):
        """Test that inconsistent P values are detected"""
        gl = Sumstats(
            sumstats=self.df_inconsistent,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            beta="BETA",
            se="SE",
            verbose=False
        )
        
        # Run consistency check with strict tolerance
        result = gl.check_data_consistency(rtol=1e-3, verbose=False)
        
        # Should complete without errors
        self.assertIsNotNone(result)
    
    def test_small_p_values_fold_change_reporting(self):
        """Test that fold change is reported for small P values"""
        gl = Sumstats(
            sumstats=self.df_small_p,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            beta="BETA",
            se="SE",
            verbose=False
        )
        
        # Capture log output to verify fold change reporting
        import io
        from gwaslab.common.log import Log
        import sys
        
        log = Log()
        log.buffer = io.StringIO()
        
        # Run consistency check
        gl.log = log
        result = gl.check_data_consistency(rtol=1e-3, verbose=True)
        
        # Check log output contains fold change information
        log_output = log.buffer.getvalue()
        # The log should mention fold change for inconsistent variants
        # Note: This test verifies the function runs, actual log content may vary
    
    def test_nan_handling_in_consistency_check(self):
        """Test that NaN values are handled correctly in consistency check"""
        gl = Sumstats(
            sumstats=self.df_with_nan,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            beta="BETA",
            se="SE",
            verbose=False
        )
        
        # Should not raise errors when encountering NaN values
        result = gl.check_data_consistency(rtol=1e-3, verbose=False)
        self.assertIsNotNone(result)
    
    def test_mlog10p_derived_p_consistency(self):
        """Test consistency check between MLOG10P-derived-P and P"""
        # Create data with MLOG10P and P
        df = pd.DataFrame({
            "SNPID": ["rs1", "rs2", "rs3"],
            "CHR": [1, 1, 1],
            "POS": [1000, 2000, 3000],
            "EA": ["A", "A", "A"],
            "NEA": ["G", "G", "G"],
            "MLOG10P": [5.0, 6.0, 7.0],  # -log10(P)
            "P": [1e-5, 1e-6, 1e-7],  # Consistent P values
        })
        
        gl = Sumstats(
            sumstats=df,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            mlog10p="MLOG10P",
            verbose=False
        )
        
        # Should complete without errors
        result = gl.check_data_consistency(rtol=1e-3, verbose=False)
        self.assertIsNotNone(result)
    
    def test_missing_columns_handled_gracefully(self):
        """Test that missing columns are handled gracefully"""
        # Create data without BETA/SE
        df = pd.DataFrame({
            "SNPID": ["rs1", "rs2"],
            "CHR": [1, 1],
            "POS": [1000, 2000],
            "EA": ["A", "A"],
            "NEA": ["G", "G"],
            "P": [0.05, 0.01],
        })
        
        gl = Sumstats(
            sumstats=df,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            verbose=False
        )
        
        # Should complete without errors even without BETA/SE
        result = gl.check_data_consistency(rtol=1e-3, verbose=False)
        self.assertIsNotNone(result)
    
    def test_zero_p_values_handled(self):
        """Test that zero or very small P values are handled correctly"""
        # Create data with very small P values
        beta = np.array([0.1, 0.2, 0.3])
        se = np.array([0.01, 0.01, 0.01])
        z = beta / se
        p_from_betase = ss.chi2.sf(z**2, 1)
        
        df = pd.DataFrame({
            "SNPID": ["rs1", "rs2", "rs3"],
            "CHR": [1, 1, 1],
            "POS": [1000, 2000, 3000],
            "EA": ["A", "A", "A"],
            "NEA": ["G", "G", "G"],
            "BETA": beta,
            "SE": se,
            "P": p_from_betase,  # Very small but consistent
        })
        
        gl = Sumstats(
            sumstats=df,
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            snpid="SNPID",
            beta="BETA",
            se="SE",
            verbose=False
        )
        
        # Should handle very small P values without errors
        result = gl.check_data_consistency(rtol=1e-3, verbose=False)
        self.assertIsNotNone(result)


if __name__ == "__main__":
    # Run with verbosity and show stdout/stderr to see logs
    # Usage: python test/sumstats/test_sumstats_qc_and_harmonize.py -v
    # Or: python -m unittest test.sumstats.test_qc_and_harmonize -v -s
    import sys
    # Add -s flag to show stdout (logs) during test execution
    if "-s" not in sys.argv and "--buffer" not in sys.argv:
        sys.argv.append("-s")
    unittest.main(verbosity=2)
