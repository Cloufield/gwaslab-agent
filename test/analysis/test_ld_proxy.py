"""
Test suite for get_proxy function to find LD proxy variants.

Tests cover:
- Basic proxy finding with VCF reference
- Finding proxies with include_all option
- Handling SNPs not found in VCF
- Edge cases with empty results
- Multiple SNPs in snplist
"""

import os
import sys
import unittest
import pandas as pd
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from gwaslab_agent.sumstats.sumstats import Sumstats

# Test data paths
TEST_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
SUMMSTATS_PATH = os.path.join(TEST_DIR, "bbj_t2d_hm3_chr7_variants.txt.gz")
VCF_PATH = os.path.join(TEST_DIR, "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")


@pytest.mark.extra("allel", "pysam")
@pytest.mark.tool("tabix")
def test_vcf_ld_uses_pairwise_complete_calls_and_allele_matches(tmp_path):
    import pysam
    import gwaslab_agent as gl

    plain = tmp_path / "ld.vcf"
    plain.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\n'
        '1\t10\tlead\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/0\t0/1\t0/1\t1/1\t1/1\n'
        '1\t20\tproxy\tC\tT\t.\tPASS\t.\tGT\t0/0\t./.\t0/1\t1/1\t0/.\t0/1\n'
        '1\t30\twrong\tA\tC\t.\tPASS\t.\tGT\t0/0\t0/0\t0/1\t0/1\t1/1\t1/1\n'
        '1\t40\talt2\tA\tC,G\t.\tPASS\t.\tGT\t0/0\t0/0\t0/2\t0/2\t2/2\t1/1\n',
        encoding="utf-8",
    )
    vcf = pysam.tabix_index(str(plain), preset="vcf")
    data = pd.DataFrame({"SNPID": ["proxy", "lead", "wrong", "alt2"], "CHR": [1] * 4,
                         "POS": [20, 10, 30, 40], "EA": ["C", "G", "G", "G"],
                         "NEA": ["T", "A", "A", "A"], "P": [0.01, 0.001, 0.03, 0.02]})
    table = tmp_path / "sumstats.tsv"
    data.to_csv(table, sep="\t", index=False)
    study = gl.load(table, fmt="gwaslab", build="19", verbose=False)
    matched, matrix = study.get_ld_matrix_from_vcf(vcf_path=vcf, region="1:1-40", verbose=False)
    assert matched["SNPID"].tolist() == ["proxy", "lead", "alt2"]
    np.testing.assert_allclose(matrix[1], [0.25, 1, 1], atol=1e-6)
    np.testing.assert_allclose(matrix, matrix.T, atol=1e-6)
    _, singleton = study.get_ld_matrix_from_vcf(vcf_path=vcf, region="1:1-10", verbose=False)
    assert singleton.shape == (1, 1)
    assert singleton[0, 0] == pytest.approx(1)
    proxies = study.get_proxy(snplist=["lead"], ref_path=vcf, ld_threshold=0.1, verbose=False)
    assert "wrong" not in proxies["SNPID"].tolist()
    assert proxies.set_index("SNPID").loc["proxy", "RSQ"] == pytest.approx(0.25, abs=1e-6)


@pytest.mark.manual_io
class TestGetProxyBasic(unittest.TestCase):
    """Test basic get_proxy functionality."""
    
    @classmethod
    def setUpClass(cls):
        """Set up test fixtures once for all tests."""
        # Check if test data files exist
        if not os.path.exists(SUMMSTATS_PATH):
            raise unittest.SkipTest(f"Test data file not found: {SUMMSTATS_PATH}")
        if not os.path.exists(VCF_PATH):
            raise unittest.SkipTest(f"Test data file not found: {VCF_PATH}")
        
        # Load sumstats
        cls.sumstats = Sumstats(
            sumstats=SUMMSTATS_PATH,
            snpid="SNPID",
            chrom="CHR",
            pos="POS",
            ea="EA",
            nea="NEA",
            p="P",
            build="19",
            verbose=False
        )
        cls.sumstats.basic_check(verbose=False)
        
        # VCF region: chr7:126253550-128253550
        # Filter sumstats to SNPs in VCF region for more reliable tests
        cls.vcf_start = 126253550
        cls.vcf_end = 128253550
        cls.sumstats_in_region = cls.sumstats.data[
            (cls.sumstats.data["CHR"] == 7) &
            (cls.sumstats.data["POS"] >= cls.vcf_start) &
            (cls.sumstats.data["POS"] <= cls.vcf_end)
        ].copy()
    
    def test_get_proxy_basic(self):
        """Test basic get_proxy functionality with a single SNP."""
        # Get a SNP from the sumstats in VCF region
        if len(self.sumstats_in_region) == 0:
            self.skipTest("No SNPs available in VCF region")
        
        test_snp = self.sumstats_in_region["SNPID"].iloc[0]
        result = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.8,
            verbose=False
        )
        
        # Check result structure
        self.assertIsNotNone(result)
        self.assertIsInstance(result, pd.DataFrame)
        
        # The first SNP of the region has proxies in the panel: check columns
        self.assertGreater(len(result), 0)
        expected_cols = ["SNPID", "CHR", "POS", "EA", "NEA", "RSQ", "LD_REF_VARIANT"]
        for col in expected_cols:
            self.assertIn(col, result.columns, f"Column {col} missing from result")

        # Check that RSQ values are above threshold
        self.assertTrue(
            (result["RSQ"] > 0.8).all(),
            "All RSQ values should be above threshold"
        )
    
    def test_get_proxy_multiple_snps(self):
        """Test get_proxy with multiple SNPs in snplist."""
        # Get multiple SNPs from the sumstats in VCF region
        if len(self.sumstats_in_region) < 2:
            self.skipTest("Not enough SNPs available in VCF region")
        
        test_snps = self.sumstats_in_region["SNPID"].head(3).tolist()
        
        result = self.sumstats.get_proxy(
            snplist=test_snps,
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.8,
            verbose=False
        )
        
        # Check result structure
        self.assertIsNotNone(result)
        self.assertIsInstance(result, pd.DataFrame)
        
        # If proxies found, check that LD_REF_VARIANT references the input SNPs
        self.assertGreater(len(result), 0)
        ref_variants = result["LD_REF_VARIANT"].unique()
        for ref_var in ref_variants:
            self.assertIn(ref_var, test_snps, f"LD_REF_VARIANT {ref_var} not in input snplist")
    
    def test_get_proxy_include_all(self):
        """Test get_proxy with include_all=True option."""
        # Get a SNP from the sumstats in VCF region
        if len(self.sumstats_in_region) == 0:
            self.skipTest("No SNPs available in VCF region")
        
        test_snp = self.sumstats_in_region["SNPID"].iloc[0]
        
        # Test with include_all=False (default)
        result_default = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.8,
            include_all=False,
            verbose=False
        )
        
        # Test with include_all=True
        result_all = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.8,
            include_all=True,
            verbose=False
        )
        
        # Check that include_all may return more or equal proxies
        self.assertIsNotNone(result_default)
        self.assertIsNotNone(result_all)
        self.assertIsInstance(result_default, pd.DataFrame)
        self.assertIsInstance(result_all, pd.DataFrame)
        
        # include_all should return at least as many proxies as default
        # (it includes variants not in sumstats)
        self.assertGreater(len(result_all), 0)
        self.assertGreaterEqual(
            len(result_all),
            len(result_default),
            "include_all=True should return at least as many proxies as include_all=False"
        )
    
    def test_get_proxy_empty_snplist(self):
        """Test get_proxy with empty snplist."""
        result = self.sumstats.get_proxy(
            snplist=[],
            ref_path=VCF_PATH,
            verbose=False
        )
        
        self.assertIsNotNone(result)
        self.assertIsInstance(result, pd.DataFrame)
        self.assertEqual(len(result), 0)
    
    def test_get_proxy_snp_not_in_sumstats(self):
        """Test get_proxy with SNP not in sumstats."""
        # Use a SNP ID that's unlikely to be in the sumstats
        fake_snp = "7:999999999_A_G"
        
        result = self.sumstats.get_proxy(
            snplist=[fake_snp],
            ref_path=VCF_PATH,
            verbose=False
        )
        
        # Should return empty DataFrame when SNP not found
        self.assertIsNotNone(result)
        self.assertIsInstance(result, pd.DataFrame)
        self.assertEqual(len(result), 0)
    
    def test_get_proxy_different_ld_threshold(self):
        """Test get_proxy with different LD thresholds."""
        if len(self.sumstats_in_region) == 0:
            self.skipTest("No SNPs available in VCF region")
        
        test_snp = self.sumstats_in_region["SNPID"].iloc[0]
        
        # Test with higher threshold (should return fewer proxies)
        result_high = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.9,
            verbose=False
        )
        
        # Test with lower threshold (should return more proxies)
        result_low = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.7,
            verbose=False
        )
        
        self.assertIsNotNone(result_high)
        self.assertIsNotNone(result_low)
        
        # Lower threshold should return at least as many proxies
        self.assertGreater(len(result_low), 0)
        self.assertGreaterEqual(
            len(result_low),
            len(result_high),
            "Lower LD threshold should return at least as many proxies"
        )
    
    def test_get_proxy_different_window_size(self):
        """Test get_proxy with different window sizes."""
        if len(self.sumstats_in_region) == 0:
            self.skipTest("No SNPs available in VCF region")
        
        test_snp = self.sumstats_in_region["SNPID"].iloc[0]
        
        # Test with smaller window
        result_small = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=100,
            ld_threshold=0.8,
            verbose=False
        )
        
        # Test with larger window
        result_large = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=1000,
            ld_threshold=0.8,
            verbose=False
        )
        
        self.assertIsNotNone(result_small)
        self.assertIsNotNone(result_large)
        
        # Larger window should return at least as many proxies
        self.assertGreater(len(result_large), 0)
        self.assertGreaterEqual(
            len(result_large),
            len(result_small),
            "Larger window should return at least as many proxies"
        )
    
    def test_get_proxy_result_sorted_by_rsq(self):
        """Test that get_proxy results are sorted by RSQ in descending order."""
        if len(self.sumstats_in_region) == 0:
            self.skipTest("No SNPs available in VCF region")
        
        test_snp = self.sumstats_in_region["SNPID"].iloc[0]
        result = self.sumstats.get_proxy(
            snplist=[test_snp],
            ref_path=VCF_PATH,
            window_kb=500,
            ld_threshold=0.8,
            verbose=False
        )
        
        self.assertGreater(len(result), 1)
        # Check that RSQ values are sorted in descending order
        rsq_values = result["RSQ"].values
        is_sorted = all(rsq_values[i] >= rsq_values[i+1] for i in range(len(rsq_values)-1))
        self.assertTrue(
            is_sorted,
            "RSQ values should be sorted in descending order"
        )



def _proxy_panel(tmp_path, n=60, m=8, seed=3):
    """A tabix-indexed VCF of ``m`` correlated variants; returns its path and dosages."""
    import pysam

    rng = np.random.default_rng(seed)
    base = rng.integers(0, 2, 2 * n)
    haps = []
    for j in range(m):
        h = base.copy()
        flip = rng.random(2 * n) < 0.04 * j
        h[flip] = 1 - h[flip]
        haps.append(h)
    haps[3] = haps[0].copy()  # r2 = 1 with the lead
    lines = ['##fileformat=VCFv4.2', '##contig=<ID=1,length=10000000>',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                        *[f"s{i}" for i in range(n)]])]
    for j, h in enumerate(haps):
        lines.append("\t".join(["1", str(5_000_000 + 100 * j), f"v{j}", "A", "G", ".", "PASS", ".", "GT",
                                *[f"{h[2 * i]}|{h[2 * i + 1]}" for i in range(n)]]))
    plain = tmp_path / "proxy.vcf"
    plain.write_text("\n".join(lines) + "\n")
    dosage = np.array([h[0::2] + h[1::2] for h in haps], dtype=float)
    return pysam.tabix_index(str(plain), preset="vcf"), dosage


def _proxy_study(ids, beta=None):
    import gwaslab_agent as gl

    frame = pd.DataFrame({"SNPID": [f"v{j}" for j in ids], "CHR": 1, "POS": [5_000_000 + 100 * j for j in ids],
                          "EA": "G", "NEA": "A", "BETA": 0.1, "SE": 0.01, "P": 1e-9})
    if beta is not None:
        frame["BETA"] = [beta.get(j, 0.1) for j in ids]
    return gl.Sumstats(frame, fmt="gwaslab", build="19", verbose=False)


def _best(dosage, lead, candidates):
    r2 = {j: np.corrcoef(dosage[lead], dosage[j])[0, 1] ** 2 for j in candidates}
    # Highest r2, then nearest, then lower position.
    return min(candidates, key=lambda j: (-round(r2[j], 12), abs(j - lead), j)), r2


@pytest.mark.extra("allel", "pysam")
@pytest.mark.tool("tabix")
def test_extract_with_ld_proxy_variant_absent_from_study2(tmp_path):
    import gwaslab_agent as gl

    vcf, dosage = _proxy_panel(tmp_path)
    m = len(dosage)
    multi = gl.SumstatsMulti([_proxy_study(range(m)), _proxy_study(range(1, m))], keep_all_variants=False,
                             verbose=False)
    out = multi.extract_with_ld_proxy(variant_ids=["v0", "v2"], vcf=vcf, window_kb=100, ld_r2=0.3, verbose=False)
    expected, r2 = _best(dosage, 0, list(range(1, m)))
    assert expected == 3  # the perfect-LD copy
    assert out["SNPID"].tolist() == ["v2", f"v{expected}"]
    assert out["LD_REF_VARIANT"].iloc[1] == "v0"
    assert out["RSQ"].iloc[1] == pytest.approx(r2[expected], abs=1e-6)


@pytest.mark.extra("allel", "pysam")
@pytest.mark.tool("tabix")
def test_extract_with_ld_proxy_invalid_study2_stats(tmp_path):
    import gwaslab_agent as gl

    vcf, dosage = _proxy_panel(tmp_path)
    m = len(dosage)
    # v0 is in study 2 but its study-2 BETA is missing; v3 (r2 = 1) is also invalid in study 2,
    # so it may not serve as the proxy.
    study2 = _proxy_study(range(m), beta={0: np.nan, 3: np.nan})
    multi = gl.SumstatsMulti([_proxy_study(range(m)), study2], keep_all_variants=True, verbose=False)
    out = multi.extract_with_ld_proxy(variant_ids=["v0"], vcf=vcf, window_kb=100, ld_r2=0.1, verbose=False)
    expected, r2 = _best(dosage, 0, [j for j in range(1, m) if j != 3])
    assert out["SNPID"].tolist() == [f"v{expected}"]
    assert out["RSQ"].iloc[0] == pytest.approx(r2[expected], abs=1e-6)
    assert np.isfinite(out[["BETA_1", "SE_1", "BETA_2", "SE_2"]].to_numpy(float)).all()


if __name__ == "__main__":
    # Run tests
    unittest.main(verbosity=2)
