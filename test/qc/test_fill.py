import os
import sys
import unittest
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from scipy.stats import chi2, norm

from gwaslab_agent.qc.fill import fill_data
from gwaslab_agent.common.log import Log


class TestFillData(unittest.TestCase):
    """Comprehensive tests for _fill_data function."""
    
    def setUp(self):
        """Set up test fixtures."""
        self.log = Log()
        self.n_variants = 100
        
    def _create_base_sumstats(self, **columns):
        """Create a base sumstats DataFrame with specified columns."""
        data = {
            "SNPID": [f"rs{i}" for i in range(self.n_variants)],
            "CHR": np.random.randint(1, 23, self.n_variants),
            "POS": np.random.randint(1_000, 2_000_000, self.n_variants),
            "EA": np.random.choice(["A", "T", "G", "C"], self.n_variants),
            "NEA": np.random.choice(["A", "T", "G", "C"], self.n_variants),
        }
        data.update(columns)
        return pd.DataFrame(data)
    
    # ========== Basic Single-Step Conversions ==========
    
    def test_fill_p_from_mlog10p(self):
        """Test filling P from MLOG10P."""
        mlog10p = np.random.uniform(0, 10, self.n_variants)
        sumstats = self._create_base_sumstats(MLOG10P=mlog10p)
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        
        self.assertIn("P", result.columns)
        np.testing.assert_allclose(result["P"], 10**(-mlog10p), rtol=1e-10)

    def test_fill_p_mantissa_exponent_from_mlog10p(self):
        """Test filling P_MANTISSA/P_EXPONENT from MLOG10P."""
        cases = [
            (10.0, 1.0, -10.0),
            (10.5, 10 ** 0.5, -11.0),
            (350.0, 1.0, -350.0),
            (0.0, 1.0, 0.0),
        ]
        for mlog10p_val, exp_mantissa, exp_exponent in cases:
            sumstats = pd.DataFrame({
                "SNPID": ["rs1"],
                "CHR": [1],
                "POS": [100],
                "EA": ["A"],
                "NEA": ["G"],
                "MLOG10P": [mlog10p_val],
            })
            result = fill_data(
                sumstats,
                cols=["P_MANTISSA", "P_EXPONENT"],
                log=self.log,
            )
            self.assertIn("P_MANTISSA", result.columns)
            self.assertIn("P_EXPONENT", result.columns)
            self.assertAlmostEqual(result["P_MANTISSA"].iloc[0], exp_mantissa, places=10)
            self.assertAlmostEqual(result["P_EXPONENT"].iloc[0], exp_exponent, places=10)
            if mlog10p_val <= 308:
                reconstructed = result["P_MANTISSA"].iloc[0] * (10 ** result["P_EXPONENT"].iloc[0])
                np.testing.assert_allclose(reconstructed, 10 ** (-mlog10p_val), rtol=1e-10)

    def test_fill_p_mantissa_exponent_atomic_pair(self):
        """Requesting only P_MANTISSA still fills both columns."""
        sumstats = pd.DataFrame({
            "SNPID": ["rs1"],
            "CHR": [1],
            "POS": [100],
            "EA": ["A"],
            "NEA": ["G"],
            "MLOG10P": [8.0],
        })
        result = fill_data(sumstats, cols=["P_MANTISSA"], log=self.log)
        self.assertIn("P_MANTISSA", result.columns)
        self.assertIn("P_EXPONENT", result.columns)
        self.assertAlmostEqual(result["P_MANTISSA"].iloc[0], 1.0, places=10)
        self.assertAlmostEqual(result["P_EXPONENT"].iloc[0], -8.0, places=10)
    
    def test_fill_p_from_z(self):
        """P from Z is the two-sided normal tail, 2 * Phi(-|Z|)."""
        z = np.random.normal(0, 2, self.n_variants)
        result = fill_data(self._create_base_sumstats(Z=z), cols=["P"], log=self.log)
        np.testing.assert_allclose(result["P"], 2 * norm.sf(np.abs(z)), rtol=1e-12)
    
    def test_fill_p_from_chisq(self):
        """P from CHISQ (no DOF column) is the chi-square(1) upper tail."""
        chisq = np.random.chisquare(1, self.n_variants)
        result = fill_data(self._create_base_sumstats(CHISQ=chisq), cols=["P"], log=self.log)
        np.testing.assert_allclose(result["P"], chi2.sf(chisq, 1), rtol=1e-12)
    
    def test_fill_z_from_beta_se(self):
        """Test filling Z from BETA/SE."""
        beta = np.random.normal(0, 0.1, self.n_variants)
        se = np.random.uniform(0.01, 0.1, self.n_variants)
        sumstats = self._create_base_sumstats(BETA=beta, SE=se)
        
        result = fill_data(sumstats, cols=["Z"], log=self.log)
        
        
        self.assertIn("Z", result.columns)
        np.testing.assert_allclose(result["Z"], beta / se, rtol=1e-10)
    
    def test_fill_chisq_from_z(self):
        """Test filling CHISQ from Z."""
        z = np.random.normal(0, 2, self.n_variants)
        sumstats = self._create_base_sumstats(Z=z)
        
        result = fill_data(sumstats, cols=["CHISQ"], log=self.log)
        
        self.assertIn("CHISQ", result.columns)
        np.testing.assert_allclose(result["CHISQ"], z**2, rtol=1e-10)
    
    def test_fill_chisq_from_p(self):
        """CHISQ from P inverts the chi-square(1) tail: CHISQ = Phi^-1(1 - P/2)^2."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        result = fill_data(self._create_base_sumstats(P=p), cols=["CHISQ"], log=self.log)
        np.testing.assert_allclose(result["CHISQ"], norm.isf(p / 2) ** 2, rtol=1e-9)
    
    def test_fill_beta_from_or(self):
        """Test filling BETA from OR."""
        or_val = np.random.uniform(0.5, 2.0, self.n_variants)
        sumstats = self._create_base_sumstats(OR=or_val)
        
        result = fill_data(sumstats, cols=["BETA"], log=self.log)
        
        
        self.assertIn("BETA", result.columns)
        np.testing.assert_allclose(result["BETA"], np.log(or_val), rtol=1e-10)
    
    def test_fill_or_from_beta(self):
        """Test filling OR from BETA."""
        beta = np.random.normal(0, 0.2, self.n_variants)
        sumstats = self._create_base_sumstats(BETA=beta)
        
        result = fill_data(sumstats, cols=["OR"], log=self.log)
        
        self.assertIn("OR", result.columns)
        self.assertNotIn("OR_95L", result.columns)  # only requested columns are written
        self.assertNotIn("OR_95U", result.columns)
        np.testing.assert_allclose(result["OR"], np.exp(beta), rtol=1e-10)
    
    def test_fill_or_confidence_intervals(self):
        """OR = exp(BETA), OR_95L/U = exp(BETA -/+ Phi^-1(0.975) * SE), each a requested target."""
        beta = np.random.normal(0, 0.1, self.n_variants)
        se = np.random.uniform(0.01, 0.1, self.n_variants)
        result = fill_data(self._create_base_sumstats(BETA=beta, SE=se), cols=["OR", "OR_95L", "OR_95U"],
                           log=self.log)
        z975 = norm.ppf(0.975)
        np.testing.assert_allclose(result["OR"], np.exp(beta), rtol=1e-12)
        np.testing.assert_allclose(result["OR_95L"], np.exp(beta - z975 * se), rtol=1e-12)
        np.testing.assert_allclose(result["OR_95U"], np.exp(beta + z975 * se), rtol=1e-12)
    
    def test_fill_se_from_beta_p(self):
        """SE = |BETA| / Phi^-1(1 - P/2)."""
        beta = np.random.normal(0, 0.1, self.n_variants)
        p = np.random.uniform(1e-6, 0.1, self.n_variants)
        result = fill_data(self._create_base_sumstats(BETA=beta, P=p), cols=["SE"], log=self.log)
        np.testing.assert_allclose(result["SE"], np.abs(beta) / norm.isf(p / 2), rtol=1e-9)
    
    def test_fill_se_from_or_or95u(self):
        """SE = log(OR_95U / OR) / Phi^-1(0.975)."""
        or_val = np.random.uniform(0.5, 2.0, self.n_variants)
        or_95u = or_val * np.random.uniform(1.01, 1.5, self.n_variants)
        result = fill_data(self._create_base_sumstats(OR=or_val, OR_95U=or_95u), cols=["SE"], log=self.log)
        np.testing.assert_allclose(result["SE"], np.log(or_95u / or_val) / norm.ppf(0.975), rtol=1e-12)
    
    def test_fill_se_from_or_or95l(self):
        """SE = log(OR / OR_95L) / Phi^-1(0.975)."""
        or_val = np.random.uniform(0.5, 2.0, self.n_variants)
        or_95l = or_val * np.random.uniform(0.5, 0.99, self.n_variants)
        result = fill_data(self._create_base_sumstats(OR=or_val, OR_95L=or_95l), cols=["SE"], log=self.log)
        np.testing.assert_allclose(result["SE"], np.log(or_val / or_95l) / norm.ppf(0.975), rtol=1e-12)
    
    def test_fill_mlog10p_from_p(self):
        """Test filling MLOG10P from P."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        sumstats = self._create_base_sumstats(P=p)
        
        result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        
        
        self.assertIn("MLOG10P", result.columns)
        np.testing.assert_allclose(result["MLOG10P"], -np.log10(p), rtol=1e-10)
    
    def test_fill_maf_from_eaf(self):
        """Test filling MAF from EAF."""
        eaf = np.random.uniform(0.01, 0.99, self.n_variants)
        sumstats = self._create_base_sumstats(EAF=eaf)
        
        result = fill_data(sumstats, cols=["MAF"], log=self.log)
        
        expected_maf = np.minimum(eaf, 1 - eaf)
        
        self.assertIn("MAF", result.columns)
        np.testing.assert_allclose(result["MAF"], expected_maf, rtol=1e-10)
    
    def test_fill_sig_from_p(self):
        """Test filling SIGNIFICANT from P."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        sumstats = self._create_base_sumstats(P=p)
        
        result = fill_data(sumstats, cols=["SIG"], sig_level=5e-8, log=self.log)
        
        self.assertIn("SIGNIFICANT", result.columns)
        self.assertTrue(result["SIGNIFICANT"].dtype == bool)
        expected_sig = p < 5e-8
        np.testing.assert_array_equal(result["SIGNIFICANT"], expected_sig)
    
    def test_fill_sig_from_mlog10p(self):
        """Test filling SIGNIFICANT from MLOG10P."""
        mlog10p = np.random.uniform(0, 10, self.n_variants)
        sumstats = self._create_base_sumstats(MLOG10P=mlog10p)
        
        result = fill_data(sumstats, cols=["SIG"], sig_level=5e-8, log=self.log)
        
        self.assertIn("SIGNIFICANT", result.columns)
        expected_sig = mlog10p > np.log10(1/5e-8)
        np.testing.assert_array_equal(result["SIGNIFICANT"], expected_sig)
    
    # ========== Multi-Round Conversions ==========
    
    def test_multi_round_or_to_p(self):
        """OR -> BETA -> Z -> P over several rounds."""
        or_val = np.random.uniform(0.5, 2.0, self.n_variants)
        se = np.random.uniform(0.01, 0.1, self.n_variants)
        result = fill_data(self._create_base_sumstats(OR=or_val, SE=se), cols=["BETA", "Z", "P"], log=self.log)
        z = np.log(or_val) / se
        np.testing.assert_allclose(result["BETA"], np.log(or_val), rtol=1e-12)
        np.testing.assert_allclose(result["Z"], z, rtol=1e-12)
        np.testing.assert_allclose(result["P"], 2 * norm.sf(np.abs(z)), rtol=1e-10)
    
    def test_multi_round_mlog10p_from_beta_se(self):
        """Z, P and MLOG10P from BETA/SE; MLOG10P = -log10(2 * Phi(-|BETA/SE|)) via logsf."""
        beta = np.random.normal(0, 0.1, self.n_variants)
        se = np.random.uniform(0.01, 0.1, self.n_variants)
        result = fill_data(self._create_base_sumstats(BETA=beta, SE=se), cols=["Z", "P", "MLOG10P"], log=self.log)
        z = beta / se
        expected = -(np.log(2) + norm.logsf(np.abs(z))) / np.log(10)
        np.testing.assert_allclose(result["MLOG10P"], expected, rtol=1e-10)
        np.testing.assert_allclose(result["P"], 2 * norm.sf(np.abs(z)), rtol=1e-10)
        self.assertNotIn("P_MANTISSA", result.columns)
        self.assertNotIn("P_EXPONENT", result.columns)
    
    def test_multi_round_p_to_chisq(self):
        """CHISQ from P only."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        result = fill_data(self._create_base_sumstats(P=p), cols=["CHISQ"], log=self.log)
        np.testing.assert_allclose(result["CHISQ"], chi2.isf(p, 1), rtol=1e-9)
    
    # ========== Edge Cases ==========
    
    def test_fill_with_existing_column_no_overwrite(self):
        """Test that existing columns are not overwritten by default."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        original_p = p.copy()
        mlog10p = -np.log10(p)
        sumstats = self._create_base_sumstats(P=p, MLOG10P=mlog10p)
        
        result = fill_data(sumstats, cols=["P"], overwrite=False, log=self.log)
        
        # P should remain unchanged
        np.testing.assert_array_equal(result["P"], original_p)
    
    def test_fill_with_existing_column_overwrite(self):
        """Test that existing columns are overwritten when overwrite=True."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        mlog10p = -np.log10(p)
        # Create P with wrong values
        wrong_p = np.random.uniform(0.5, 1, self.n_variants)
        sumstats = self._create_base_sumstats(P=wrong_p, MLOG10P=mlog10p)
        
        result = fill_data(sumstats, cols=["P"], overwrite=True, log=self.log)
        
        # P should be recalculated from MLOG10P
        np.testing.assert_allclose(result["P"], 10**(-mlog10p), rtol=1e-10)
    
    def test_fill_with_missing_data(self):
        """Test filling with missing data (NaN values)."""
        mlog10p = np.random.uniform(0, 10, self.n_variants)
        mlog10p[0:10] = np.nan  # Add some NaN values
        sumstats = self._create_base_sumstats(MLOG10P=mlog10p)
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        self.assertIn("P", result.columns)
        # Check that NaN values are preserved
        self.assertTrue(np.isnan(result["P"][0:10]).all())
        # Check that non-NaN values are calculated correctly
        valid_mask = ~np.isnan(mlog10p)
        np.testing.assert_allclose(
            result["P"][valid_mask], 
            10**(-mlog10p[valid_mask]), 
            rtol=1e-10
        )
    
    def test_fill_extreme_mlog10p(self):
        """MLOG10P from Z uses the log tail, so |Z| = 40 (P ~ 1e-350, below float64) is finite."""
        z = np.array([40.0, -40.0, 1.0])
        sumstats = pd.DataFrame({"Z": z})
        result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        expected = -(np.log(2) + norm.logsf(np.abs(z))) / np.log(10)
        np.testing.assert_allclose(result["MLOG10P"], expected, rtol=1e-12)
        self.assertGreater(result["MLOG10P"].iloc[0], 300)
        self.assertEqual(list(result.columns), ["Z", "MLOG10P"])  # no P_MANTISSA/P_EXPONENT left
    
    def test_fill_extreme_mlog10p_from_beta_se(self):
        """MLOG10P from BETA/SE goes through Z in a temporary: no Z column is left."""
        beta = np.array([0.4, -0.1])
        se = np.array([0.01, 0.05])
        result = fill_data(pd.DataFrame({"BETA": beta, "SE": se}), cols=["MLOG10P"], log=self.log)
        expected = -(np.log(2) + norm.logsf(np.abs(beta / se))) / np.log(10)
        np.testing.assert_allclose(result["MLOG10P"], expected, rtol=1e-12)
        self.assertEqual(list(result.columns), ["BETA", "SE", "MLOG10P"])
    
    def test_fill_multiple_columns(self):
        """Z, P and CHISQ together from BETA/SE."""
        beta = np.random.normal(0, 0.1, self.n_variants)
        se = np.random.uniform(0.01, 0.1, self.n_variants)
        result = fill_data(self._create_base_sumstats(BETA=beta, SE=se), cols=["Z", "P", "CHISQ"], log=self.log)
        z = beta / se
        np.testing.assert_allclose(result["Z"], z, rtol=1e-12)
        np.testing.assert_allclose(result["P"], 2 * norm.sf(np.abs(z)), rtol=1e-10)
        np.testing.assert_allclose(result["CHISQ"], z ** 2, rtol=1e-10)
    
    def test_fill_with_invalid_column(self):
        """Unsupported column names raise UsageError and leave the input as it was."""
        from gwaslab_agent.common.errors import UsageError

        sumstats = self._create_base_sumstats()
        before = sumstats.copy()
        with self.assertRaisesRegex(UsageError, "INVALID_COL"):
            fill_data(sumstats, cols=["P", "INVALID_COL", "ALSO_INVALID"], log=self.log)
        pd.testing.assert_frame_equal(sumstats, before)
    
    def test_fill_when_column_cannot_be_filled(self):
        """Test behavior when a column cannot be filled due to missing prerequisites."""
        sumstats = self._create_base_sumstats()  # No columns that can be used for conversion
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        # P should not be created
        self.assertNotIn("P", result.columns)
    
    def test_fill_only_sig_variants(self):
        """only_sig with overwrite: only rows with P < sig_level are recomputed from CHISQ."""
        from gwaslab_agent.schema import status

        sumstats = pd.DataFrame({"CHISQ": [40.0, 1.0], "P": [1e-9, 0.5], "STATUS": status.new(2)})
        result = fill_data(sumstats, cols=["P"], overwrite=True, only_sig=True, sig_level=5e-8, log=self.log)
        self.assertAlmostEqual(result["P"].iloc[0] / chi2.sf(40.0, 1), 1.0, places=12)
        self.assertEqual(result["P"].iloc[1], 0.5)  # not significant: kept
        self.assertEqual(status.get(result["STATUS"], "filled").tolist(), ["p", "none"])
        everything = fill_data(sumstats, cols=["P"], overwrite=True, only_sig=False, log=self.log)
        np.testing.assert_allclose(everything["P"], chi2.sf([40.0, 1.0], 1), rtol=1e-12)
        # Check that only significant variants were updated
        # (This is a simplified check - actual implementation may vary)
    
    def test_fill_with_chisq_and_df(self):
        """CHISQ with a DOF column uses each row's DOF as given (1.5 is not truncated); missing DOF gives missing P."""
        sumstats = pd.DataFrame({"CHISQ": [10.0, 10.0, 10.0, 10.0],
                                 "DOF": pd.array([1, 2, None, 3], dtype="Int64")})
        result = fill_data(sumstats, cols=["P", "MLOG10P"], log=self.log)
        expected = chi2.sf(10.0, [1, 2, np.nan, 3])
        np.testing.assert_allclose(result["P"], expected, rtol=1e-12)
        np.testing.assert_allclose(result["MLOG10P"], -np.log10(expected), rtol=1e-12)
        half = fill_data(pd.DataFrame({"CHISQ": [10.0], "DOF": [1.5]}), cols=["P", "MLOG10P"], log=self.log)
        self.assertAlmostEqual(half["P"].iloc[0], 0.0035260957873471705, places=15)  # chi2.sf(10, 1.5)
        self.assertAlmostEqual(half["MLOG10P"].iloc[0], -np.log10(0.0035260957873471705), places=12)
    
    # ========== Round-trip Conversions ==========
    
    def test_round_trip_p_mlog10p(self):
        """Test round-trip conversion: P -> MLOG10P -> P."""
        p = np.random.uniform(1e-10, 1, self.n_variants)
        sumstats = self._create_base_sumstats(P=p)
        
        # First fill MLOG10P
        result1 = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        self.assertIn("MLOG10P", result1.columns)
        
        # Then fill P back (should match original)
        result2 = fill_data(result1, cols=["P"], overwrite=True, log=self.log)
        
        
        np.testing.assert_allclose(result2["P"], p, rtol=1e-10)
    
    def test_round_trip_beta_or(self):
        """Test round-trip conversion: BETA -> OR -> BETA."""
        beta = np.random.normal(0, 0.2, self.n_variants)
        sumstats = self._create_base_sumstats(BETA=beta)
        
        # First fill OR
        result1 = fill_data(sumstats, cols=["OR"], log=self.log)
        self.assertIn("OR", result1.columns)
        
        # Remove BETA and fill it back from OR
        result1 = result1.drop(columns=["BETA"])
        result2 = fill_data(result1, cols=["BETA"], log=self.log)
        np.testing.assert_allclose(result2["BETA"], beta, rtol=1e-10)
    
    def test_round_trip_beta_se_z(self):
        """BETA/SE -> Z -> P -> SE recovers SE (P below 1, so |Z| is invertible)."""
        beta = np.random.normal(0, 0.1, self.n_variants)
        beta[np.abs(beta) < 1e-3] = 0.05
        se = np.random.uniform(0.01, 0.1, self.n_variants)
        sumstats = self._create_base_sumstats(BETA=beta, SE=se)
        result1 = fill_data(sumstats, cols=["Z"], log=self.log)
        np.testing.assert_allclose(result1["Z"], beta / se, rtol=1e-12)
        result2 = fill_data(result1, cols=["P"], log=self.log).drop(columns=["SE"])
        result3 = fill_data(result2, cols=["SE"], log=self.log)
        np.testing.assert_allclose(result3["SE"], se, rtol=1e-6)
    
    # ========== NA Handling Tests ==========
    
    def test_fill_p_from_mlog10p_with_na(self):
        """Test filling P from MLOG10P with NA values."""
        mlog10p = np.array([1.0, 2.0, np.nan, 3.0, np.nan, 5.0])
        self.n_variants = 6
        sumstats = self._create_base_sumstats()
        sumstats["MLOG10P"] = mlog10p
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        self.assertIn("P", result.columns)
        # Check that NA values are preserved
        self.assertTrue(np.isnan(result["P"][2]))
        self.assertTrue(np.isnan(result["P"][4]))
        # Check that non-NA values are calculated correctly
        valid_mask = ~np.isnan(mlog10p)
        np.testing.assert_allclose(
            result["P"][valid_mask], 
            10**(-mlog10p[valid_mask]), 
            rtol=1e-10
        )
    
    def test_fill_z_from_beta_se_with_na(self):
        """Test filling Z from BETA/SE with NA values."""
        beta = np.array([0.1, 0.2, np.nan, 0.3, np.nan])
        se = np.array([0.05, np.nan, 0.1, 0.15, 0.2])
        self.n_variants = 5
        sumstats = self._create_base_sumstats()
        sumstats["BETA"] = beta
        sumstats["SE"] = se
        
        result = fill_data(sumstats, cols=["Z"], log=self.log)
        
        self.assertIn("Z", result.columns)
        # Z should be NA when either BETA or SE is NA
        self.assertTrue(np.isnan(result["Z"][1]))  # SE is NA
        self.assertTrue(np.isnan(result["Z"][2]))  # BETA is NA
        self.assertTrue(np.isnan(result["Z"][4]))  # BETA is NA
        # Valid values should be calculated correctly
        valid_mask = ~(np.isnan(beta) | np.isnan(se))
        np.testing.assert_allclose(
            result["Z"][valid_mask], 
            beta[valid_mask] / se[valid_mask], 
            rtol=1e-10
        )
    
    def test_fill_or_from_beta_with_na(self):
        """Test filling OR from BETA with NA values."""
        beta = np.array([0.1, np.nan, -0.2, np.nan, 0.0])
        self.n_variants = 5
        sumstats = self._create_base_sumstats()
        sumstats["BETA"] = beta
        
        result = fill_data(sumstats, cols=["OR"], log=self.log)
        
        self.assertIn("OR", result.columns)
        # OR should be NA when BETA is NA
        self.assertTrue(np.isnan(result["OR"][1]))
        self.assertTrue(np.isnan(result["OR"][3]))
        # Valid values should be calculated correctly
        valid_mask = ~np.isnan(beta)
        np.testing.assert_allclose(
            result["OR"][valid_mask], 
            np.exp(beta[valid_mask]), 
            rtol=1e-10
        )
        # OR should be 1.0 when BETA is 0.0
        self.assertAlmostEqual(result["OR"][4], 1.0, places=10)
    
    def test_fill_beta_from_or_with_na(self):
        """Test filling BETA from OR with NA values."""
        or_val = np.array([1.1, np.nan, 0.9, np.nan, 1.0])
        self.n_variants = 5
        sumstats = self._create_base_sumstats()
        sumstats["OR"] = or_val
        
        result = fill_data(sumstats, cols=["BETA"], log=self.log)
        
        self.assertIn("BETA", result.columns)
        # BETA should be NA when OR is NA
        self.assertTrue(np.isnan(result["BETA"][1]))
        self.assertTrue(np.isnan(result["BETA"][3]))
        # Valid values should be calculated correctly
        valid_mask = ~np.isnan(or_val)
        np.testing.assert_allclose(
            result["BETA"][valid_mask], 
            np.log(or_val[valid_mask]), 
            rtol=1e-10
        )
        # BETA should be 0.0 when OR is 1.0
        self.assertAlmostEqual(result["BETA"][4], 0.0, places=10)
    
    def test_fill_chisq_from_z_with_na(self):
        """Test filling CHISQ from Z with NA values."""
        z = np.array([1.0, np.nan, -2.0, np.nan, 0.0])
        self.n_variants = 5
        sumstats = self._create_base_sumstats()
        sumstats["Z"] = z
        
        result = fill_data(sumstats, cols=["CHISQ"], log=self.log)
        
        self.assertIn("CHISQ", result.columns)
        # CHISQ should be NA when Z is NA
        self.assertTrue(np.isnan(result["CHISQ"][1]))
        self.assertTrue(np.isnan(result["CHISQ"][3]))
        # Valid values should be calculated correctly
        valid_mask = ~np.isnan(z)
        np.testing.assert_allclose(
            result["CHISQ"][valid_mask], 
            z[valid_mask]**2, 
            rtol=1e-10
        )
        # CHISQ should be 0.0 when Z is 0.0
        self.assertAlmostEqual(result["CHISQ"][4], 0.0, places=10)
    
    def test_fill_maf_from_eaf_with_na(self):
        """Test filling MAF from EAF with NA values."""
        eaf = np.array([0.1, 0.9, np.nan, 0.5, np.nan, 0.0, 1.0])
        self.n_variants = 7
        sumstats = self._create_base_sumstats()
        sumstats["EAF"] = eaf
        
        result = fill_data(sumstats, cols=["MAF"], log=self.log)
        
        self.assertIn("MAF", result.columns)
        # MAF should be NA when EAF is NA
        self.assertTrue(np.isnan(result["MAF"][2]))
        self.assertTrue(np.isnan(result["MAF"][4]))
        # Valid values should be min(EAF, 1-EAF)
        expected_maf = np.minimum(eaf, 1 - eaf)
        valid_mask = ~np.isnan(eaf)
        np.testing.assert_allclose(
            result["MAF"][valid_mask], 
            expected_maf[valid_mask], 
            rtol=1e-10
        )
        # Edge cases: EAF=0 -> MAF=0, EAF=1 -> MAF=0
        self.assertAlmostEqual(result["MAF"][5], 0.0, places=10)
        self.assertAlmostEqual(result["MAF"][6], 0.0, places=10)
    
    # ========== Zero Value Tests ==========
    
    def test_fill_z_from_beta_se_with_zero_se(self):
        """Filling Z from BETA/SE: a zero SE gives a missing Z, not an infinite one."""
        beta = np.array([0.1, 0.2, 0.3])
        se = np.array([0.05, 0.0, 0.1])  # One zero SE
        self.n_variants = 3
        sumstats = self._create_base_sumstats()
        sumstats["BETA"] = beta
        sumstats["SE"] = se
        
        result = fill_data(sumstats, cols=["Z"], log=self.log)
        
        self.assertIn("Z", result.columns)
        self.assertTrue(np.isnan(result["Z"][1]))
        # Other values should be calculated correctly
        self.assertAlmostEqual(result["Z"][0], beta[0] / se[0], places=10)
        self.assertAlmostEqual(result["Z"][2], beta[2] / se[2], places=10)
    
    def test_fill_or_from_beta_with_zero_beta(self):
        """Test filling OR from BETA when BETA is zero."""
        beta = np.array([0.0, 0.1, -0.1])
        self.n_variants = 3
        sumstats = self._create_base_sumstats()
        sumstats["BETA"] = beta
        
        result = fill_data(sumstats, cols=["OR"], log=self.log)
        
        self.assertIn("OR", result.columns)
        # OR should be 1.0 when BETA is 0.0
        self.assertAlmostEqual(result["OR"][0], 1.0, places=10)
        # Other values should be calculated correctly
        np.testing.assert_allclose(result["OR"][1:], np.exp(beta[1:]), rtol=1e-10)
    
    def test_fill_beta_from_or_with_one_or(self):
        """Test filling BETA from OR when OR is 1.0 (log(1) = 0)."""
        or_val = np.array([1.0, 1.1, 0.9])
        self.n_variants = 3
        sumstats = self._create_base_sumstats()
        sumstats["OR"] = or_val
        
        result = fill_data(sumstats, cols=["BETA"], log=self.log)
        
        self.assertIn("BETA", result.columns)
        # BETA should be 0.0 when OR is 1.0
        self.assertAlmostEqual(result["BETA"][0], 0.0, places=10)
        # Other values should be calculated correctly
        np.testing.assert_allclose(result["BETA"][1:], np.log(or_val[1:]), rtol=1e-10)
    
    def test_fill_chisq_from_z_with_zero_z(self):
        """Test filling CHISQ from Z when Z is zero."""
        z = np.array([0.0, 1.0, -1.0])
        self.n_variants = 3
        sumstats = self._create_base_sumstats()
        sumstats["Z"] = z
        
        result = fill_data(sumstats, cols=["CHISQ"], log=self.log)
        
        self.assertIn("CHISQ", result.columns)
        # CHISQ should be 0.0 when Z is 0.0
        self.assertAlmostEqual(result["CHISQ"][0], 0.0, places=10)
        # Other values should be calculated correctly
        np.testing.assert_allclose(result["CHISQ"][1:], z[1:]**2, rtol=1e-10)
    
    def test_fill_mlog10p_from_p_with_zero_p(self):
        """Test filling MLOG10P from P when P is zero (log10(0) = -inf)."""
        p = np.array([0.0, 1e-10, 0.5])
        self.n_variants = 3
        sumstats = self._create_base_sumstats()
        sumstats["P"] = p
        
        # Suppress floating point warnings for this test
        with np.errstate(divide='ignore', invalid='ignore'):
            result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        
        self.assertIn("MLOG10P", result.columns)
        # MLOG10P should be inf when P is 0.0
        self.assertTrue(np.isinf(result["MLOG10P"][0]) or result["MLOG10P"][0] > 1e10)
        # Other values should be calculated correctly
        np.testing.assert_allclose(
            result["MLOG10P"][1:], 
            -np.log10(p[1:]), 
            rtol=1e-10
        )
    
    def test_fill_p_from_mlog10p_with_inf_mlog10p(self):
        """Test filling P from MLOG10P when MLOG10P is inf (P=0)."""
        mlog10p = np.array([np.inf, 10.0, 5.0])
        self.n_variants = 3
        sumstats = self._create_base_sumstats()
        sumstats["MLOG10P"] = mlog10p
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        self.assertIn("P", result.columns)
        # P should be 0.0 when MLOG10P is inf
        self.assertAlmostEqual(result["P"][0], 0.0, places=10)
        # Other values should be calculated correctly
        valid_mask = np.isfinite(mlog10p)
        np.testing.assert_allclose(
            result["P"][valid_mask], 
            10**(-mlog10p[valid_mask]), 
            rtol=1e-10
        )
    
    def test_fill_se_from_beta_p_with_zero_p(self):
        """P = 0 gives missing SE; other rows SE = |BETA| / Phi^-1(1 - P/2)."""
        beta = np.array([0.1, 0.2, 0.3])
        p = np.array([0.0, 1e-10, 0.5])
        result = fill_data(pd.DataFrame({"BETA": beta, "P": p}), cols=["SE"], log=self.log)
        self.assertTrue(np.isnan(result["SE"].iloc[0]))
        np.testing.assert_allclose(result["SE"].iloc[1:], beta[1:] / norm.isf(p[1:] / 2), rtol=1e-10)
    
    # ========== Floating Point Accuracy Tests ==========
    
    def test_fill_p_from_mlog10p_accuracy(self):
        """Test floating point accuracy when filling P from MLOG10P."""
        # Test with various precision levels
        test_cases = [
            (0.0, 1.0),           # MLOG10P=0 -> P=1
            (1.0, 0.1),           # MLOG10P=1 -> P=0.1
            (2.0, 0.01),          # MLOG10P=2 -> P=0.01
            (5.0, 1e-5),          # MLOG10P=5 -> P=1e-5
            (8.0, 1e-8),          # MLOG10P=8 -> P=1e-8
            (10.0, 1e-10),       # MLOG10P=10 -> P=1e-10
            (50.0, 1e-50),       # MLOG10P=50 -> P=1e-50
            (100.0, 1e-100),     # MLOG10P=100 -> P=1e-100
            (200.0, 1e-200),     # MLOG10P=200 -> P=1e-200
            (300.0, 1e-300),     # MLOG10P=300 -> P=1e-300 (extreme)
            (308.0, 1e-308),     # MLOG10P=308 -> P=1e-308 (float64 limit)
        ]
        
        self.n_variants = 1
        for mlog10p_val, expected_p in test_cases:
            sumstats = self._create_base_sumstats()
            sumstats["MLOG10P"] = [mlog10p_val]
            
            result = fill_data(sumstats, cols=["P"], log=self.log)
            
            if mlog10p_val <= 308:  # Within float64 range
                # Use relaxed tolerance for extreme values
                rtol = 1e-5 if mlog10p_val > 200 else 1e-10
                np.testing.assert_allclose(
                    result["P"].iloc[0], 
                    expected_p, 
                    rtol=rtol,
                    atol=1e-320 if mlog10p_val > 200 else 0,
                    err_msg=f"Failed for MLOG10P={mlog10p_val}"
                )
    
    def test_fill_mlog10p_from_p_accuracy(self):
        """Test floating point accuracy when filling MLOG10P from P."""
        # Test with various precision levels
        test_cases = [
            (1.0, 0.0),           # P=1 -> MLOG10P=0
            (0.1, 1.0),           # P=0.1 -> MLOG10P=1
            (0.01, 2.0),          # P=0.01 -> MLOG10P=2
            (1e-5, 5.0),          # P=1e-5 -> MLOG10P=5
            (1e-8, 8.0),          # P=1e-8 -> MLOG10P=8
            (1e-10, 10.0),       # P=1e-10 -> MLOG10P=10
            (1e-50, 50.0),       # P=1e-50 -> MLOG10P=50
            (1e-100, 100.0),     # P=1e-100 -> MLOG10P=100
            (1e-200, 200.0),     # P=1e-200 -> MLOG10P=200
            (1e-300, 300.0),     # P=1e-300 -> MLOG10P=300 (extreme)
            (1e-308, 308.0),     # P=1e-308 -> MLOG10P=308 (float64 limit)
        ]
        
        self.n_variants = 1
        for p_val, expected_mlog10p in test_cases:
            sumstats = self._create_base_sumstats()
            sumstats["P"] = [p_val]
            
            result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
            
            if p_val > 0:  # Avoid log(0)
                np.testing.assert_allclose(
                    result["MLOG10P"].iloc[0], 
                    expected_mlog10p, 
                    rtol=1e-10,
                    err_msg=f"Failed for P={p_val}"
                )
    
    def test_fill_z_from_beta_se_accuracy(self):
        """Test floating point accuracy when filling Z from BETA/SE."""
        # Test with various ratios
        test_cases = [
            (0.0, 0.1, 0.0),     # BETA=0 -> Z=0
            (0.1, 0.1, 1.0),     # BETA=SE -> Z=1
            (0.2, 0.1, 2.0),     # BETA=2*SE -> Z=2
            (-0.1, 0.1, -1.0),   # Negative BETA
            (1e-6, 1e-6, 1.0),   # Very small values
            (1e6, 1e6, 1.0),     # Very large values
        ]
        
        self.n_variants = 1
        for beta_val, se_val, expected_z in test_cases:
            sumstats = self._create_base_sumstats()
            sumstats["BETA"] = [beta_val]
            sumstats["SE"] = [se_val]
            
            result = fill_data(sumstats, cols=["Z"], log=self.log)
            
            np.testing.assert_allclose(
                result["Z"].iloc[0], 
                expected_z, 
                rtol=1e-10,
                err_msg=f"Failed for BETA={beta_val}, SE={se_val}"
            )
    
    def test_fill_or_from_beta_accuracy(self):
        """Test floating point accuracy when filling OR from BETA."""
        # Test with various BETA values
        test_cases = [
            (0.0, 1.0),           # BETA=0 -> OR=1
            (np.log(2.0), 2.0),    # BETA=ln(2) -> OR=2 (use np.log for precision)
            (-np.log(2.0), 0.5),   # BETA=-ln(2) -> OR=0.5 (use np.log for precision)
            (0.1, np.exp(0.1)),   # Small positive
            (-0.1, np.exp(-0.1)), # Small negative
        ]
        
        self.n_variants = 1
        for beta_val, expected_or in test_cases:
            sumstats = self._create_base_sumstats()
            sumstats["BETA"] = [beta_val]
            
            result = fill_data(sumstats, cols=["OR"], log=self.log)
            
            self.assertIn("OR", result.columns)
            np.testing.assert_allclose(
                result["OR"].iloc[0], 
                expected_or, 
                rtol=1e-9,  # Slightly relaxed tolerance for floating point precision
                err_msg=f"Failed for BETA={beta_val}"
            )
    
    def test_fill_beta_from_or_accuracy(self):
        """Test floating point accuracy when filling BETA from OR."""
        # Test with various OR values
        test_cases = [
            (1.0, 0.0),           # OR=1 -> BETA=0
            (2.0, np.log(2.0)),   # OR=2 -> BETA=ln(2)
            (0.5, np.log(0.5)),  # OR=0.5 -> BETA=ln(0.5)
            (1.1, np.log(1.1)),  # Small positive
            (0.9, np.log(0.9)),  # Small negative
        ]
        
        self.n_variants = 1
        for or_val, expected_beta in test_cases:
            sumstats = self._create_base_sumstats()
            sumstats["OR"] = [or_val]
            
            result = fill_data(sumstats, cols=["BETA"], log=self.log)
            
            np.testing.assert_allclose(
                result["BETA"].iloc[0], 
                expected_beta, 
                rtol=1e-10,
                err_msg=f"Failed for OR={or_val}"
            )
    
    def test_fill_chisq_from_z_accuracy(self):
        """Test floating point accuracy when filling CHISQ from Z."""
        # Test with various Z values
        test_cases = [
            (0.0, 0.0),           # Z=0 -> CHISQ=0
            (1.0, 1.0),           # Z=1 -> CHISQ=1
            (-1.0, 1.0),          # Z=-1 -> CHISQ=1
            (2.0, 4.0),           # Z=2 -> CHISQ=4
            (-2.0, 4.0),          # Z=-2 -> CHISQ=4
        ]
        
        self.n_variants = 1
        for z_val, expected_chisq in test_cases:
            sumstats = self._create_base_sumstats()
            sumstats["Z"] = [z_val]
            
            result = fill_data(sumstats, cols=["CHISQ"], log=self.log)
            
            np.testing.assert_allclose(
                result["CHISQ"].iloc[0], 
                expected_chisq, 
                rtol=1e-10,
                err_msg=f"Failed for Z={z_val}"
            )
    
    def test_round_trip_accuracy_p_mlog10p(self):
        """Test round-trip accuracy: P -> MLOG10P -> P."""
        # Test with various P values
        test_p = np.array([1.0, 0.1, 0.01, 1e-5, 1e-8, 1e-10, 1e-15])
        self.n_variants = len(test_p)
        sumstats = self._create_base_sumstats()
        sumstats["P"] = test_p
        
        # Round trip: P -> MLOG10P -> P
        result1 = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        result2 = fill_data(result1, cols=["P"], overwrite=True, log=self.log)
        
        # Check accuracy (allowing for floating point errors)
        np.testing.assert_allclose(result2["P"], test_p, rtol=1e-10, atol=1e-15)
    
    def test_round_trip_accuracy_beta_or(self):
        """Test round-trip accuracy: BETA -> OR -> BETA."""
        # Test with various BETA values
        test_beta = np.array([0.0, 0.1, -0.1, 0.5, -0.5, 1.0, -1.0])
        self.n_variants = len(test_beta)
        sumstats = self._create_base_sumstats()
        sumstats["BETA"] = test_beta
        
        # Round trip: BETA -> OR -> BETA
        result1 = fill_data(sumstats, cols=["OR"], log=self.log)
        result1 = result1.drop(columns=["BETA"])
        result2 = fill_data(result1, cols=["BETA"], log=self.log)
        
        # Check accuracy
        np.testing.assert_allclose(result2["BETA"], test_beta, rtol=1e-10)
    
    # ========== Extreme Value Tests ==========
    
    def test_extreme_p_values_from_mlog10p(self):
        """Test filling P from MLOG10P with extreme values near float64 limits."""
        # Test with extremely small P values
        extreme_cases = [
            (100.0, 1e-100),      # MLOG10P=100 -> P=1e-100
            (150.0, 1e-150),      # MLOG10P=150 -> P=1e-150
            (200.0, 1e-200),      # MLOG10P=200 -> P=1e-200
            (250.0, 1e-250),      # MLOG10P=250 -> P=1e-250
            (300.0, 1e-300),      # MLOG10P=300 -> P=1e-300 (near float64 limit)
            (308.0, 1e-308),      # MLOG10P=308 -> P=1e-308 (float64 minimum)
        ]
        
        self.n_variants = 1
        for mlog10p_val, expected_p in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["MLOG10P"] = [mlog10p_val]
            
            result = fill_data(sumstats, cols=["P"], log=self.log)
            
            self.assertIn("P", result.columns)
            # For extreme values, check that result is very small and positive (or 0 if underflow)
            if mlog10p_val <= 308:
                p_val = result["P"].iloc[0]
                # P should be >= 0 (may be 0 due to underflow for very large MLOG10P)
                self.assertTrue(p_val >= 0)
                if p_val > 0:
                    # If not zero, should be extremely small
                    # For MLOG10P=100, P=1e-100 exactly, so check based on MLOG10P value
                    if mlog10p_val <= 100:
                        # For smaller MLOG10P, P can be exactly 1e-100 or larger
                        self.assertTrue(p_val <= 1e-100)
                    else:
                        # For larger MLOG10P, P should be smaller than 1e-100
                        self.assertTrue(p_val < 1e-100)
                    # Check relative accuracy (may need relaxed tolerance for extreme values)
                    np.testing.assert_allclose(
                        p_val, 
                        expected_p, 
                        rtol=1e-5,  # Relaxed tolerance for extreme values
                        atol=1e-320,
                        err_msg=f"Failed for extreme MLOG10P={mlog10p_val}"
                    )
                else:
                    # If zero due to underflow, that's acceptable for extreme values
                    self.assertTrue(mlog10p_val >= 300, 
                                  f"P=0 for MLOG10P={mlog10p_val} (may be underflow)")
    
    def test_extreme_mlog10p_values_from_p(self):
        """Test filling MLOG10P from P with extreme values near float64 limits."""
        # Test with extremely small P values
        extreme_cases = [
            (1e-100, 100.0),      # P=1e-100 -> MLOG10P=100
            (1e-150, 150.0),      # P=1e-150 -> MLOG10P=150
            (1e-200, 200.0),      # P=1e-200 -> MLOG10P=200
            (1e-250, 250.0),      # P=1e-250 -> MLOG10P=250
            (1e-300, 300.0),      # P=1e-300 -> MLOG10P=300
            (1e-308, 308.0),      # P=1e-308 -> MLOG10P=308 (float64 minimum)
        ]
        
        self.n_variants = 1
        for p_val, expected_mlog10p in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["P"] = [p_val]
            
            result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
            
            self.assertIn("MLOG10P", result.columns)
            # Check that MLOG10P is calculated correctly for extreme values
            np.testing.assert_allclose(
                result["MLOG10P"].iloc[0], 
                expected_mlog10p, 
                rtol=1e-10,
                err_msg=f"Failed for extreme P={p_val}"
            )
    
    def test_extreme_z_scores(self):
        """P from large Z equals 2 * Phi(-|Z|) in float64 (0 once it underflows)."""
        extreme_z = np.array([0.0, 1.0, 5.0, 10.0, 20.0, 30.0, 50.0])
        result = fill_data(pd.DataFrame({"Z": extreme_z}), cols=["P"], log=self.log)
        np.testing.assert_allclose(result["P"], 2 * norm.sf(extreme_z), rtol=1e-12, atol=0)
    
    def test_extreme_z_scores_to_mlog10p(self):
        """MLOG10P from Z = -(log 2 + log Phi(-|Z|)) / log 10, finite beyond float64 P."""
        extreme_z = np.array([10.0, 20.0, 30.0, 40.0, 50.0])
        result = fill_data(pd.DataFrame({"Z": extreme_z}), cols=["MLOG10P"], log=self.log)
        expected = -(np.log(2) + norm.logsf(extreme_z)) / np.log(10)
        np.testing.assert_allclose(result["MLOG10P"], expected, rtol=1e-12)
        self.assertGreater(result["MLOG10P"].iloc[4], 500)
    
    def test_extreme_beta_se_ratios(self):
        """Test filling Z from extreme BETA/SE ratios."""
        # Test with very small and very large ratios
        extreme_cases = [
            (1e-10, 1e-10, 1.0),      # Very small values
            (1e-6, 1e-6, 1.0),        # Small values
            (1e10, 1e10, 1.0),       # Very large values
            (1e-10, 1e-12, 100.0),   # Very small BETA, tiny SE -> large Z
            (1e10, 1e8, 100.0),      # Very large BETA, large SE -> large Z
            (-1e10, 1e8, -100.0),    # Very large negative BETA
        ]
        
        self.n_variants = 1
        for beta_val, se_val, expected_z in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["BETA"] = [beta_val]
            sumstats["SE"] = [se_val]
            
            result = fill_data(sumstats, cols=["Z"], log=self.log)
            
            self.assertIn("Z", result.columns)
            # Check that Z is calculated correctly (may need relaxed tolerance for extreme values)
            np.testing.assert_allclose(
                result["Z"].iloc[0], 
                expected_z, 
                rtol=1e-5,  # Relaxed tolerance for extreme values
                err_msg=f"Failed for extreme BETA={beta_val}, SE={se_val}"
            )
    
    def test_extreme_or_values(self):
        """Test filling BETA from extreme OR values."""
        # Test with very small and very large OR values
        extreme_cases = [
            (1e-10, np.log(1e-10)),      # Very small OR
            (1e-5, np.log(1e-5)),        # Small OR
            (1e5, np.log(1e5)),          # Very large OR
            (1e10, np.log(1e10)),        # Extremely large OR
            (1.0, 0.0),                   # OR=1 -> BETA=0
        ]
        
        self.n_variants = 1
        for or_val, expected_beta in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["OR"] = [or_val]
            
            result = fill_data(sumstats, cols=["BETA"], log=self.log)
            
            self.assertIn("BETA", result.columns)
            np.testing.assert_allclose(
                result["BETA"].iloc[0], 
                expected_beta, 
                rtol=1e-10,
                err_msg=f"Failed for extreme OR={or_val}"
            )
    
    def test_extreme_beta_values(self):
        """Test filling OR from extreme BETA values."""
        # Test with very small and very large BETA values
        extreme_cases = [
            (-10.0, np.exp(-10.0)),      # Very negative BETA -> very small OR
            (-5.0, np.exp(-5.0)),        # Negative BETA
            (0.0, 1.0),                   # BETA=0 -> OR=1
            (5.0, np.exp(5.0)),          # Large positive BETA
            (10.0, np.exp(10.0)),        # Very large positive BETA
        ]
        
        self.n_variants = 1
        for beta_val, expected_or in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["BETA"] = [beta_val]
            
            result = fill_data(sumstats, cols=["OR"], log=self.log)
            
            self.assertIn("OR", result.columns)
            np.testing.assert_allclose(
                result["OR"].iloc[0], 
                expected_or, 
                rtol=1e-10,
                err_msg=f"Failed for extreme BETA={beta_val}"
            )
    
    def test_extreme_chisq_values(self):
        """P from large CHISQ equals the chi-square(1) upper tail (0 once it underflows)."""
        extreme_chisq = np.array([1.0, 10.0, 100.0, 1000.0, 10000.0])
        result = fill_data(pd.DataFrame({"CHISQ": extreme_chisq}), cols=["P"], log=self.log)
        np.testing.assert_allclose(result["P"], chi2.sf(extreme_chisq, 1), rtol=1e-12, atol=0)
    
    def test_extreme_round_trip_p_mlog10p(self):
        """Test round-trip accuracy with extreme P values."""
        # Test with extremely small P values
        extreme_p = np.array([1.0, 1e-10, 1e-50, 1e-100, 1e-200, 1e-300])
        self.n_variants = len(extreme_p)
        sumstats = self._create_base_sumstats()
        sumstats["P"] = extreme_p
        
        # Round trip: P -> MLOG10P -> P
        result1 = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        result2 = fill_data(result1, cols=["P"], overwrite=True, log=self.log)
        
        # Check accuracy (allowing for floating point errors with extreme values)
        # For very small P values, relative tolerance may need to be relaxed
        valid_mask = extreme_p > 0
        np.testing.assert_allclose(
            result2["P"][valid_mask], 
            extreme_p[valid_mask], 
            rtol=1e-5,  # Relaxed tolerance for extreme values
            atol=1e-320,
            err_msg="Round-trip failed for extreme P values"
        )
    
    def test_extreme_na_handling(self):
        """Test NA handling with extreme values mixed in."""
        # Mix extreme values with NA values
        mlog10p = np.array([300.0, np.nan, 10.0, np.nan, 0.0, 200.0])
        self.n_variants = 6
        sumstats = self._create_base_sumstats()
        sumstats["MLOG10P"] = mlog10p
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        self.assertIn("P", result.columns)
        # Check that NA values are preserved
        self.assertTrue(np.isnan(result["P"][1]))
        self.assertTrue(np.isnan(result["P"][3]))
        # Check that extreme values are handled correctly
        valid_mask = ~np.isnan(mlog10p)
        # For extreme values, check that P is very small
        extreme_mask = valid_mask & (mlog10p > 100)
        if extreme_mask.sum() > 0:
            self.assertTrue((result["P"][extreme_mask] < 1e-100).all())
    
    # ========== Beyond Float64 Limits Tests ==========
    
    def test_mlog10p_beyond_float64_limit(self):
        """Test filling P from MLOG10P values that exceed float64 limits (>308)."""
        # MLOG10P values beyond float64 limit (P would be < 1e-308)
        beyond_limit_cases = [
            (309.0,),   # Just beyond limit
            (350.0,),   # Well beyond limit
            (400.0,),   # Far beyond limit
            (500.0,),   # Very far beyond limit
            (1000.0,),  # Extremely beyond limit
        ]
        
        self.n_variants = 1
        for mlog10p_val, in beyond_limit_cases:
            sumstats = self._create_base_sumstats()
            sumstats["MLOG10P"] = [mlog10p_val]
            
            result = fill_data(sumstats, cols=["P"], log=self.log)
            
            self.assertIn("P", result.columns)
            # P should be 0.0 or very close to 0 (underflow)
            # The result should not crash and should handle gracefully
            self.assertTrue(result["P"].iloc[0] >= 0.0)
            self.assertTrue(result["P"].iloc[0] <= 1e-300)  # Should be extremely small or 0
    
    def test_p_beyond_float64_limit(self):
        """Test filling MLOG10P from P values that are below float64 minimum (< 1e-308)."""
        # P values below float64 minimum (these will underflow to 0 or be treated as 0)
        # Note: Values < 1e-308 may not be representable in float64
        beyond_limit_cases = [
            (0.0,),      # Zero P
            (1e-309,),   # Just below limit (may underflow)
            (1e-320,),   # Well below limit (will underflow)
            (1e-400,),   # Far below limit (will underflow)
        ]
        
        self.n_variants = 1
        for p_val, in beyond_limit_cases:
            sumstats = self._create_base_sumstats()
            # For values that can't be represented, use the smallest representable value
            if p_val > 0 and p_val < 1e-308:
                # Use smallest representable value
                sumstats["P"] = [np.nextafter(0.0, 1.0)]  # Smallest positive float64
            else:
                sumstats["P"] = [p_val]
            
            # Suppress floating point warnings for this test
            with np.errstate(divide='ignore', invalid='ignore'):
                result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
            
            self.assertIn("MLOG10P", result.columns)
            # MLOG10P should be very large or inf for very small P
            if p_val == 0.0:
                self.assertTrue(np.isinf(result["MLOG10P"].iloc[0]) or result["MLOG10P"].iloc[0] > 300)
            else:
                # Should handle gracefully without crashing
                self.assertTrue(np.isfinite(result["MLOG10P"].iloc[0]) or np.isinf(result["MLOG10P"].iloc[0]))
    
    def test_extreme_z_beyond_float64_limit(self):
        """Test filling P from Z scores that would produce P values beyond float64 limits."""
        # Very large Z scores that would produce P < 1e-308
        # Z > ~37.5 gives P < 1e-308
        extreme_z = np.array([37.0, 38.0, 40.0, 50.0, 60.0, 100.0])
        self.n_variants = len(extreme_z)
        sumstats = self._create_base_sumstats()
        sumstats["Z"] = extreme_z
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        self.assertIn("P", result.columns)
        # P should be 0.0 or extremely small (underflow)
        # The code should handle this gracefully without crashing
        self.assertTrue((result["P"] >= 0.0).all())
        # For Z > 37, P should be 0 or extremely small
        large_z_mask = np.abs(extreme_z) > 37
        if large_z_mask.sum() > 0:
            self.assertTrue((result["P"][large_z_mask] <= 1e-300).all() or 
                          (result["P"][large_z_mask] == 0.0).all())
    
    def test_extreme_z_to_mlog10p_beyond_limit(self):
        """Test filling MLOG10P from extreme Z scores using extreme methods."""
        # Very large Z scores that would produce MLOG10P > 308
        # Z > ~37.5 gives MLOG10P > 308
        extreme_z = np.array([38.0, 40.0, 50.0, 60.0, 100.0])
        self.n_variants = len(extreme_z)
        sumstats = self._create_base_sumstats()
        sumstats["Z"] = extreme_z
        
        # Fill MLOG10P from Z (should use extreme methods)
        result = fill_data(sumstats, cols=["MLOG10P"], log=self.log)
        
        self.assertIn("MLOG10P", result.columns)
        # MLOG10P should be very large (> 308) for these Z scores
        # Extreme methods should handle this correctly
        self.assertTrue((result["MLOG10P"] > 300).all())
        # For Z=38, MLOG10P should be around 315
        # For Z=100, MLOG10P should be around 2171
        self.assertTrue(result["MLOG10P"][0] > 310)  # Z=38
        self.assertTrue(result["MLOG10P"][4] > 2000)  # Z=100
    
    def test_extreme_chisq_beyond_float64_limit(self):
        """Test filling P from CHISQ values that would produce P beyond float64 limits."""
        # Very large CHISQ values that would produce P < 1e-308
        # CHISQ > ~1400 gives P < 1e-308 for df=1
        extreme_chisq = np.array([1000.0, 1500.0, 2000.0, 5000.0, 10000.0, 50000.0])
        self.n_variants = len(extreme_chisq)
        sumstats = self._create_base_sumstats()
        sumstats["CHISQ"] = extreme_chisq
        
        result = fill_data(sumstats, cols=["P"], log=self.log)
        
        self.assertIn("P", result.columns)
        # P should be 0.0 or extremely small (underflow)
        self.assertTrue((result["P"] >= 0.0).all())
        # For very large CHISQ, P should be 0 or extremely small
        large_chisq_mask = extreme_chisq > 1400
        if large_chisq_mask.sum() > 0:
            self.assertTrue((result["P"][large_chisq_mask] <= 1e-300).all() or 
                          (result["P"][large_chisq_mask] == 0.0).all())
    
    def test_round_trip_beyond_float64_limit(self):
        """Test round-trip with values that exceed float64 limits."""
        # Test with MLOG10P values beyond 308
        extreme_mlog10p = np.array([309.0, 350.0, 400.0, 500.0])
        self.n_variants = len(extreme_mlog10p)
        sumstats = self._create_base_sumstats()
        sumstats["MLOG10P"] = extreme_mlog10p
        
        # Round trip: MLOG10P -> P -> MLOG10P
        # Note: P will underflow to 0, so round-trip may not be perfect
        result1 = fill_data(sumstats, cols=["P"], log=self.log)
        
        # Suppress floating point warnings for MLOG10P calculation from P=0
        with np.errstate(divide='ignore', invalid='ignore'):
            result2 = fill_data(result1, cols=["MLOG10P"], overwrite=True, log=self.log)
        
        self.assertIn("MLOG10P", result2.columns)
        # For P=0, MLOG10P should be inf
        # The code should handle this gracefully
        zero_p_mask = result1["P"] == 0.0
        if zero_p_mask.sum() > 0:
            # MLOG10P should be inf or very large for P=0
            self.assertTrue(
                (np.isinf(result2["MLOG10P"][zero_p_mask])).all() or
                (result2["MLOG10P"][zero_p_mask] > 300).all()
            )
    
    def test_extreme_beta_se_beyond_limit(self):
        """Test filling Z from extreme BETA/SE ratios that exceed float64 limits."""
        # Extreme ratios that could cause overflow
        extreme_cases = [
            (1e100, 1e-100, 1e200),    # Extremely large ratio
            (-1e100, 1e-100, -1e200),  # Extremely large negative ratio
            (1e200, 1e200, 1.0),       # Very large values, ratio=1
        ]
        
        self.n_variants = 1
        for beta_val, se_val, expected_z in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["BETA"] = [beta_val]
            sumstats["SE"] = [se_val]
            
            result = fill_data(sumstats, cols=["Z"], log=self.log)
            
            self.assertIn("Z", result.columns)
            # Z should be calculated or be inf/very large
            # The code should handle this without crashing
            z_val = result["Z"].iloc[0]
            if np.isfinite(z_val):
                # If finite, should be approximately correct
                np.testing.assert_allclose(
                    z_val, 
                    expected_z, 
                    rtol=1e-5,
                    err_msg=f"Failed for extreme BETA={beta_val}, SE={se_val}"
                )
            else:
                # If inf, that's acceptable for extreme values
                self.assertTrue(np.isinf(z_val) or np.abs(z_val) > 1e100)
    
    def test_extreme_or_beyond_limit(self):
        """Test filling BETA from extreme OR values that exceed float64 limits."""
        # Extreme OR values
        extreme_cases = [
            (1e100,),   # Extremely large OR
            (1e-100,),  # Extremely small OR
            (np.inf,),  # Infinite OR
        ]
        
        self.n_variants = 1
        for or_val, in extreme_cases:
            if np.isinf(or_val):
                # Skip infinite values as they can't be in a DataFrame easily
                continue
                
            sumstats = self._create_base_sumstats()
            sumstats["OR"] = [or_val]
            
            result = fill_data(sumstats, cols=["BETA"], log=self.log)
            
            self.assertIn("BETA", result.columns)
            # BETA should be calculated or be inf/very large
            beta_val = result["BETA"].iloc[0]
            if np.isfinite(beta_val):
                # If finite, should be approximately log(OR)
                expected_beta = np.log(or_val)
                np.testing.assert_allclose(
                    beta_val, 
                    expected_beta, 
                    rtol=1e-5,
                    err_msg=f"Failed for extreme OR={or_val}"
                )
            else:
                # If inf, that's acceptable for extreme values
                self.assertTrue(np.isinf(beta_val))
    
    def test_extreme_beta_beyond_limit(self):
        """Test filling OR from extreme BETA values that exceed float64 limits."""
        # Extreme BETA values
        extreme_cases = [
            (100.0,),   # Very large BETA -> OR = exp(100) ~ 2.7e43
            (200.0,),   # Extremely large BETA -> OR = exp(200) ~ 7.2e86
            (-100.0,),  # Very negative BETA -> OR = exp(-100) ~ 3.7e-44
            (-200.0,),  # Extremely negative BETA -> OR = exp(-200) ~ 1.4e-87
        ]
        
        self.n_variants = 1
        for beta_val, in extreme_cases:
            sumstats = self._create_base_sumstats()
            sumstats["BETA"] = [beta_val]
            
            result = fill_data(sumstats, cols=["OR"], log=self.log)
            
            self.assertIn("OR", result.columns)
            # OR should be calculated or be inf/very large
            or_val = result["OR"].iloc[0]
            if np.isfinite(or_val):
                # If finite, should be approximately exp(BETA)
                expected_or = np.exp(beta_val)
                # For very large BETA, exp(BETA) may overflow, so check if it's reasonable
                if np.isfinite(expected_or):
                    np.testing.assert_allclose(
                        or_val, 
                        expected_or, 
                        rtol=1e-5,
                        err_msg=f"Failed for extreme BETA={beta_val}"
                    )
                else:
                    # If expected is inf, result should also be inf or very large
                    self.assertTrue(np.isinf(or_val) or or_val > 1e100)
            else:
                # If inf, that's acceptable for extreme values
                self.assertTrue(np.isinf(or_val) or or_val > 1e100)


    def test_fill_sig_target(self):
        """SIG writes SIGNIFICANT, is not reported as unfilled and is skipped when present."""
        log = Log(verbose=False)
        out = fill_data(pd.DataFrame({"P": [1e-9, 0.1, np.nan]}), cols=["SIG"], log=log)
        self.assertEqual(out["SIGNIFICANT"].tolist(), [True, False, False])
        self.assertNotIn("Could not fill", log.log_text)
        again = fill_data(out.assign(P=[0.5, 0.5, 0.5]), cols=["SIG"], log=self.log)
        self.assertEqual(again["SIGNIFICANT"].tolist(), [True, False, False])  # existing column kept

    def test_fill_writes_only_requested_columns(self):
        """No leftover intermediates; existing columns are kept when overwrite=False."""
        base = pd.DataFrame({"BETA": [0.1], "SE": [0.02]})
        self.assertEqual(list(fill_data(base, cols=["MLOG10P"], log=self.log).columns), ["BETA", "SE", "MLOG10P"])
        self.assertEqual(list(fill_data(base, cols=["OR"], log=self.log).columns), ["BETA", "SE", "OR"])
        with_ci = base.assign(OR_95L=[9.99], OR_95U=[9.99])
        out = fill_data(with_ci, cols=["OR", "OR_95L"], log=self.log)
        self.assertEqual(out[["OR_95L", "OR_95U"]].values.tolist(), [[9.99, 9.99]])
        # existing P_MANTISSA/P_EXPONENT survive filling MLOG10P
        decomposed = pd.DataFrame({"Z": [5.0], "P_MANTISSA": [5.7], "P_EXPONENT": pd.array([-7], dtype="Int64")})
        out = fill_data(decomposed, cols=["MLOG10P"], log=self.log)
        self.assertEqual(list(out.columns), ["Z", "P_MANTISSA", "P_EXPONENT", "MLOG10P"])
        self.assertEqual(out["P_MANTISSA"].iloc[0], 5.7)
        # MLOG10P from CHISQ without DOF goes through an intermediate P, which is dropped
        out = fill_data(pd.DataFrame({"CHISQ": [10.0]}), cols=["MLOG10P"], log=self.log)
        self.assertEqual(list(out.columns), ["CHISQ", "MLOG10P"])
        self.assertAlmostEqual(out["MLOG10P"].iloc[0], -np.log10(chi2.sf(10.0, 1)), places=12)

    def test_overwrite_keeps_float32(self):
        """Overwriting a float32 column keeps its dtype."""
        df = pd.DataFrame({"Z": [2.0], "P": np.array([0.9], dtype="float32"),
                           "BETA": pd.array([0.1], dtype="Float32")})
        out = fill_data(df, cols=["P"], overwrite=True, log=self.log)
        self.assertEqual(out["P"].dtype, np.float32)
        self.assertAlmostEqual(float(out["P"].iloc[0]), 2 * norm.sf(2.0), places=6)




if __name__ == "__main__":
    # Run tests with verbose output
    unittest.main(verbosity=2)



def test_fill_eaf_orientation_with_multiallelic_reference(tmp_path):
    """EAF from MAF: EAF = 1 - MAF where the reference frequency of EA is >= 0.5, else MAF.

    Reference (ALT AF): 1:100 A>G 0.8; 1:200 A>G,T 0.1,0.6; 1:300 C>T 0.3. Expected by hand:
    EA=G at 100 has ref EA freq 0.8 -> 1 - 0.2 = 0.8; EA=A (REF) at 100 has 0.2 -> 0.2;
    EA=T (second ALT) at 200 has 0.6 -> 1 - 0.4 = 0.6; EA=T at 300 has 0.3 -> 0.3;
    400 is not in the reference -> missing (and STATUS filled stays none there).
    """
    import pysam

    from gwaslab_agent.schema import status

    vcf = tmp_path / "ref.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\t.\tAF=0.8\n1\t200\t.\tA\tG,T\t.\t.\tAF=0.1,0.6\n1\t300\t.\tC\tT\t.\t.\tAF=0.3\n")
    pysam.tabix_index(str(vcf), preset="vcf", force=True)
    df = pd.DataFrame({"CHR": [1] * 5, "POS": [100, 100, 200, 300, 400], "EA": ["G", "A", "T", "T", "A"],
                       "NEA": ["A", "G", "A", "C", "C"], "MAF": [0.2, 0.2, 0.4, 0.3, 0.1]})
    df["STATUS"] = status.set(status.set(status.new(5), chr="valid"), pos="valid")
    out = fill_data(df, cols=["EAF"], ref_path=str(vcf) + ".gz", log=Log(verbose=False))
    np.testing.assert_allclose(out["EAF"].iloc[:4], [0.8, 0.2, 0.6, 0.3], rtol=1e-12)
    assert np.isnan(out["EAF"].iloc[4])
    assert status.get(out["STATUS"], "filled").tolist() == ["eaf"] * 4 + ["none"]
    assert "EAF" not in df.columns


def test_fill_eaf_overwrite_keeps_existing_eaf_where_none_is_inferred(tmp_path):
    """overwrite=True replaces EAF only where the reference gives one (maintainer decision 2026-11-26).

    Reference: 1:100 A>G AF 0.8. Rows: 100 G/A MAF 0.2 -> inferred 0.8 (old 0.5 replaced);
    400 not in the reference -> keeps 0.33; 100 with MAF missing -> keeps 0.7; 500 with no
    old EAF and no reference -> missing. STATUS filled is eaf only on the replaced row.
    """
    import pysam

    from gwaslab_agent.schema import status

    vcf = tmp_path / "ref.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\t.\tAF=0.8\n")
    pysam.tabix_index(str(vcf), preset="vcf", force=True)
    df = pd.DataFrame({"CHR": [1] * 4, "POS": [100, 400, 100, 500], "EA": ["G", "A", "G", "A"],
                       "NEA": ["A", "C", "A", "C"], "MAF": [0.2, 0.1, np.nan, 0.1],
                       "EAF": [0.5, 0.33, 0.7, np.nan]})
    df["STATUS"] = status.set(status.set(status.new(4), chr="valid"), pos="valid")
    out = fill_data(df, cols=["EAF"], overwrite=True, ref_path=str(vcf) + ".gz", log=Log(verbose=False))
    np.testing.assert_allclose(out["EAF"].iloc[:3], [0.8, 0.33, 0.7], rtol=1e-12)
    assert np.isnan(out["EAF"].iloc[3])
    assert status.get(out["STATUS"], "filled").tolist() == ["eaf", "none", "none", "none"]


def _betase_p_frame():
    # P rounded as a file would print it, so P-derived and BETA/SE-derived values differ
    return pd.DataFrame({"BETA": [0.5, -1.02922], "SE": [0.1, 1.3473], "P": [6e-7, 0.4449]})


def test_one_call_derives_every_significance_column_from_one_source():
    z = np.array([5.0, -1.02922 / 1.3473])
    for cols in (["MLOG10P", "CHISQ", "Z"], ["MLOG10P", "CHISQ"]):
        out = fill_data(_betase_p_frame(), cols=cols, log=Log(verbose=False))
        np.testing.assert_allclose(out["CHISQ"], z ** 2, rtol=1e-12)
        np.testing.assert_allclose(out["MLOG10P"], -(norm.logsf(np.abs(z)) + np.log(2)) / np.log(10), rtol=1e-10)
        np.testing.assert_allclose(10 ** -out["MLOG10P"], chi2.sf(out["CHISQ"], 1), rtol=1e-9)


def test_p_zero_gives_inf_mlog10p_with_a_log_warning_not_a_numpy_warning():
    import warnings

    log = Log(verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        out = fill_data(pd.DataFrame({"P": [0.0, 1e-10]}), cols=["MLOG10P"], log=log)
    assert out["MLOG10P"].tolist() == [np.inf, 10.0]
    assert any("1 variants have P = 0: MLOG10P is inf" in r["message"] for r in log.records)
