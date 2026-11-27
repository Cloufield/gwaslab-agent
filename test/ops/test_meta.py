import math
import os
import sys
import unittest
import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support.hypothesis_budget import examples

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from gwaslab_agent.ops.meta import meta_analyze_multi
from gwaslab_agent.common.log import Log


def test_meta_preserves_eligibility_direction_and_first_variant(monkeypatch):
    from gwaslab_agent.ops import meta

    monkeypatch.setattr(meta, "_META_BATCH_ROWS", 2)
    wide = pd.DataFrame({
        "SNPID": ["no-valid", "one-valid", "duplicate", "different-alleles"],
        "CHR": [1, 1, 1, 1], "POS": [10, 20, 20, 20],
        "EA": ["A", "A", "A", "A"], "NEA": ["C", "G", "G", "T"],
        "BETA_1": [np.inf, 0.0, 0.9, -0.5], "SE_1": [0.1, 0.1, 0.1, 0.1],
        "N_1": pd.array([100, 100, 1000, None], dtype="Int64"), "EAF_1": [0.2] * 4,
        "BETA_2": [0.2, 0.2, 0.8, 0.4], "SE_2": [0.0, 0.2, 0.1, 0.2],
        "N_2": [200] * 4, "EAF_2": [0.4, np.nan, 0.4, 0.4],
    })
    before = wide.copy(deep=True)
    result = meta_analyze_multi(wide, nstudy=2, random_effects=True, log=Log(verbose=False))
    pd.testing.assert_frame_equal(wide, before)
    assert result.columns.tolist() == [
        "SNPID", "CHR", "POS", "EA", "NEA", "N", "DIRECTION", "BETA", "SE", "DOF", "EAF", "Z", "P",
        "Q_HET", "P_HET", "I2_HET", "BETA_RANDOM", "SE_RANDOM", "Z_RANDOM", "P_RANDOM",
    ]
    assert result["SNPID"].tolist() == ["no-valid", "one-valid", "different-alleles"]
    assert result["DOF"].tolist() == [-1, 0, 0]
    assert result["DIRECTION"].tolist() == ["??", "0?", "?+"]
    assert result["N"].tolist() == [0, 100, 200]
    assert result["P_HET"].isna().all()
    assert result.loc[0, ["BETA", "SE", "Q_HET", "I2_HET", "BETA_RANDOM", "SE_RANDOM"]].isna().all()
    np.testing.assert_allclose(result.loc[1:, "Q_HET"], 0.0)
    np.testing.assert_allclose(result.loc[1:, "BETA"], [0.0, 0.4])
    np.testing.assert_allclose(result.loc[1:, "SE_RANDOM"], [0.1, 0.2])


def test_meta_keeps_distinct_variants_with_incomplete_keys():
    wide = pd.DataFrame({
        "SNPID": ["a", "b", "complete", "duplicate"], "CHR": [1] * 4,
        "POS": pd.array([None, None, 100, 100], dtype="Int64"), "EA": ["A"] * 4, "NEA": ["G"] * 4,
        "BETA_1": [0.1, 0.2, 0.3, 0.4], "SE_1": [0.05] * 4, "N_1": [1000] * 4, "EAF_1": [0.25] * 4,
    })
    result = meta_analyze_multi(wide, log=Log(verbose=False))
    assert result["SNPID"].tolist() == ["complete", "a", "b"]
    np.testing.assert_allclose(result["BETA"], [0.3, 0.1, 0.2])
    no_ids = meta_analyze_multi(wide.drop(columns="SNPID"), log=Log(verbose=False))
    pd.testing.assert_frame_equal(no_ids, result.drop(columns="SNPID"))


_VALID_STUDY_FIELDS = (st.floats(-0.5, 0.5), st.floats(0.01, 0.15),
                       st.integers(100, 50_000), st.floats(0.01, 0.99))
_STUDY_STRATEGY = st.one_of(
    st.tuples(*_VALID_STUDY_FIELDS),
    st.tuples(
        st.one_of(_VALID_STUDY_FIELDS[0], st.just(np.inf), st.none()),
        st.one_of(_VALID_STUDY_FIELDS[1], st.sampled_from([-0.1, 0.0, np.inf]), st.none()),
        st.one_of(_VALID_STUDY_FIELDS[2], st.none()),
        st.one_of(_VALID_STUDY_FIELDS[3], st.none()),
    ),
)


@settings(max_examples=examples(48), deadline=None)
@given(st.lists(_STUDY_STRATEGY, min_size=1, max_size=8))
def test_meta_matches_scalar_reference_with_partially_missing_studies(studies):
    from scipy.stats import chi2

    wide = pd.DataFrame({"SNPID": ["v"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"]})
    usable = []
    signs = []
    for i, (beta, se, n, eaf) in enumerate(studies, start=1):
        for label, value, dtype in zip(("BETA", "SE", "N", "EAF"), (beta, se, n, eaf),
                                       ("Float64", "Float64", "Int64", "Float64"), strict=True):
            wide[f"{label}_{i}"] = pd.array([value], dtype=dtype)
        if None in (beta, se, n, eaf) or not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
            signs.append("?")
        else:
            signs.append("+" if beta > 0 else "-" if beta < 0 else "0")
            usable.append((beta, se, n, eaf))

    row = meta_analyze_multi(wide, nstudy=len(studies), random_effects=True, log=Log(verbose=False)).iloc[0]
    assert row["DIRECTION"] == "".join(signs)
    assert row["DOF"] == len(usable) - 1
    assert row["N"] == sum(n for _, _, n, _ in usable)
    if not usable:
        assert row[["EAF", "BETA", "SE", "Q_HET", "P_HET", "I2_HET", "BETA_RANDOM", "SE_RANDOM"]].isna().all()
        return

    weights = [1 / se**2 for _, se, _, _ in usable]
    total = math.fsum(weights)
    beta = math.fsum(w * x[0] for w, x in zip(weights, usable, strict=True)) / total
    se = 1 / math.sqrt(total)
    dof = len(usable) - 1
    q = math.fsum(((b - beta) / s)**2 for b, s, _, _ in usable) if dof else 0.0
    c = total - math.fsum(w**2 for w in weights) / total
    tau2 = (q - dof) / c if dof and q > dof and c > 0 else 0.0
    random_weights = [1 / (s**2 + tau2) for _, s, _, _ in usable]
    random_total = math.fsum(random_weights)
    random_beta = math.fsum(w * x[0] for w, x in zip(random_weights, usable, strict=True)) / random_total
    random_se = 1 / math.sqrt(random_total)
    expected = {
        "BETA": beta, "SE": se, "Z": beta / se, "P": math.erfc(abs(beta / se) / math.sqrt(2)),
        "EAF": math.fsum(n * f for _, _, n, f in usable) / row["N"],
        "Q_HET": q, "I2_HET": max(0.0, 1 - dof / q) if q > 0 else 0.0,
        "BETA_RANDOM": random_beta, "SE_RANDOM": random_se, "Z_RANDOM": random_beta / random_se,
        "P_RANDOM": math.erfc(abs(random_beta / random_se) / math.sqrt(2)),
    }
    for name, value in expected.items():
        assert row[name] == pytest.approx(value, rel=2e-12, abs=2e-14), name
    if dof:
        assert row["P_HET"] == pytest.approx(chi2.sf(q, dof), rel=2e-12)
    else:
        assert pd.isna(row["P_HET"])


@pytest.mark.parametrize("dtype", ["Float64", "Float32", "double[pyarrow]"])
def test_meta_preserves_eaf_weights_and_nonzero_tail_with_nullable_columns(dtype):
    wide = pd.DataFrame({"SNPID": ["v"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"]})
    for i, (beta, se, n, eaf) in enumerate(((1.0, 0.03, 1_000, 0.20), (1.0, 0.06, 3_000, 0.40)), 1):
        for label, value in (("BETA", beta), ("SE", se), ("EAF", eaf)):
            wide[f"{label}_{i}"] = pd.array([value], dtype=dtype)
        wide[f"N_{i}"] = pd.array([n], dtype="Int64")
    row = meta_analyze_multi(wide, nstudy=2, log=Log(verbose=False)).iloc[0]
    assert row["EAF"] == pytest.approx(0.35, rel=2e-7)
    assert row["N"] == 4_000
    assert row["BETA"] == pytest.approx(1.0)
    assert row["SE"] == pytest.approx(0.03 / math.sqrt(1.25), rel=2e-7)
    assert 0 < row["P"] < 1e-300
    assert row["P"] == pytest.approx(math.erfc(abs(row["Z"]) / math.sqrt(2)), abs=0, rel=2e-12)


@pytest.mark.parametrize("n_1, want, dtype", [
    ([1000.5, 1000.0], [3000.5, 3000.0], "float64"),  # fractional N (e.g. effective N) is kept
    ([1000.0, 1000.0], [3000, 3000], "Int64"),         # whole-number float N stays a count
])
def test_meta_sums_fractional_and_whole_sample_sizes(n_1, want, dtype):
    wide = pd.DataFrame({
        "SNPID": ["a", "b"], "CHR": [1, 1], "POS": [100, 200], "EA": ["A", "A"], "NEA": ["G", "G"],
        "BETA_1": [0.1, 0.2], "SE_1": [0.05, 0.05], "EAF_1": [0.3, 0.3], "N_1": n_1,
        "BETA_2": [0.12, 0.1], "SE_2": [0.04, 0.06], "EAF_2": [0.3, 0.3], "N_2": [2000.0, 2000.0],
    })
    out = meta_analyze_multi(wide, nstudy=2, log=Log(verbose=False))
    assert str(out["N"].dtype) == dtype
    assert out["N"].astype(float).tolist() == want
    # fixed effect of row 1: (0.1/0.05^2 + 0.12/0.04^2) / (1/0.05^2 + 1/0.04^2) = 0.4600/4.1 = 0.112195
    assert out.loc[0, "BETA"] == pytest.approx((0.1 * 400 + 0.12 * 625) / 1025, rel=1e-12)


class TestMetaAnalyzeMulti(unittest.TestCase):
    def setUp(self):
        """Set up test data"""
        # Create test data with 2 studies
        self.sumstats_multi = pd.DataFrame({
            "SNPID": ["1:100:A:G", "1:200:G:C", "2:300:T:C", "2:400:C:T", "1:500:A:T"],
            "CHR": [1, 1, 2, 2, 1],
            "POS": [100, 200, 300, 400, 500],
            "EA": ["A", "G", "T", "C", "A"],
            "NEA": ["G", "C", "C", "T", "T"],
            "BETA_1": [0.1, -0.2, 0.3, 0.05, 0.15],
            "SE_1": [0.05, 0.1, 0.15, 0.02, 0.08],
            "N_1": [1000, 1000, 1000, 1000, 1000],
            "EAF_1": [0.3, 0.4, 0.5, 0.2, 0.35],
            "BETA_2": [0.12, -0.18, 0.28, np.nan, np.nan],
            "SE_2": [0.06, 0.11, 0.16, np.nan, np.nan],
            "N_2": [2000, 2000, 2000, np.nan, np.nan],
            "EAF_2": [0.32, 0.38, 0.52, np.nan, np.nan],
        })

    def test_basic_meta_analysis(self):
        """Test basic fixed-effect meta-analysis"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        # Check result is Sumstats object
        self.assertIsNotNone(result)
        self.assertIsNotNone(result)
        
        # Check expected columns
        expected_cols = ["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "N", "EAF", "Z", "Q_HET", "DOF", "DIRECTION"]
        for col in expected_cols:
            self.assertIn(col, result.columns, f"Column {col} not found")
        
        # Check that variants present in both studies have DOF=1 (2 studies - 1 = 1)
        # DOF is initialized to -1, then +1 for each study with data
        # For 2 studies: DOF = -1 + 1 + 1 = 1
        variants_both = result[
            (result["SNPID"] == "1:100:A:G") | 
            (result["SNPID"] == "1:200:G:C") | 
            (result["SNPID"] == "2:300:T:C")
        ]
        if len(variants_both) > 0:
            self.assertTrue(all(variants_both["DOF"] == 1), 
                         f"Variants in both studies should have DOF=1 (2 studies - 1), got {variants_both['DOF'].values}")
        
        # Check that variants only in study 1 have DOF=0 (1 study - 1 = 0)
        variants_one = result[result["SNPID"] == "1:500:A:T"]
        if len(variants_one) > 0:
            self.assertEqual(variants_one["DOF"].iloc[0], 0, 
                            f"Variant only in study 1 should have DOF=0 (1 study - 1), got {variants_one['DOF'].iloc[0]}")

    def test_na_handling(self):
        """Test that NA values are handled correctly"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        # Variants with NA in study 2 should only use study 1 data
        variant_na = result[result["SNPID"] == "2:400:C:T"]
        if len(variant_na) > 0:
            # DOF should be 0 (1 study - 1 = 0, since study 2 has NA so not counted)
            dof_value = variant_na["DOF"].iloc[0]
            self.assertEqual(dof_value, 0, 
                            f"Variant with NA in study 2 should have DOF=0 (1 study - 1), got {dof_value}")
            self.assertEqual(variant_na["N"].iloc[0], 1000, "N should only come from study 1")
            # BETA and SE should match study 1 (within floating point precision)
            self.assertAlmostEqual(variant_na["BETA"].iloc[0], 0.05, places=5)
            self.assertAlmostEqual(variant_na["SE"].iloc[0], 0.02, places=5)

    def test_weighted_mean_calculation(self):
        """Test that weighted mean is calculated correctly"""
        # For variant 1:100:A:G
        # Study 1: BETA=0.1, SE=0.05, weight = 1/(0.05^2) = 400
        # Study 2: BETA=0.12, SE=0.06, weight = 1/(0.06^2) = 277.78
        # Weighted mean = (0.1*400 + 0.12*277.78) / (400 + 277.78) ≈ 0.108
        
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        variant = result[result["SNPID"] == "1:100:A:G"]
        if len(variant) > 0:
            # Check that BETA is reasonable (weighted average)
            self.assertGreater(variant["BETA"].iloc[0], 0.1)
            self.assertLess(variant["BETA"].iloc[0], 0.12)
            # Check that SE is smaller than individual SEs (meta-analysis should be more precise)
            self.assertLess(variant["SE"].iloc[0], 0.05)
            self.assertLess(variant["SE"].iloc[0], 0.06)

    def test_duplicate_handling(self):
        """Test that duplicate variants are handled correctly"""
        # Add duplicate variant
        sumstats_with_dup = pd.concat([
            self.sumstats_multi,
            pd.DataFrame({
                "SNPID": ["1:100:A:G"],  # Duplicate
                "CHR": [1],
                "POS": [100],
                "EA": ["A"],
                "NEA": ["G"],
                "BETA_1": [0.11],  # Slightly different
                "SE_1": [0.051],
                "N_1": [1001],
                "EAF_1": [0.31],
                "BETA_2": [0.13],
                "SE_2": [0.061],
                "N_2": [2001],
                "EAF_2": [0.33],
            })
        ], ignore_index=True)
        
        result = meta_analyze_multi(
            sumstats_with_dup, log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        # Should only have one row for 1:100:A:G
        variant_count = (result["SNPID"] == "1:100:A:G").sum()
        self.assertEqual(variant_count, 1, "Duplicate variants should be removed")

    def test_random_effects(self):
        """Test random-effects meta-analysis"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=True
        )
        
        # Check random effects columns exist
        self.assertIn("BETA_RANDOM", result.columns)
        self.assertIn("SE_RANDOM", result.columns)
        self.assertIn("Z_RANDOM", result.columns)
        self.assertIn("P_RANDOM", result.columns)
        
        # Random effects SE should be >= fixed effects SE
        variants_both = result[
            (result["SNPID"] == "1:100:A:G") | 
            (result["SNPID"] == "1:200:G:C") | 
            (result["SNPID"] == "2:300:T:C")
        ]
        if len(variants_both) > 0:
            # Random effects typically have larger SE due to between-study variance
            for idx, row in variants_both.iterrows():
                if pd.notna(row["SE_RANDOM"]):
                    self.assertGreaterEqual(row["SE_RANDOM"], row["SE"], 
                                          "Random effects SE should be >= fixed effects SE")

    def test_single_study(self):
        """Test meta-analysis with single study"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=1,
            random_effects=False
        )
        
        # All variants should have DOF=0 (1 study - 1 = 0)
        # DOF is initialized to -1, then +1 for study 1 = 0
        dof_values = result["DOF"].values
        self.assertTrue(all(dof_values == 0), 
                        f"Single study should have DOF=0 (1 study - 1), got {dof_values}")
        
        # BETA and SE should match study 1 values
        variant = result[result["SNPID"] == "1:100:A:G"]
        if len(variant) > 0:
            self.assertAlmostEqual(variant["BETA"].iloc[0], 0.1, places=5)
            self.assertAlmostEqual(variant["SE"].iloc[0], 0.05, places=5)

    def test_all_na_in_study(self):
        """Test handling when all values are NA for a study"""
        sumstats_all_na = pd.DataFrame({
            "SNPID": ["1:100:A:G"],
            "CHR": [1],
            "POS": [100],
            "EA": ["A"],
            "NEA": ["G"],
            "BETA_1": [0.1],
            "SE_1": [0.05],
            "N_1": [1000],
            "EAF_1": [0.3],
            "BETA_2": [np.nan],
            "SE_2": [np.nan],
            "N_2": [np.nan],
            "EAF_2": [np.nan],
        })
        
        result = meta_analyze_multi(
            sumstats_all_na, log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        variant = result[result["SNPID"] == "1:100:A:G"]
        if len(variant) > 0:
            # DOF should be 0 (1 study - 1 = 0, since study 2 has all NA so not counted)
            dof_value = variant["DOF"].iloc[0]
            self.assertEqual(dof_value, 0, f"Should have DOF=0 (1 study - 1), got {dof_value}")
            self.assertAlmostEqual(variant["BETA"].iloc[0], 0.1, places=5)

    def test_heterogeneity_statistics(self):
        """Test that heterogeneity statistics are calculated"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        # Check heterogeneity columns
        self.assertIn("Q_HET", result.columns)
        self.assertIn("P_HET", result.columns)
        self.assertIn("I2_HET", result.columns)
        
        # Variants in both studies should have Q, P_HET, I2
        variants_both = result[
            (result["SNPID"] == "1:100:A:G") | 
            (result["SNPID"] == "1:200:G:C") | 
            (result["SNPID"] == "2:300:T:C")
        ]
        if len(variants_both) > 0:
            self.assertTrue(all(pd.notna(variants_both["Q_HET"])), "Q should be calculated")
            self.assertTrue(all(pd.notna(variants_both["P_HET"])), "P_HET should be calculated")
            self.assertTrue(all(pd.notna(variants_both["I2_HET"])), "I2 should be calculated")
            # I2 should be between 0 and 1 (or 0 and 100 if percentage)
            self.assertTrue(all((variants_both["I2_HET"] >= 0) & (variants_both["I2_HET"] <= 1)), 
                          "I2 should be between 0 and 1")

    def test_direction_column(self):
        """Test DIRECTION column is correctly populated"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        self.assertIn("DIRECTION", result.columns)
        
        # Check that direction is set for variants
        variant_pos = result[result["SNPID"] == "1:100:A:G"]
        variant_neg = result[result["SNPID"] == "1:200:G:C"]
        
        if len(variant_pos) > 0:
            self.assertIn("+", variant_pos["DIRECTION"].iloc[0], "Positive BETA should have +")
        if len(variant_neg) > 0:
            self.assertIn("-", variant_neg["DIRECTION"].iloc[0], "Negative BETA should have -")

    def test_eaf_calculation(self):
        """Test that EAF is calculated as weighted average"""
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=False
        )
        
        # For variant 1:100:A:G
        # Study 1: N=1000, EAF=0.3 -> EA_N = 300, NEA_N = 700
        # Study 2: N=2000, EAF=0.32 -> EA_N = 640, NEA_N = 1360
        # Total: EA_N = 940, NEA_N = 2060, EAF = 940/(940+2060) = 0.3133
        
        eaf = result.set_index("SNPID").loc["1:100:A:G", "EAF"]
        self.assertAlmostEqual(eaf, 940 / 3000)

    def test_w2_sum_calculation(self):
        """Test that _W2_SUM is calculated correctly (sum of squared weights)"""
        # This is indirectly tested through random effects, but we can verify
        # that random effects calculation doesn't fail
        result = meta_analyze_multi(
            self.sumstats_multi.copy(), log=Log(),
            nstudy=2,
            random_effects=True
        )
        
        # If _W2_SUM was wrong, tau^2 calculation would be wrong
        # Check that random effects results are reasonable
        variants_both = result[
            (result["SNPID"] == "1:100:A:G") | 
            (result["SNPID"] == "1:200:G:C")
        ]
        if len(variants_both) > 0:
            # Random effects BETA should be similar to fixed effects (not wildly different)
            for idx, row in variants_both.iterrows():
                if pd.notna(row["BETA_RANDOM"]) and pd.notna(row["BETA"]):
                    diff = abs(row["BETA_RANDOM"] - row["BETA"])
                    self.assertLess(diff, 0.1, "Random and fixed effects BETA should be similar")

    def test_variant_without_usable_study(self):
        """A variant no study can use: random effects do not raise, its statistics are NaN, not inf."""
        df = self.sumstats_multi.copy()
        df.loc[4, ["BETA_1", "SE_1"]] = np.nan  # 1:500 has no usable study (study 2 is NA there)
        for random_effects in (False, True):
            result = meta_analyze_multi(df, log=Log(verbose=False), nstudy=2, random_effects=random_effects)
            empty = result[result["SNPID"] == "1:500:A:T"].iloc[0]
            for col in ["BETA", "SE", "Z", "P"] + (["BETA_RANDOM", "SE_RANDOM", "P_RANDOM"] if random_effects else []):
                self.assertTrue(np.isnan(empty[col]), (col, empty[col]))
            self.assertEqual(empty["DIRECTION"], "??")
            full = result[result["SNPID"] == "1:100:A:G"].iloc[0]
            self.assertTrue(np.isfinite(full["SE"]))
            if random_effects:
                self.assertTrue(np.isfinite(full["SE_RANDOM"]))

    def test_random_effects_use_studies_that_contributed_to_heterogeneity(self):
        df = self.sumstats_multi.iloc[:1].copy()
        df.loc[:, ["BETA_1", "BETA_2", "SE_1", "SE_2"]] = [0.1, 0.3, 0.05, 0.05]
        df = df.assign(BETA_3=1.0, SE_3=0.05, N_3=np.nan, EAF_3=0.30)
        result = meta_analyze_multi(df, nstudy=3, random_effects=True, log=Log(verbose=False)).iloc[0]
        self.assertEqual(result["DOF"], 1)
        self.assertAlmostEqual(result["Q_HET"], 8.0)
        self.assertAlmostEqual(result["BETA_RANDOM"], 0.2)
        self.assertAlmostEqual(result["SE_RANDOM"], 0.1)

    def test_heterogeneity_resolves_nearly_equal_precise_effects(self):
        df = self.sumstats_multi.iloc[:1].copy()
        beta1, beta2, se = 1.0, 1.0 + 1e-12, 1e-8
        df.loc[:, ["BETA_1", "BETA_2", "SE_1", "SE_2"]] = [beta1, beta2, se, se]
        result = meta_analyze_multi(df, nstudy=2, log=Log(verbose=False)).iloc[0]
        expected = ((beta2 - beta1) / se) ** 2 / 2
        np.testing.assert_allclose(result["Q_HET"], expected, rtol=1e-6, atol=0)



def _two_studies(**extra):
    import gwaslab_agent as gl

    base = {"SNPID": ["1:10", "1:20"], "CHR": [1, 1], "POS": [10, 20], "EA": ["A", "A"],
            "NEA": ["G", "G"], "BETA": [0.1, 0.2], "SE": [0.05, 0.1]}
    studies = [gl.Sumstats(pd.DataFrame({**base, **e}), fmt="gwaslab", verbose=False) for e in extra.get("each", [{}, {}])]
    return gl.SumstatsMulti(studies, verbose=False)


def test_meta_analysis_names_the_missing_study_columns():
    # was a pandas KeyError "['N_1', 'EAF_1', ...] not in index" (overnight test, 5 of 5 multi runs)
    from gwaslab_agent.common.errors import InputError

    m = _two_studies(each=[{"N": [100, 100]}, {"EAF": [0.3, 0.4]}])
    with pytest.raises(InputError, match=r"needs column\(s\) N_2, EAF_1$"):
        m.run_meta_analysis(verbose=False)
    full = {"N": [100, 100], "EAF": [0.3, 0.4]}
    result = _two_studies(each=[full, full]).run_meta_analysis(verbose=False).data
    np.testing.assert_allclose(result["SE"], [0.05 / math.sqrt(2), 0.1 / math.sqrt(2)])  # IVW of equal studies

if __name__ == "__main__":
    unittest.main()
