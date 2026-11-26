"""SumstatsMulti with two studies (ported from the v4 SumstatsPair tests) and N-study behaviour."""

import os
import sys
import tempfile
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import matplotlib

matplotlib.use("Agg")

import pandas as pd

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.sumstats.multi import SumstatsMulti, is_multi_gsf, load_multi_gsf
from gwaslab_agent.sumstats.sumstats import Sumstats

RAW = os.path.join(ROOT, "test", "raw")


def make_sumstats(df, study_name):
    return Sumstats(
        sumstats=df,
        fmt=None,
        tab_fmt="tsv",
        chrom="CHR",
        pos="POS",
        ea="EA",
        nea="NEA",
        p="P",
        n=1000,
        study=study_name,
        verbose=False,
    )


def realistic(name, flip_from=None):
    df = pd.read_csv(os.path.join(RAW, "realistic_sumstats.tsv"), sep="\t")
    if flip_from is not None:
        df = df.iloc[flip_from:].copy()
        df["EA"], df["NEA"] = df["NEA"].values, df["EA"].values
        df["BETA"] = -df["BETA"]
        df["EAF"] = 1 - df["EAF"]
    return Sumstats(df, fmt="gwaslab", study=name, verbose=False)


class TestSumstatsMultiPairwise(unittest.TestCase):
    def setUp(self):
        df1 = pd.DataFrame({
            "CHR": [1, 1, 2],
            "POS": [100, 200, 300],
            "EA": ["A", "G", "T"],
            "NEA": ["G", "C", "C"],
            "P": [0.05, 0.001, 0.2],
            "BETA": [0.1, -0.2, 0.3],
            "SE": [0.05, 0.1, 0.2],
        })
        df2 = pd.DataFrame({
            "CHR": [1, 1, 2],
            "POS": [100, 200, 300],
            "EA": ["A", "C", "T"],
            "NEA": ["G", "G", "C"],
            "P": [0.04, 0.01, 0.3],
            "BETA": [0.12, 0.25, -0.35],
            "SE": [0.06, 0.11, 0.25],
        })
        self.s1 = make_sumstats(df1, study_name="StudyA")
        self.s2 = make_sumstats(df2, study_name="StudyB")

    def test_init_and_merge(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        self.assertEqual(sp.meta["gwaslab"]["group_name"], "StudyA_StudyB")
        self.assertEqual(sp.n, 2)
        self.assertEqual(sp.names, ["StudyA", "StudyB"])
        self.assertEqual(sp.suffixes, ["_1", "_2"])
        for col in ("EA", "NEA", "P_1", "P_2", "N_1", "N_2", "BETA_1", "BETA_2", "SE_1", "SE_2"):
            self.assertIn(col, sp.data.columns)
        self.assertNotIn("EA_1", sp.data.columns)
        self.assertEqual(len(sp.data), 3)
        self.assertEqual(sp.ns, [1000, 1000])

    def test_flipped_variant_is_aligned(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        row = sp.data.loc[sp.data["POS"] == 200].iloc[0]
        self.assertEqual((row["EA"], row["NEA"]), ("G", "C"))
        self.assertAlmostEqual(row["BETA_2"], -0.25)
        from gwaslab_agent.schema.status import is_status
        self.assertTrue(is_status(row["STATUS_2"], align="match", fixed="swapped"))

    def test_filter_value_multi(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        out = sp.filter_value_multi(expr="P_1 < 0.1 AND P_2 < 0.1", verbose=False)
        self.assertIs(out, sp)
        self.assertEqual(len(sp.data), 2)
        self.assertEqual(len(sp.studies[0].data), 3)  # component studies unchanged

    def test_init_with_same_study_names(self):
        s1_same = make_sumstats(self.s1.data.copy(), study_name="Study")
        s2_same = make_sumstats(self.s2.data.copy(), study_name="Study")
        sp = SumstatsMulti([s1_same, s2_same], verbose=False)
        self.assertEqual(sp.names, ["Study_1", "Study_2"])

    def test_custom_and_duplicate_names(self):
        sp = SumstatsMulti([self.s1, self.s2], names=["x", "y"], verbose=False)
        self.assertEqual(sp.group_name, "x_y")
        with self.assertRaises(UsageError):
            SumstatsMulti([self.s1, self.s2], names=["x", "x"], verbose=False)
        with self.assertRaises(UsageError):
            SumstatsMulti([self.s1], verbose=False)

    def test_pairwise_methods_exist(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        for name in ("clump_multi", "run_coloc_susie", "run_mesusie", "run_ccgwas", "run_two_sample_mr",
                     "extract_with_ld_proxy", "plot_miami", "plot_compare_af", "plot_compare_effect"):
            self.assertTrue(callable(getattr(sp, name)), name)

    def test_plot_miami(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "miami.png")
            fig = sp.plot_miami(out=out, style_overrides={"figure.width": "double"}, verbose=False)
            self.assertIsNotNone(fig)
            self.assertTrue(os.path.exists(out))

    def test_plot_compare_af(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        sp.data["EAF_1"] = [0.2, 0.3, 0.4]
        sp.data["EAF_2"] = [0.25, 0.35, 0.45]
        self.assertIsNotNone(sp.plot_compare_af(verbose=False))

    def test_plot_stacked(self):
        sp = SumstatsMulti([self.s1, self.s2], verbose=False)
        self.assertIsNotNone(sp.plot_stacked(verbose=False))

    def test_ns_from_n_columns(self):
        frames = []
        for n in (2000, 3000):
            frames.append(pd.DataFrame({
                "CHR": [1, 1], "POS": [100, 200], "EA": ["A", "G"], "NEA": ["G", "C"],
                "P": [0.05, 0.001], "BETA": [0.1, -0.2], "SE": [0.05, 0.1], "N": [n, n],
            }))
        studies = [Sumstats(sumstats=df, fmt=None, tab_fmt="tsv", chrom="CHR", pos="POS", ea="EA", nea="NEA",
                            p="P", n="N", study=name, verbose=False) for df, name in zip(frames, ("A", "B"))]
        sp = SumstatsMulti(studies, verbose=False)
        self.assertEqual(sp.ns, [2000, 3000])

    def test_keep_all_variants_multiple_at_same_position(self):
        df1 = pd.DataFrame({
            "SNPID": ["1:3367351:T:C", "1:3367351:T:TTACTTCAGCCCTTCACCTAGGAC"],
            "CHR": [1, 1], "POS": [3367351, 3367351],
            "EA": ["C", "TTACTTCAGCCCTTCACCTAGGAC"], "NEA": ["T", "T"],
            "STATUS": [9960099, 9960399], "EAF": [0.11, 0.13],
            "BETA": [-0.00240, -0.00052], "SE": [0.0087, 0.0076], "P": [0.78, 0.95], "N": [150000, 150000],
        })
        df2 = pd.DataFrame({
            "SNPID": ["1:3367351_T_TTACTTCAGCCCTTCACCTAGGAC"],
            "CHR": [1], "POS": [3367351],
            "EA": ["T"], "NEA": ["TTACTTCAGCCCTTCACCTAGGAC"],
            "STATUS": [9960399], "EAF": [0.8994], "BETA": [-0.0024], "SE": [0.0151], "P": [0.8726], "N": [50000],
        })
        sp = SumstatsMulti([make_sumstats(df1, "Study1"), make_sumstats(df2, "Study2")],
                           keep_all_variants=True, verbose=False)
        at = sp.data[(sp.data["CHR"] == 1) & (sp.data["POS"] == 3367351)]
        matched = at[(at["EA"] == "TTACTTCAGCCCTTCACCTAGGAC") & (at["NEA"] == "T") & at["BETA_2"].notna()]
        self.assertEqual(len(matched), 1)
        self.assertAlmostEqual(matched["BETA_2"].iloc[0], 0.0024)
        unmatched = at[(at["EA"] == "C") & (at["NEA"] == "T")]
        self.assertEqual(len(unmatched), 1)
        self.assertTrue(unmatched["BETA_2"].isna().all())

    def test_na_alleles_do_not_match(self):
        target = Sumstats(os.path.join(RAW, "target_sumstats.tsv"), fmt="gwaslab", verbose=False)
        other = realistic("B")
        union = SumstatsMulti([target, other], names=["T", "B"], verbose=False)
        self.assertGreater(len(union.data), 0)
        inter = SumstatsMulti([target, other], names=["T", "B"], keep_all_variants=False, verbose=False)
        both = union.data[union.data["STATUS_1"].notna() & union.data["STATUS_2"].notna()]
        self.assertEqual(len(inter.data), len(both))


class TestSumstatsMultiN(unittest.TestCase):
    def setUp(self):
        self.a = Sumstats(pd.read_csv(os.path.join(RAW, "realistic_sumstats.tsv"), sep="\t").iloc[:9].copy(),
                          fmt="gwaslab", study="A", verbose=False)
        self.b = realistic("B", flip_from=3)
        self.c = realistic("C")

    def test_n3_merge(self):
        m = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        self.assertEqual(m.n, 3)
        self.assertEqual(len(m.data), 12)
        for i in (1, 2, 3):
            self.assertIn(f"BETA_{i}", m.data.columns)
        # study 2 is flipped relative to study 1: aligned effects agree with study 3
        both = m.data.dropna(subset=["BETA_2", "BETA_3"])
        pd.testing.assert_series_equal(both["BETA_2"].reset_index(drop=True),
                                       both["BETA_3"].reset_index(drop=True), check_names=False)
        inter = SumstatsMulti([self.a, self.b, self.c], keep_all_variants=False, verbose=False)
        self.assertEqual(len(inter.data), 6)

    def test_n2_merge_matches_pairwise_ordering(self):
        m2 = SumstatsMulti([self.a, self.b], verbose=False)
        m3 = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        cols = [c for c in m2.data.columns if not c.endswith("_3")]
        sub = m3.data[cols].dropna(how="all", subset=[c for c in cols if c.endswith(("_1", "_2"))])
        self.assertEqual(len(sub), len(m2.data))

    def test_to_long(self):
        m = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        long = m.to_long(verbose=False)
        self.assertIn("STUDY", long.columns)
        self.assertEqual(long.groupby("STUDY").size().to_dict(), {"A": 9, "B": 9, "C": 12})
        self.assertNotIn("BETA_1", long.columns)
        self.assertIn("BETA", long.columns)
        ids = list(m.data["SNPID"].iloc[:2])
        sub = m.to_long(variant_ids=ids, verbose=False)
        self.assertEqual(set(sub["SNPID"]), set(ids))
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "long.tsv")
            m.to_long(out=out, verbose=False)
            self.assertEqual(len(pd.read_csv(out, sep="\t")), len(long))

    def test_wrong_n_raises_usage_error(self):
        m = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        for name in ("plot_miami", "plot_compare_af", "plot_compare_effect"):
            with self.assertRaises(UsageError, msg=name):
                getattr(m, name)()
        with self.assertRaises(UsageError):
            m._require_n(2, "analysis.run_coloc_susie")
        m._require_n(3, "test")  # no error for the right N

    def test_meta_analysis_and_joint_leads(self):
        m = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        meta = m.run_meta_analysis(verbose=False)
        self.assertIsInstance(meta, Sumstats)
        self.assertEqual(len(meta.data), 12)
        self.assertIn("P_HET", meta.data.columns)
        leads = m.get_lead_multi(verbose=False)
        self.assertIn("P_MIN", leads.columns)
        self.assertGreater(len(leads), 0)

    def test_meta_reads_current_pandas_data(self):
        m = SumstatsMulti([self.a, self.b], verbose=False)
        self.assertIsInstance(m.data, pd.DataFrame)
        row = m.data.index[0]
        snpid = m.data.loc[row, "SNPID"]
        m.data.loc[row, "BETA_1"] = 0.75
        m.data.loc[row, "SE_2"] = float("nan")
        meta = m.run_meta_analysis(verbose=False).data.set_index("SNPID")
        self.assertAlmostEqual(meta.loc[snpid, "BETA"], 0.75)
        self.assertEqual(meta.loc[snpid, "DOF"], 0)

    def test_meta_returns_empty_schema_after_intersection_or_filter(self):
        a = self.a.copy()
        b = self.b.copy()
        a.data = a.data.iloc[:1].copy()
        b.data = b.data.iloc[-1:].copy()
        self.assertNotEqual(a.data["SNPID"].iat[0], b.data["SNPID"].iat[0])
        intersection = SumstatsMulti([a, b], keep_all_variants=False, verbose=False)
        filtered = SumstatsMulti([a, b], verbose=False)
        filtered.filter_value_multi(expr="POS < 0", verbose=False)
        for multi in (intersection, filtered):
            self.assertTrue(multi.data.empty)
            for random_effects in (False, True):
                with self.subTest(random_effects=random_effects, keep_all=multi.keep_all_variants):
                    result = multi.run_meta_analysis(random_effects=random_effects, verbose=False).data
                    self.assertTrue(result.empty)
                    self.assertTrue({"SNPID", "BETA", "SE", "DOF", "P_HET"} <= set(result.columns))
                    self.assertEqual(str(result["DOF"].dtype), "Int64")
                    self.assertEqual("BETA_RANDOM" in result.columns, random_effects)

    def test_meta_accepts_rsid_only_and_matches_by_locus(self):
        frame = pd.DataFrame({
            "rsID": ["rs42", "rs42"], "CHR": [1, 1], "POS": [100, 200], "EA": ["A", "A"], "NEA": ["G", "C"],
            "BETA": [0.10, 0.20], "SE": [0.05, 0.05], "N": [1000, 1000], "EAF": [0.3, 0.4],
        })
        a = Sumstats(frame, fmt="gwaslab", build="19", study="A", verbose=False)
        b = Sumstats(frame.assign(BETA=[0.30, 0.40]), fmt="gwaslab", build="19", study="B", verbose=False)
        result = SumstatsMulti([a, b], verbose=False).run_meta_analysis(verbose=False).data
        self.assertEqual(result["rsID"].tolist(), ["rs42", "rs42"])
        self.assertEqual(result["POS"].tolist(), [100, 200])
        self.assertEqual(result["DOF"].tolist(), [1, 1])
        self.assertAlmostEqual(result["BETA"].iat[0], 0.20)
        self.assertAlmostEqual(result["BETA"].iat[1], 0.30)

    def test_plot_effect_multi(self):
        m = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        ids = list(m.data["SNPID"].iloc[:3])
        self.assertIsNotNone(m.plot_effect_multi(variant_ids=ids, verbose=False))

    def test_multi_gsf_round_trip(self):
        m = SumstatsMulti([self.a, self.b, self.c], verbose=False)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "abc.gsf")
            m.to_gsf(path, verbose=False)
            self.assertTrue(is_multi_gsf(path))
            back = load_multi_gsf(path, verbose=False)
            self.assertEqual(back.names, ["A", "B", "C"])
            self.assertEqual(back.keep_all_variants, True)
            pd.testing.assert_frame_equal(back.data.reset_index(drop=True), m.data.reset_index(drop=True),
                                          check_dtype=False, check_categorical=False)
            self.assertEqual([len(s.data) for s in back.studies], [9, 9, 12])
            single = os.path.join(d, "a.gsf")
            self.a.save(fmt="gsf", out=single, verbose=False)
            self.assertFalse(is_multi_gsf(single))
            with self.assertRaises(InputError):
                load_multi_gsf(single, verbose=False)

    def test_load_multi(self):
        import gwaslab_agent as gl

        with tempfile.TemporaryDirectory() as d:
            for s, name in ((self.a, "a"), (self.c, "c")):
                s.save(fmt="gsf", out=os.path.join(d, f"{name}.gsf"), verbose=False)
            m = gl.load_multi([os.path.join(d, "*.gsf")], verbose=False)
            self.assertEqual(m.names, ["A", "C"])
            m.to_gsf(os.path.join(d, "ac_multi.gsf"), verbose=False)
            back = gl.load_multi([os.path.join(d, "ac_multi.gsf")], verbose=False)
            self.assertEqual(back.n, 2)
            with self.assertRaises(UsageError):
                gl.load_multi([os.path.join(d, "a.gsf")], verbose=False)

    def test_multi_pickle_round_trip(self):
        from gwaslab_agent.sumstats.pickle import load_pickle

        m = SumstatsMulti([self.a, self.b], verbose=False)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "m.pickle")
            m.to_pickle(path)
            back = load_pickle(path)
            self.assertIsInstance(back, SumstatsMulti)
            self.assertEqual(back.names, ["A", "B"])


if __name__ == "__main__":
    unittest.main()
