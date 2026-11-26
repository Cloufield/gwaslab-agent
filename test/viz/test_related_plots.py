import os
import sys
import unittest
import random

import matplotlib
matplotlib.use("Agg")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from gwaslab_agent.viz.plots.miami import plot_miami
from gwaslab_agent.common.log import Log
from gwaslab_agent.viz.plots.trumpet import plot_trumpet
from gwaslab_agent.viz.plots.compare_af import plot_af_comparison
from gwaslab_agent.viz.prepare.compare import daf_table



def make_sumstats(n=400, with_eaf=True):
    # Create synthetic sumstats with CHR/POS/P/SNPID and optional EAF
    rng = random.Random(123)
    rows = []
    for i in range(n):
        chr_ = rng.randint(1, 22)
        pos_ = rng.randint(1_000, 2_000_000)
        pval = max(min(rng.random(), 0.999999), 1e-300)
        snpid = f"{chr_}:{pos_}_A_G"
        row = {"CHR": chr_, "POS": pos_, "P": pval, "SNPID": snpid}
        if with_eaf:
            row["EAF"] = rng.random()
        rows.append(row)
    return pd.DataFrame(rows)


class TestRelatedPlots(unittest.TestCase):
    def setUp(self):
        self.df = make_sumstats()
        self.log = Log()

    def test_plot_miami_two_studies(self):
        # Two studies on one chromosome axis, per-study highlights
        df2 = self.df.assign(P=self.df["P"].sample(frac=1.0, random_state=1).values)
        fig = plot_miami(
            [self.df, df2],
            names=["Top", "Bottom"],
            sig_level=1e-6,
            per_study={"Top": {"highlight": [self.df.iloc[0]["SNPID"]]},
                       "Bottom": {"highlight": [df2.iloc[1]["SNPID"]]}},
            highlight_window_kb=200,
            log=self.log,
        )
        top, bottom = fig.axes
        self.assertEqual(top.get_xlim(), bottom.get_xlim())
        self.assertTrue(bottom.yaxis_inverted())

    def test_plot_trumpet_quantitative(self):
        # Trumpet plot, quantitative trait, all points drawn
        rng = random.Random(321)
        rows = []
        for i in range(300):
            chr_ = rng.randint(1, 22)
            pos_ = rng.randint(1_000, 2_000_000)
            pval = max(min(rng.random(), 0.999999), 1e-300)
            maf = max(min(rng.random()*0.5, 0.499), 0.001)
            beta = rng.uniform(-0.2, 0.2)
            snpid = f"{chr_}:{pos_}_A_G"
            eaf = max(min(rng.random(), 0.999), 0.001)
            rows.append({"CHR": chr_, "POS": pos_, "P": pval, "SNPID": snpid, "MAF": maf, "EAF": eaf, "BETA": beta, "N": rng.randint(10000, 50000)})
        df = pd.DataFrame(rows)
        df["MLOG10P"] = -np.log10(df["P"])
        fig = plot_trumpet(df, sig_level=0.99)
        self.assertIsNotNone(fig)

    def test_plot_trumpet_binary_with_highlight(self):
        # Trumpet plot, binary trait with cases/controls, prevalence and highlight
        rng = random.Random(987)
        rows = []
        targets = []
        for i in range(250):
            chr_ = rng.randint(1, 22)
            pos_ = rng.randint(1_000, 2_000_000)
            pval = max(min(rng.random(), 0.999999), 1e-300)
            maf = max(min(rng.random()*0.5, 0.499), 0.001)
            beta = rng.uniform(-0.3, 0.3)
            snpid = f"{chr_}:{pos_}_A_G"
            if i < 2:
                targets.append(snpid)
            eaf = max(min(rng.random(), 0.999), 0.001)
            rows.append({"CHR": chr_, "POS": pos_, "P": pval, "SNPID": snpid, "MAF": maf, "EAF": eaf, "BETA": beta, "N": rng.randint(5000, 30000)})
        df = pd.DataFrame(rows)
        df["MLOG10P"] = -np.log10(df["P"])
        fig = plot_trumpet(
            df,
            binary=True,
            n_case=2000,
            n_control=18000,
            prevalence=0.1,
            sig_level=0.99,
            highlight=targets,
            highlight_window_kb=200,
        )
        self.assertIsNotNone(fig)

    def test_plot_daf_threshold_and_regression(self):
        # Test allele frequency comparison with threshold and regression
        rng = random.Random(456)
        rows = []
        for i in range(300):
            chr_ = rng.randint(1, 22)
            pos_ = rng.randint(1_000, 2_000_000)
            snpid = f"{chr_}:{pos_}_A_G"
            eaf = rng.random()
            raf = rng.random()
            rows.append({"SNPID": snpid, "EAF": eaf, "RAF": raf, "EA": "A", "NEA": "G"})
        df = pd.DataFrame(rows)
        fig = plot_af_comparison(daf_table(df), x="RAF", y="EAF", xlabel="RAF", ylabel="EAF", threshold=0.2)
        self.assertIsNotNone(fig)
        self.assertGreaterEqual(len(fig.axes), 1)

    def test_sumstats_basic_check_and_status(self):
        # Sumstats.basic_check and its status record
        rows = []
        rng = random.Random(2025)
        for i in range(200):
            chr_ = rng.randint(1, 22)
            pos_ = rng.randint(1_000, 2_000_000)
            pval = max(min(rng.random(), 0.999999), 1e-300)
            snpid = f"{chr_}:{pos_}_A_G"
            rows.append({"CHR": chr_, "POS": pos_, "P": pval, "SNPID": snpid, "EA": "A", "NEA": "G"})
        df = pd.DataFrame(rows)

        from gwaslab_agent.sumstats.sumstats import Sumstats
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)
        gl.basic_check(remove_dup=True, verbose=False)
        status = gl.check_sumstats_qc_status()
        self.assertIn("basic_check", status)
        self.assertTrue(status["basic_check"].get("performed", False))

    def test_sumstats_plot_mqq_method(self):
        # plot_mqq called through a Sumstats object
        rows = []
        rng = random.Random(2026)
        for i in range(150):
            chr_ = rng.randint(1, 22)
            pos_ = rng.randint(1_000, 2_000_000)
            pval = max(min(rng.random(), 0.999999), 1e-300)
            snpid = f"{chr_}:{pos_}_A_G"
            rows.append({"CHR": chr_, "POS": pos_, "P": pval, "SNPID": snpid})
        df = pd.DataFrame(rows)

        from gwaslab_agent.sumstats.sumstats import Sumstats
        gl = Sumstats(sumstats=df, chrom="CHR", pos="POS", p="P", snpid="SNPID", verbose=False)
        fig = gl.plot_mqq(verbose=False)
        self.assertEqual(len(fig.axes), 2)

    def test_sumstats_multi_plot_miami_highlight_pinpoint(self):
        # SumstatsMulti.plot_miami with per-study highlights
        rng = random.Random(2027)
        rows = []
        for i in range(220):
            chr_ = rng.randint(1, 22)
            pos_ = rng.randint(1_000, 2_000_000)
            pval1 = max(min(rng.random(), 0.999999), 1e-300)
            pval2 = max(min(rng.random(), 0.999999), 1e-300)
            snpid = f"{chr_}:{pos_}_A_G"
            rows.append({"CHR": chr_, "POS": pos_, "P": pval1, "SNPID": snpid, "EA": "A", "NEA": "G"})
        df1 = pd.DataFrame(rows)
        df2 = df1.copy()
        df2["P"] = df2["P"].sample(frac=1.0, random_state=2027).values

        from gwaslab_agent.sumstats.sumstats import Sumstats
        from gwaslab_agent.sumstats.multi import SumstatsMulti

        gl1 = Sumstats(sumstats=df1, chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", study="STUDY1", verbose=False)
        gl2 = Sumstats(sumstats=df2, chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", study="STUDY2", verbose=False)

        pair = SumstatsMulti([gl1, gl2], verbose=False)
        targets = [df1.iloc[0]["SNPID"], df1.iloc[1]["SNPID"]]
        fig = pair.plot_miami(
            per_study={pair.names[0]: {"highlight": targets}},
            highlight_window_kb=500,
            style_overrides={"figure.width": "double", "save.dpi": 300},
            verbose=False,
        )
        self.assertEqual(len(fig.axes), 2)


if __name__ == "__main__":
    unittest.main()
