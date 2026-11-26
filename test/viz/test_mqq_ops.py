"""Sumstats ops plot_manhattan / plot_qq / plot_mqq / plot_snp_density (v5 signatures)."""

import os
import random
import sys
import tempfile
import unittest

import matplotlib
matplotlib.use("Agg")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import numpy as np
import pandas as pd

import gwaslab_agent
from gwaslab_agent.common.errors import InputError, UsageError


def make_sumstats(n=500, with_eaf=True, with_density=False):
    rng = random.Random(42)
    rows = []
    for _ in range(n):
        chr_ = rng.randint(1, 22)
        pos_ = rng.randint(1_000, 2_000_000)
        pval = max(min(rng.random(), 0.999999), 1e-300)
        row = {"CHR": chr_, "POS": pos_, "P": pval, "SNPID": f"{chr_}:{pos_}_A_G"}
        if with_eaf:
            row["EAF"] = rng.random()
        if with_density:
            row["DENSITY"] = rng.random() * 10
        rows.append(row)
    df = pd.DataFrame(rows)
    df.loc[:4, "P"] = [1e-20, 1e-12, 1e-9, 1e-30, 1e-15]
    return df


class TestGenomeWidePlotOps(unittest.TestCase):
    def setUp(self):
        self.df = make_sumstats(n=300, with_eaf=True, with_density=True)
        self.sumstats = gwaslab_agent.Sumstats(sumstats=self.df, snpid="SNPID", chrom="CHR", pos="POS", p="P",
                                         eaf="EAF", build="19", verbose=False)

    def test_manhattan_basic(self):
        fig = self.sumstats.plot_manhattan(verbose=False)
        self.assertEqual(len(fig.axes), 1)

    def test_mqq_has_two_axes(self):
        fig = self.sumstats.plot_mqq(verbose=False)
        self.assertEqual(len(fig.axes), 2)
        self.assertEqual(fig.axes[0].get_ylim(), fig.axes[1].get_ylim())

    def test_qq_basic_and_stratified(self):
        self.assertEqual(len(self.sumstats.plot_qq(verbose=False).axes), 1)
        fig = self.sumstats.plot_qq(stratified=True, verbose=False)
        self.assertEqual([a.get_gid() for a in fig.axes[0].artists], ["gl-key:maf"])

    def test_snp_density(self):
        fig = self.sumstats.plot_snp_density(verbose=False)
        self.assertEqual(len(fig.axes), 1)

    def test_highlight(self):
        target = self.df.iloc[0]["SNPID"]
        fig = self.sumstats.plot_manhattan(highlight=[target], highlight_window_kb=100, verbose=False)
        self.assertEqual(len(fig.axes[0].collections), 2)  # scatter + highlight

    def test_ylim_style_key(self):
        fig = self.sumstats.plot_manhattan(verbose=False, style_overrides={"axes.ylim": [0, 5]})
        self.assertEqual(fig.axes[0].get_ylim(), (0.0, 5.0))

    def test_suggestive_line(self):
        fig = self.sumstats.plot_manhattan(sig_level=1e-6, suggestive_level=1e-5, verbose=False)
        self.assertEqual(len(fig.axes[0].lines), 2)

    def test_mlog10p_used_when_present(self):
        df = self.df.copy()
        df["MLOG10P"] = -np.log10(df["P"].clip(lower=1e-300))
        df.loc[0, "MLOG10P"] = 40.0
        ss = gwaslab_agent.Sumstats(sumstats=df, snpid="SNPID", chrom="CHR", pos="POS", p="P", mlog10p="MLOG10P",
                              build="19", verbose=False)
        fig = ss.plot_manhattan(verbose=False)
        self.assertGreater(fig.axes[0].get_ylim()[1], 40)

    def test_anno_column_labels_leads(self):
        df = self.df.copy()
        df["Annotation"] = [f"ANN{i}" for i in range(len(df))]
        ss = gwaslab_agent.Sumstats(sumstats=df, snpid="SNPID", chrom="CHR", pos="POS", p="P", build="19", verbose=False)
        ss.data["Annotation"] = df["Annotation"].to_numpy()
        fig = ss.plot_manhattan(anno="Annotation", verbose=False)
        texts = [t.get_text() for t in fig.axes[0].texts]
        self.assertTrue(texts and all(t.startswith("ANN") for t in texts))

    def test_anno_missing_column(self):
        with self.assertRaises(InputError):
            self.sumstats.plot_manhattan(anno="NOT_A_COLUMN", verbose=False)

    def test_unknown_style_key(self):
        with self.assertRaises(UsageError):
            self.sumstats.plot_manhattan(verbose=False, style_overrides={"ylim": [0, 5]})

    def test_save_formats(self):
        """Each extension writes that format; PNG at save.dpi (600 by default, or the override)."""
        from PIL import Image

        magic = {"png": b"\x89PNG\r\n\x1a\n", "pdf": b"%PDF-", "svg": b"<?xml"}
        with tempfile.TemporaryDirectory() as d:
            for ext in ("png", "pdf", "svg"):
                out = os.path.join(d, f"m.{ext}")
                self.sumstats.plot_manhattan(out=out, verbose=False)
                with open(out, "rb") as f:
                    self.assertEqual(f.read(len(magic[ext])), magic[ext], ext)
            for dpi, name in ((600, "m.png"), (150, "m150.png")):
                out = os.path.join(d, name)
                overrides = {} if dpi == 600 else {"save.dpi": dpi}
                self.sumstats.plot_manhattan(out=out, verbose=False, style_overrides=overrides)
                with Image.open(out) as im:
                    self.assertEqual([round(v) for v in im.info["dpi"]], [dpi, dpi])

    def test_data_unchanged(self):
        before = self.sumstats.data.copy()
        self.sumstats.plot_mqq(anno="SNPID", verbose=False)
        pd.testing.assert_frame_equal(before, self.sumstats.data)


if __name__ == "__main__":
    unittest.main()
