import os
import sys
import tempfile
import unittest

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import UsageError

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
SCRIPTS_DIR = os.path.join(ROOT, "scripts")
FIXTURES_DIR = os.path.join(ROOT, "test", "fixtures")
if SRC not in sys.path:
    sys.path.insert(0, SRC)
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)
if FIXTURES_DIR not in sys.path:
    sys.path.insert(0, FIXTURES_DIR)

import gwaslab_agent as gl
from gwaslab_agent.sumstats.sumstats import Sumstats
from gwaslab_agent.viz.prepare.sankey import (
    MAF_CATEGORY_ORDER,
    _categorize_maf,
    _categorize_p,
    flow_keys,
    maf_bin_counts,
    prepare_sankey_data,
)
from gwaslab_agent.viz.plots.sankey import plot_sankey
from matplotlib.figure import Figure


def _make_fixture(n: int = 100) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    eaf = rng.uniform(0.0005, 0.5, size=n)
    p = 10 ** (-rng.uniform(4, 12, size=n))
    beta = rng.normal(0, 0.2, size=n)
    return pd.DataFrame({"EAF": eaf, "P": p, "BETA": beta})


class TestSankeyAux(unittest.TestCase):
    def test_preset_maf_bins_written_out(self):
        eaf = pd.Series([0.3, 0.7, 0.05, 0.95, 0.0500001, 0.02, 0.98, 0.01, 0.99,
                         0.005, 0.001, 0.999, 0.0005, np.nan])
        common, low, rare, ultra = MAF_CATEGORY_ORDER
        expected = [common, common, low, low, common, low, low, rare, rare,
                    rare, ultra, ultra, ultra]
        got = _categorize_maf(eaf)
        self.assertEqual(got.iloc[:-1].tolist(), expected)
        self.assertTrue(pd.isna(got.iloc[-1]))
        self.assertEqual(MAF_CATEGORY_ORDER[:2], ["Common (MAF>0.05)", "Low_frequency (0.01<MAF<=0.05)"])
        self.assertEqual(maf_bin_counts(eaf), {common: 3, low: 4, rare: 3, ultra: 3})

    def test_build_links_maf_to_p(self):
        df = _make_fixture(100)
        maf = _categorize_maf(df["EAF"])
        p_cat = _categorize_p(df["P"])
        manual = (
            pd.DataFrame({"MAF": maf, "P": p_cat})
            .dropna()
            .groupby(["MAF", "P"])
            .size()
            .reset_index(name="value")
        )

        _, links_df, _, _, _ = prepare_sankey_data(df, columns=["MAF", "P"])
        built = links_df.copy()
        built["MAF"] = built["source"].str.split("|", n=1).str[1]
        built["P"] = built["target"].str.split("|", n=1).str[1]
        built = (
            built.groupby(["MAF", "P"], as_index=False)["value"]
            .sum()
            .sort_values(["MAF", "P"])
            .reset_index(drop=True)
        )
        manual = manual.sort_values(["MAF", "P"]).reset_index(drop=True)
        pd.testing.assert_frame_equal(built, manual.astype({"value": float}), check_dtype=False)

    def test_fine_links_have_color_key(self):
        df = pd.DataFrame(
            {
                "EAF": [0.2, 0.2, 0.003, 0.003],
                "P": [1e-10, 1e-4, 1e-10, 1e-4],
                "BETA": [0.2, 0.2, 0.2, 0.2],
            }
        )
        _, links_df, _, _, _ = prepare_sankey_data(df, columns=["MAF", "P", "BETA"])
        self.assertIn("color_key", links_df.columns)
        hop1 = links_df[links_df["stage_from"] == 1]
        dup_targets = hop1.groupby(["source", "target"]).size()
        self.assertTrue((dup_targets > 1).any())

    def test_flow_keys_follow_maf_order(self):
        df = _make_fixture(50)
        _, _, _, stage_names, work = prepare_sankey_data(df, columns=["MAF", "P"])
        keys = flow_keys(stage_names, work)
        self.assertEqual(keys, [c for c in MAF_CATEGORY_ORDER if c in keys])

    def test_stacked_node_bands(self):
        df = _make_fixture(120)
        nodes_df, _, node_bands_df, _, _ = prepare_sankey_data(
            df, columns=["MAF", "P", "BETA"]
        )
        for node_id, node in nodes_df.set_index("node_id").iterrows():
            bands = node_bands_df[node_bands_df["node_id"] == node_id]
            if bands.empty:
                continue
            band_height = (bands["y1"] - bands["y0"]).sum()
            node_height = node["y1"] - node["y0"]
            self.assertAlmostEqual(band_height, node_height, places=5)

    def test_beta_bins_largest_wins(self):
        from gwaslab_agent.viz.prepare.sankey import _categorize_beta

        cats = _categorize_beta(pd.Series([0.5, 0.2, 0.07, 0.01]))
        self.assertEqual(list(cats), ["|BETA|>0.3", "|BETA|>0.1", "|BETA|>0.05", "Small"])

    def test_nodes_in_preset_order_top_down(self):
        df = _make_fixture(200)
        nodes, *_ = prepare_sankey_data(df, columns=["MAF", "P"])
        maf = nodes[nodes["stage_idx"] == 0].sort_values("y0", ascending=False)["category"].tolist()
        self.assertEqual(maf, [c for c in MAF_CATEGORY_ORDER if c in maf])

    def test_source_bands_one_per_node_in_own_colour(self):
        df = _make_fixture(200)
        for color_by in ("source", "target"):
            nodes, links, bands, _, _ = prepare_sankey_data(df, columns=["MAF", "P"], color_by=color_by)
            self.assertEqual(len(bands), len(nodes))
            own = nodes.set_index("node_id")["category"].astype(str)
            self.assertTrue((bands.set_index("node_id")["color_key"] == own.loc[bands["node_id"]].values).all())
            end = "source" if color_by == "source" else "target"
            self.assertTrue((links["color_key"] == links[end].str.split("|").str[1]).all())

    def test_semantic_colours_and_overrides(self):
        from gwaslab_agent.viz.plots.sankey import category_colours
        from gwaslab_agent.viz.themes import resolve_style

        st = resolve_style("gwaslab")
        df = _make_fixture(200)
        nodes, _, _, names, _ = prepare_sankey_data(df, columns=["MAF", "P"])
        col = category_colours(st, names, nodes, colors={"Non-significant": "#000000"})
        self.assertEqual(col[MAF_CATEGORY_ORDER[0]], st["sankey.maf_colors"][0])
        self.assertEqual(col["Non-significant"], "#000000")
        with self.assertRaises(UsageError):
            plot_sankey(df, columns=["MAF", "P"], stage_labels=["only one"])

    def test_unknown_stage_raises(self):
        df = _make_fixture(10)
        with self.assertRaisesRegex(ValueError, "Unknown stage"):
            prepare_sankey_data(df, columns=["MAF", "not_a_real_stage"])


class TestPlotSankey(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_plot_sankey_smoke(self):
        df = _make_fixture(80)
        with tempfile.TemporaryDirectory() as tmpdir:
            out = os.path.join(tmpdir, "sankey.png")
            fig = gl.plot_sankey(df, ["MAF", "P", "BETA"], out=out)
            self.assertIsInstance(fig, Figure)
            self.assertGreater(os.path.getsize(out), 0)

    def test_sumstats_method(self):
        df = _make_fixture(60)
        ss = Sumstats(
            sumstats=df,
            chrom="CHR",
            pos="POS",
            p="P",
            ea="EA",
            nea="NEA",
            snpid="SNPID",
            verbose=False,
        )
        ss.data["CHR"] = 1
        ss.data["POS"] = np.arange(1, len(ss.data) + 1)
        ss.data["EA"] = "A"
        ss.data["NEA"] = "G"
        ss.data["SNPID"] = [f"rs{i}" for i in range(len(ss.data))]

        fig = ss.plot_sankey(columns=["MAF", "P"])
        self.assertIsInstance(fig, Figure)

    def test_gl_plot_sankey_wrapper(self):
        df = _make_fixture(40)
        fig = gl.plot_sankey(df, columns=["MAF", "P"])
        self.assertIsInstance(fig, Figure)


class TestDiseaseSubtypeFixture(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_disease_subtype_sankey_example(self):
        from sankey_demo_data import (  # noqa: WPS433
            simulate_disease_subtype_sumstats,
            overall_signal_colors,
        )

        df = simulate_disease_subtype_sumstats(n_variants=500, seed=0)
        self.assertIn("overall_signal", df.columns)
        self.assertIn("subtype_signal", df.columns)
        self.assertGreater((df["overall_signal"] == "Overall GW significant").sum(), 0)

        fig = plot_sankey(
            df,
            columns=["overall_signal", "subtype_signal", "MAF"],
            style_overrides={"palette": list(overall_signal_colors().values())},
        )
        self.assertIsInstance(fig, Figure)


if __name__ == "__main__":
    unittest.main()
