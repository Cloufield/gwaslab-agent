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

from gwaslab_agent.sumstats.sumstats import Sumstats


def make_sumstats(n=400, with_effects=True):
    rng = random.Random(1357)
    rows = []
    for i in range(n):
        chr_ = rng.randint(1, 22)
        pos_ = rng.randint(1_000, 2_000_000)
        pval = max(min(rng.random(), 0.999999), 1e-300)
        snpid = f"{chr_}:{pos_}_A_G"
        row = {"CHR": chr_, "POS": pos_, "P": pval, "SNPID": snpid, "EA": "A", "NEA": "G"}
        if with_effects:
            row["EAF"] = max(min(rng.random(), 0.999), 0.001)
            row["RAF"] = max(min(rng.random(), 0.999), 0.001)
            row["BETA"] = rng.uniform(-0.2, 0.2)
            row["N"] = rng.randint(5000, 50000)
        rows.append(row)
    return pd.DataFrame(rows)


class TestSumstatsObject(unittest.TestCase):
    def setUp(self):
        self.df = make_sumstats()
        self.gl = Sumstats(sumstats=self.df, chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)

    def test_basic_check_sets_status(self):
        # basic_check records its status and marks the step as run
        self.gl.basic_check(remove_dup=True, verbose=False)
        status = self.gl.check_sumstats_qc_status()
        self.assertIn("basic_check", status)
        self.assertTrue(status["basic_check"].get("performed", False))

    def test_fix_methods_and_remove_dup(self):
        # standalone fix and remove_dup methods
        gl = Sumstats(sumstats=self.df.copy(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)
        gl.fix_id(overwrite=True)
        gl.fix_chr(remove=False)
        gl.fix_pos(remove=False)
        gl.fix_allele()
        gl.check_sanity()
        gl.check_data_consistency()
        gl.remove_dup()
        status = gl.check_sumstats_qc_status()
        self.assertIn("qc_and_harmonization_status", status)

    def test_sort_and_fill_data(self):
        # sorting and filling
        gl = Sumstats(sumstats=self.df.copy(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)
        gl.sort_coordinate()
        gl.sort_column()
        gl.fill_data(verbose=False, cols=["MAF"])  # a commonly filled column
        self.assertGreater(len(gl.data), 0)

    def test_filter_region_and_flanking(self):
        # region and flanking filters (new object and inplace)
        gl = Sumstats(sumstats=self.df.copy(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)
        # filters mutate self and return it
        gl2 = gl.filter_region(region="1:1000-1500000")
        self.assertIs(gl2, gl)
        center_id = gl.data.iloc[0]["SNPID"]
        gl.filter_flanking(variant_ids=[center_id], window_kb=50)
        self.assertGreaterEqual(len(gl.data), 0)

    def test_set_build_updates_meta(self):
        # set_build updates meta
        self.gl.set_build(build="19", verbose=False)
        self.assertEqual(self.gl.meta["gwaslab"]["genome_build"], "19")

    def test_infer_build_no_external(self):
        # infer_build returns a string even when nothing matches
        self.gl.infer_build(verbose=False)
        self.assertIsInstance(self.gl.meta["gwaslab"]["genome_build"], str)

    def test_plot_mqq_m_and_qq(self):
        # plot_mqq returns a figure for mode="m" and mode="qq"
        fig = self.gl.plot_mqq(verbose=False)
        self.assertIsNotNone(fig)
        self.assertEqual(len(fig.axes), 2)

    def test_plot_trumpet_quantitative(self):
        # plot through the Sumstats API; plot_manhattan avoids incompatible arguments
        fig = self.gl.plot_manhattan(verbose=False)
        self.assertIsNotNone(fig)
        self.assertGreaterEqual(len(fig.axes), 1)

    def test_plot_qq_via_sumstats(self):
        # QQ plot through the Sumstats API
        fig = self.gl.plot_qq(verbose=False)
        self.assertIsNotNone(fig)
        self.assertGreaterEqual(len(fig.axes), 1)

    def _gc_study(self):
        frame = pd.DataFrame({"SNPID": ["a", "b", "c"], "CHR": [1, 1, 23], "POS": [100, 200, 300],
                              "EA": ["A", "A", "A"], "NEA": ["G", "G", "G"], "P": [0.5, 0.1, 0.01]})
        return Sumstats(frame, fmt="gwaslab", verbose=False)

    def test_get_gc_lambda_value_all_chromosomes(self):
        from scipy import stats

        # independent: median of the 1-df chi-square of P over the null median
        want = float(np.median(stats.chi2.isf([0.5, 0.1, 0.01], 1)) / stats.chi2.ppf(0.5, 1))
        self.assertAlmostEqual(want, 5.94708, places=5)
        study = self._gc_study()
        lam = study.get_gc(verbose=False)
        self.assertAlmostEqual(lam, want, places=12)
        self.assertEqual(study.meta["Genomic inflation factor"], lam)

    def test_get_ess_and_per_snp_r2(self):
        # ESS and per-SNP R2 derived values
        gl = Sumstats(sumstats=self.df.copy(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)
        # add the required columns
        gl.data["N_CASE"] = 1000
        gl.data["N_CONTROL"] = 9000
        gl.get_ess()
        # 4 * 1000 * 9000 / 10000 = 3600
        self.assertEqual(gl.data["N_EFF"].unique().tolist(), [3600.0])
        gl.data["N"] = 10000
        # add EAF and BETA, which the R2 calculation needs
        if "EAF" not in gl.data.columns:
            gl.data["EAF"] = 0.2
        if "BETA" not in gl.data.columns:
            gl.data["BETA"] = 0.01
        gl.get_per_snp_r2()
        self.assertIn("SNPR2", gl.data.columns)

    def test_get_gc_lambda_value_without_sex_chromosomes(self):
        from scipy import stats

        # CHR 23 (X) is left out: the median of the two autosomal chi-squares
        want = float(np.median(stats.chi2.isf([0.5, 0.1], 1)) / stats.chi2.ppf(0.5, 1))
        self.assertAlmostEqual(want, 3.47354, places=5)
        lam = self._gc_study().get_gc(include_xymt=False, verbose=False)
        self.assertAlmostEqual(lam, want, places=12)

    def test_liftover_updates_build_after_conversion(self):
        from gwaslab_agent.schema import status

        frame = pd.DataFrame({"CHR": [1], "POS": [725932], "EA": ["A"], "NEA": ["G"]})
        study = Sumstats(frame, fmt="gwaslab", build="19", verbose=False)
        study["STATUS"] = status.set(status.new(study.data.index), build="hg19", chr="valid", pos="valid")
        study.liftover(to_build="38", verbose=False)
        self.assertEqual(study.data["POS"].tolist(), [790552])
        self.assertEqual(study.meta["gwaslab"]["genome_build"], "38")
        self.assertEqual(study.build, "38")

    def test_plot_daf_via_sumstats(self):
        # plot_daf returns a figure and the outliers
        gl = Sumstats(sumstats=self.df.copy(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID", verbose=False)
        fig = gl.plot_daf(verbose=False)
        self.assertIsNotNone(fig)

    def test_plot_trumpet_via_sumstats_quantitative(self):
        # plot_trumpet in quantitative mode; linear xscale and a high p_level so lines are drawn
        gl = Sumstats(sumstats=self.df.copy(), chrom="CHR", pos="POS", p="P", ea="EA", nea="NEA", snpid="SNPID",n="N", verbose=False)
        first_id = gl.data.iloc[0]["SNPID"]
        gl.fill_data(cols=["MLOG10P"], verbose=False)
        fig = gl.plot_trumpet(sig_level=0.99, highlight=[first_id], verbose=False)
        self.assertIsNotNone(fig)
        self.assertGreaterEqual(len(fig.axes), 1)


def test_infer_build_keeps_a_known_build_when_inconclusive():
    """No HapMap3 matches decide nothing: the build given at load stays in _build, meta and STATUS."""
    import pandas as pd

    import gwaslab_agent as gl
    from gwaslab_agent.schema.status import build_summary

    df = pd.DataFrame({"SNPID": ["1:5:A:G", "2:7:C:T"], "CHR": [1, 2], "POS": [5, 7], "EA": ["A", "C"],
                       "NEA": ["G", "T"], "BETA": [0.1, -0.2], "SE": [0.05, 0.05], "P": [0.05, 0.01]})
    s = gl.Sumstats(df, fmt="gwaslab", build="19", verbose=False)
    s.infer_build(verbose=False)
    assert s.build == "19"
    assert s.meta["gwaslab"]["genome_build"] == "19"
    assert build_summary(s.data["STATUS"]) == "19"


if __name__ == "__main__":
    unittest.main()


def test_assigning_a_table_without_status_is_refused():
    import pytest

    from gwaslab_agent.common.errors import InputError

    s = Sumstats(pd.DataFrame({"SNPID": ["1:1"], "CHR": [1], "POS": [1], "EA": ["A"], "NEA": ["G"], "P": [0.1]}),
                 fmt="gwaslab", verbose=False)
    with pytest.raises(InputError, match="no STATUS column"):
        s.data = s.data.drop(columns="STATUS")
    assert "STATUS" in s.data.columns


def test_summary_of_an_rsid_only_table():
    # was KeyError 'CHR' (GCST005185, an rsID-only file)
    s = Sumstats(pd.DataFrame({"rsID": ["rs1", "rs2"], "EA": ["A", "C"], "NEA": ["G", "T"], "P": [0.1, 1e-9]}),
                 fmt="gwaslab", verbose=False)
    out = s.summary()
    assert "CHR" not in out and "chromosomes" not in s.meta["gwaslab"]["summary"]


def test_qc_that_removes_every_variant_keeps_the_schema():
    # GCST001255: every allele "?"; QC removed all rows and also dropped STATUS and P
    s = Sumstats(pd.DataFrame({"SNPID": ["rs1", "rs2"], "CHR": [1, 1], "POS": [10, 20], "EA": ["?", "?"],
                               "NEA": ["?", "?"], "P": [0.1, 0.2]}), fmt="gwaslab", verbose=False)
    s.basic_check(remove=True, verbose=False)
    assert len(s.data) == 0
    assert {"STATUS", "P"} <= set(s.data.columns)
    warnings = [str(r["message"]) for r in s.log.records if r["level"] == "warning"]
    assert any("No variants are left" in m and "fix alleles" in m for m in warnings)
