import os
import sys
import unittest
from unittest.mock import patch

import matplotlib
matplotlib.use("Agg")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".."))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

import pandas as pd

from gwaslab_agent.sumstats.sumstats import Sumstats
from gwaslab_agent.common.log import Log
from gwaslab_agent.schema.build import _process_build

_EMPTY_GTF = pd.DataFrame(
    columns=["seqname", "start", "end", "strand", "feature", "gene_biotype", "gene_id", "gene_name"]
)
_REGION = (2, 54513738, 56513738)


def _empty_gtf(*args, **kwargs):
    gtf = _EMPTY_GTF.copy()
    if kwargs.get("if_return_path"):
        return gtf, None
    return gtf


def _region_sumstats():
    df = pd.DataFrame(
        {
            "CHR": [2, 2, 2],
            "POS": [55000000, 55500000, 56000000],
            "P": [1e-5, 1e-6, 1e-4],
            "SNPID": ["2:55000000_A_G", "2:55500000_A_G", "2:56000000_A_G"],
        }
    )
    ss = Sumstats(df, fmt="gwaslab", verbose=False)
    ss._build = "99"
    return ss


class TestFillBuild(unittest.TestCase):
    def setUp(self):
        self.ss = _region_sumstats()

    def test_process_build_maps_37_to_19(self):
        self.assertEqual(_process_build("37"), "19")


class TestPlotMqqHonorsBuild(unittest.TestCase):
    def setUp(self):
        self.ss = _region_sumstats()
        self.style = dict(
            gtf_path="default",
            rr_path=None,
            region_recombination=False,
            region_grid=False,
            region_lead_grid=False,
        )

    def _assert_gtf_build(self, mock_gtf, expected):
        mock_gtf.assert_called()
        self.assertEqual(mock_gtf.call_args.kwargs.get("build"), expected)

    def test_plot_region_build_37_reaches_get_gtf_as_19(self):
        self.ss.fill_data(cols=["MLOG10P"], verbose=False)
        with patch("gwaslab_agent.reference.gene_annotation.get_gtf", side_effect=_empty_gtf) as mock_gtf:
            self.ss.plot_region(region="2:54513738-56513738", build="37", show_recombination=False,
                                verbose=False)
        self._assert_gtf_build(mock_gtf, "19")


class TestRegionGenesUnknownBuild(unittest.TestCase):
    def test_unknown_build_warns_and_returns_none(self):
        from gwaslab_agent.sumstats.viz_data import region_genes

        log = Log()
        with patch("gwaslab_agent.reference.gene_annotation.get_gtf") as mock_gtf:
            self.assertIsNone(region_genes(_REGION, None, "99", log=log, verbose=True))
        mock_gtf.assert_not_called()
        self.assertIn("build is unknown", log.log_text)


class TestGetLeadHonorsBuild(unittest.TestCase):
    def test_get_lead_passes_call_time_build(self):
        ss = _region_sumstats()
        with patch("gwaslab_agent.ops.signals.get_lead", return_value=ss.data) as mock_sig:
            ss.get_lead(build="37")
        self.assertEqual(mock_sig.call_args.kwargs.get("build"), "37")

    def test_get_top_passes_call_time_build(self):
        ss = _region_sumstats()
        with patch("gwaslab_agent.ops.signals.get_top", return_value=ss.data) as mock_top:
            ss.get_top(build="38")
        self.assertEqual(mock_top.call_args.kwargs.get("build"), "38")


if __name__ == "__main__":
    unittest.main()
