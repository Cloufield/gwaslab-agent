"""highlight (list of variant IDs) in plot_manhattan / plot_mqq (v5; v4 pinpoint is gone)."""

import os
import tempfile
import unittest

import numpy as np
import pandas as pd

import gwaslab_agent as gl


class TestHighlight(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(0)
        cls.df = pd.DataFrame({
            'SNPID': [f'rs{i}' for i in range(1, 101)],
            'CHR': [1] * 50 + [2] * 50,
            'POS': list(range(1, 101)),
            'EA': ['A'] * 100,
            'NEA': ['G'] * 100,
            'P': rng.uniform(0, 1, 100),
            'EAF': rng.uniform(0.1, 0.9, 100),
            'BETA': rng.normal(0, 1, 100),
            'SE': rng.uniform(0.1, 0.2, 100)
        })
        cls.sumstats = gl.Sumstats(cls.df, fmt="gwaslab", verbose=False)
        cls.sumstats.basic_check(verbose=False)

    def _highlighted(self, fig):
        colls = fig.axes[0].collections
        return 0 if len(colls) < 2 else len(colls[1].get_offsets())

    def test_highlight_list(self):
        fig = self.sumstats.plot_manhattan(highlight=["rs1", "rs60"], highlight_window_kb=0.005, verbose=False)
        # rs1 +-5 bp on chr1 (POS 1..6) and rs60 +-5 bp on chr2 (POS 55..65)
        self.assertEqual(self._highlighted(fig), 6 + 11)

    def test_highlight_unknown_id_is_ignored(self):
        fig = self.sumstats.plot_manhattan(highlight=["not_there"], verbose=False)
        self.assertEqual(self._highlighted(fig), 0)

    def test_highlight_mqq_saved(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "mqq.png")
            self.sumstats.plot_mqq(highlight=["rs1", "rs2"], out=out, verbose=False)
            self.assertTrue(os.path.exists(out))


if __name__ == '__main__':
    unittest.main()
