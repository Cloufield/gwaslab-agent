"""overwrite modes of assign_rsid and the harmonize rsID step.

harmonize applies ``overwrite`` once to existing rsIDs, then fills missing values.
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from gwaslab_agent.sumstats.sumstats import Sumstats
from gwaslab_agent.common.log import Log
from gwaslab_agent.harmonize.harmonize import _prepare_rsid_overwrite
from gwaslab_agent.schema.status import from_legacy


STATUS_OK = int(from_legacy(9980000)[0])   # coords_ok
STATUS_BAD = int(from_legacy(9981000)[0])  # CHR/POS not valid


def _fixture_df():
    # A: user rsID, in TSV and VCF
    # B: user rsID, VCF only
    # C: empty, in TSV
    # D: empty, VCF only
    # E: valid rsID, bad STATUS, SNPID in TSV
    return pd.DataFrame(
        {
            "SNPID": ["1:100:A:G", "1:200:A:G", "1:300:A:G", "1:400:A:G", "1:500:A:G"],
            "CHR": [1, 1, 1, 1, 1],
            "POS": [100, 200, 300, 400, 500],
            "NEA": ["A", "A", "A", "A", "A"],
            "EA": ["G", "G", "G", "G", "G"],
            "STATUS": [STATUS_OK, STATUS_OK, STATUS_OK, STATUS_OK, STATUS_BAD],
            "rsID": pd.Series(
                ["rs_user_A", "rs_user_B", pd.NA, pd.NA, "rs_keep_E"],
                dtype="string",
            ),
        }
    )


def _write_lookup(path):
    # lookup table built from a VCF: CHR, POS, REF, ALT, rsID
    pd.DataFrame(
        {
            "CHR": [1, 1, 1, 1, 1],
            "POS": [100, 200, 300, 400, 500],
            "REF": ["A"] * 5,
            "ALT": ["G"] * 5,
            "rsID": ["rs_ref_A", "rs_ref_B", "rs_ref_C", "rs_ref_D", "rs_ref_E"],
        }
    ).to_csv(path, sep="\t", index=False)


class TestPrepareRsidOverwrite(unittest.TestCase):
    def test_all_clears_status_ok_only(self):
        df = _fixture_df()
        out = _prepare_rsid_overwrite(df.copy(), overwrite="all", log=Log())
        self.assertTrue(pd.isna(out.loc[0, "rsID"]))
        self.assertTrue(pd.isna(out.loc[1, "rsID"]))
        self.assertEqual(out.loc[4, "rsID"], "rs_keep_E")

    def test_empty_does_not_clear(self):
        df = _fixture_df()
        out = _prepare_rsid_overwrite(df.copy(), overwrite="empty", log=Log())
        self.assertEqual(out.loc[0, "rsID"], "rs_user_A")
        self.assertTrue(pd.isna(out.loc[2, "rsID"]))

    def test_invalid_string_raises(self):
        with self.assertRaises(ValueError):
            _prepare_rsid_overwrite(_fixture_df(), overwrite="nope", log=Log())


class TestAssignRsidOverwrite(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.NamedTemporaryFile(delete=False, suffix=".lookup.tsv")
        self.tmp.close()
        _write_lookup(self.tmp.name)

    def tearDown(self):
        try:
            os.remove(self.tmp.name)
        except OSError:
            pass

    def _run(self, overwrite):
        raw = _fixture_df()
        ss = Sumstats(raw, fmt="gwaslab", verbose=False)
        ss["STATUS"] = raw["STATUS"].to_numpy()
        ss.assign_rsid(lookup_path=Path(self.tmp.name), overwrite=overwrite, verbose=False)
        return ss

    def test_empty_fills_missing_only(self):
        out = self._run("empty").data
        self.assertEqual(out.loc[0, "rsID"], "rs_user_A")
        self.assertEqual(out.loc[2, "rsID"], "rs_ref_C")
        self.assertEqual(out.loc[3, "rsID"], "rs_ref_D")
        self.assertEqual(out.loc[4, "rsID"], "rs_keep_E")

    def test_all_overwrites_status_ok_only(self):
        ss = self._run("all")
        out = ss.data
        self.assertEqual(out.loc[0, "rsID"], "rs_ref_A")
        self.assertEqual(out.loc[1, "rsID"], "rs_ref_B")
        self.assertEqual(out.loc[4, "rsID"], "rs_keep_E")
        self.assertEqual(ss.meta["gwaslab"]["references"]["ref_rsid_tsv"], self.tmp.name)


class TestHarmonizeOverwrite(unittest.TestCase):
    def test_assign_receives_empty_after_prepare(self):
        ss = Sumstats(_fixture_df(), fmt="gwaslab", verbose=False)
        ss["STATUS"] = _fixture_df()["STATUS"].to_numpy()
        captured = {}

        def _fake_assign_rsid(sumstats, **kwargs):
            captured["overwrite"] = kwargs.get("overwrite")
            captured["rsID"] = sumstats["rsID"].copy()
            return sumstats

        with patch("gwaslab_agent.harmonize.assign_rsid._assign_rsid", side_effect=_fake_assign_rsid):
            ss.harmonize(
                basic_check=False,
                ref_rsid_vcf=Path("dummy.vcf.gz"),
                overwrite="all",
                verbose=False,
            )
        self.assertEqual(captured.get("overwrite"), "empty")
        self.assertTrue(pd.isna(captured["rsID"].loc[0]))
        self.assertEqual(captured["rsID"].loc[4], "rs_keep_E")


if __name__ == "__main__":
    unittest.main()
