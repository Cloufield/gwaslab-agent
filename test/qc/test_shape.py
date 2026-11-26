"""qc functions in the §5.3 shape: strip_snpid fix, fill_data EAF from MAF, no input mutation."""
import os
import unittest

import numpy as np
import pandas as pd

from gwaslab_agent.common.log import Log
from gwaslab_agent.qc.fill import fill_data
from gwaslab_agent.qc.fix_chr_pos import fix_chr
from gwaslab_agent.qc.sort import sort_coordinate
from gwaslab_agent.qc.fix_sumstats import strip_snpid
from gwaslab_agent.sumstats.sumstats import Sumstats

REF_VCF = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref", "1kg_eas_hg19.chr7_126253550_128253550.vcf.gz")


class TestStripSnpid(unittest.TestCase):
    def test_strip_extra_parts(self):
        df = pd.DataFrame({"SNPID": ["xx:1:100:A:G", "2:200:C:T:yy", "rs123", "3:300:G:A"]})
        out = strip_snpid(df, log=Log())
        self.assertEqual(list(out["SNPID"]), ["1:100:A:G", "2:200:C:T", "rs123", "3:300:G:A"])
        # input untouched
        self.assertEqual(df["SNPID"].iloc[0], "xx:1:100:A:G")

    def test_strip_snpid_op(self):
        df = pd.DataFrame({"SNPID": ["xx:1:100:A:G", "rs1"], "CHR": [1, 1], "POS": [100, 200],
                           "EA": ["G", "C"], "NEA": ["A", "T"], "P": [0.1, 0.2]})
        gl = Sumstats(df, snpid="SNPID", chrom="CHR", pos="POS", ea="EA", nea="NEA", p="P", verbose=False)
        self.assertIs(gl.strip_snpid(verbose=False), gl)
        self.assertEqual(list(gl.data["SNPID"].astype(str)), ["1:100:A:G", "rs1"])


class TestNoMutation(unittest.TestCase):
    def test_fix_chr_and_sort_do_not_mutate(self):
        df = pd.DataFrame({"CHR": ["chr2", "chr1"], "POS": [5, 10], "STATUS": [9999999, 9999999]})
        before = df.copy()
        out = fix_chr(df, log=Log())
        out = sort_coordinate(out, log=Log())
        pd.testing.assert_frame_equal(df, before)
        self.assertEqual(list(out["CHR"]), [1, 2])


class TestFillEaf(unittest.TestCase):
    def test_fill_eaf_from_maf(self):
        # ref: 126254693 A>G AF=0.628 ; 126257181 A>G AF=0.156
        df = pd.DataFrame({
            "CHR": [7, 7, 7, 7],
            "POS": [126254693, 126254693, 126257181, 1],
            "EA": ["G", "A", "G", "A"],
            "NEA": ["A", "G", "A", "C"],
            "MAF": [0.37, 0.37, 0.16, 0.2],
        })
        out = fill_data(df, cols=["EAF"], ref_path=REF_VCF, log=Log())
        self.assertNotIn("EAF", df.columns)
        np.testing.assert_allclose(out["EAF"].iloc[:3].to_numpy(), [0.63, 0.37, 0.16])
        self.assertTrue(np.isnan(out["EAF"].iloc[3]))

    def test_fill_eaf_without_ref_raises(self):
        """EAF needs a reference: no ref_path is a UsageError, no MAF an InputError (was a silent no-op)."""
        from gwaslab_agent.common.errors import InputError, UsageError

        df = pd.DataFrame({"CHR": [7], "POS": [126254693], "EA": ["G"], "NEA": ["A"], "MAF": [0.37]})
        with self.assertRaises(UsageError):
            fill_data(df, cols=["EAF"], log=Log())
        with self.assertRaises(InputError):
            fill_data(df.drop(columns=["MAF"]), cols=["EAF"], ref_path=REF_VCF, log=Log())
        self.assertNotIn("EAF", df.columns)


if __name__ == "__main__":
    unittest.main()
