"""LDSC LD score file writer."""

from __future__ import annotations

import gzip

import numpy as np
import pandas as pd

from gwaslab_agent.extension.ldsc import ldsc_parse
from gwaslab_agent.io.formats.ldscore import ldscore_prefix, write_ldscore_files


def test_ldscore_prefix():
    assert ldscore_prefix("ref/eas.", "7") == "ref/eas.7"
    assert ldscore_prefix("ref/eas.@.baseline", "7") == "ref/eas.7.baseline"
    assert ldscore_prefix("dir@x/eas.", "7") == "dir@x/eas.7"


def test_write_ldscore_files_layout_and_read_back(tmp_path):
    scores = pd.DataFrame({"CHR": ["7", "7", "7"], "SNP": ["rs1", "rs2", "rs3"], "BP": [10, 20, 30],
                           "codingL2": [1.23456, -0.0004, 12.0], "scoreL2": [0.5, 0.25, 2 / 3]})
    paths = write_ldscore_files(scores, [2, 0.75], [1, 0.5], str(tmp_path / "sub" / "panel.7"))
    with gzip.open(paths["ldscore"], "rt") as handle:
        assert handle.read().splitlines() == [
            "CHR\tSNP\tBP\tcodingL2\tscoreL2",
            "7\trs1\t10\t1.235\t0.500",
            "7\trs2\t20\t-0.000\t0.250",
            "7\trs3\t30\t12.000\t0.667",
        ]
    assert paths["M"].read_text() == "2\t0.75\n"
    assert paths["M_5_50"].read_text() == "1\t0.5\n"
    back = ldsc_parse.ldscore(str(tmp_path / "sub" / "panel."), 22)
    assert list(back["SNP"]) == ["rs1", "rs2", "rs3"]
    assert np.allclose(ldsc_parse.M(str(tmp_path / "sub" / "panel."), 22, common=True), [1, 0.5])
