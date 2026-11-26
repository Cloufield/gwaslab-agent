"""Check the publication boundary for LD inputs."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.analysis import finemap_inputs
from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
from gwaslab_agent.common.log import Log


def test_failed_publication_leaves_previous_ld_export_readable(tmp_path, monkeypatch):
    stats = pd.DataFrame({"SNPID": ["rs1", "rs2"], "CHR": 1, "POS": [101, 103], "EA": "G", "NEA": "A"})
    columns = ["SNPID", "STUDY", "SNPID_LIST", "LOCUS_SUMSTATS", "LD_R_MATRIX", "LD_STATISTIC", "LD_ALLELE_CODING"]
    log = Log(verbose=False)

    def export(matrix):
        inputs = [({"SNPID": "rs1", "STUDY": "study"}, stats, matrix, None, "")]
        return finemap_inputs.write_ld_filelist(inputs, out=tmp_path, label="study", window_kb=1000,
                                                statistic="r", columns=columns,
                                                filelist_name=lambda table: "study.filelist", log=log)[0]

    signed = np.array([[1, -.4], [-.4, 1]])
    first = export(signed)
    previous_files = set(tmp_path.rglob("*"))

    def fail(files):
        (staged, target), = files
        assert Path(first) == target
        row = read_ld_filelist(staged).iloc[0]
        np.testing.assert_allclose(read_locus_ld(row, staged, log=log).matrix, signed**2)
        raise OSError("publication failed")

    monkeypatch.setattr(finemap_inputs, "publish_new_files", fail)
    with pytest.raises(OSError, match="publication failed"):
        export(signed**2)
    assert set(tmp_path.rglob("*")) == previous_files
    row = read_ld_filelist(first).iloc[0]
    np.testing.assert_allclose(read_locus_ld(row, first, log=log).matrix, signed)
