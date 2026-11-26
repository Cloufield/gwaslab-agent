"""MAGMA runner: written temp files and failure handling (fake magma executable)."""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.analysis.magma import _run_magma
from gwaslab_agent.common.errors import OpError
from gwaslab_agent.common.log import Log


def _fake(tmp_path, code):
    exe = tmp_path / "magma"
    exe.write_text(f'#!/bin/sh\necho "$@" >> "{tmp_path}/calls.txt"\nexit {code}\n')
    exe.chmod(0o755)
    return str(exe)


def _sumstats():
    return pd.DataFrame({"rsID": ["rs1", "rs2", "rs3", "rs4"], "CHR": [1, 1, 1, 2], "POS": [100, 200, 300, 400],
                         "P": [0.1, 0.2, np.nan, 0.4], "N": [100, 100, 100, 100],
                         "INFO": [np.nan, np.nan, np.nan, np.nan]})


def test_dropna_only_on_written_columns(tmp_path):
    out = _run_magma(_sumstats(), magma=_fake(tmp_path, 0), exclude_hla=False, out_dir=str(tmp_path),
                     delete=False, ref="ref", gene_loc="genes.loc", build="19", log=Log(verbose=False))
    loc = pd.read_csv(tmp_path / "Study1.rsid.chr.pos.tsv", sep="\t")
    pval = pd.read_csv(tmp_path / "Study1.rsid.p.n.tsv", sep="\t")
    # the all-NA INFO column removes nothing; the missing P drops rs3 from the P file only
    assert loc.to_dict("list") == {"SNP": ["rs1", "rs2", "rs3", "rs4"], "CHR": [1, 1, 1, 2],
                                   "POS": [100, 200, 300, 400]}
    assert pval.to_dict("list") == {"SNP": ["rs1", "rs2", "rs4"], "P": [0.1, 0.2, 0.4], "N": [100, 100, 100]}
    assert out["genes_out"] == os.path.join(str(tmp_path), "Study1") + ".genes.out"
    calls = (tmp_path / "calls.txt").read_text().splitlines()
    assert len(calls) == 2 and calls[0].startswith("--annotate window=35,10")


def test_failed_magma_raises_and_stops(tmp_path):
    with pytest.raises(OpError, match="MAGMA failed \\(exit code 3\\)"):
        _run_magma(_sumstats(), magma=_fake(tmp_path, 3), exclude_hla=False, out_dir=str(tmp_path),
                   ref="ref", gene_loc="genes.loc", set_annot="sets.txt", build="19", log=Log(verbose=False))
    # set -e: the first failing step stops the script
    assert len((tmp_path / "calls.txt").read_text().splitlines()) == 1
