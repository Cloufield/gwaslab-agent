"""Loading files split by chromosome (``chr@``) or matched by a glob (AGENT_FEEDBACK A3, A4)."""

from __future__ import annotations

import pandas as pd
import pytest

import gwaslab_agent as gl


def _write_split(folder, name="t2d_chr@.tsv"):
    for c in (1, 2, 3):
        pd.DataFrame({"SNPID": [f"{c}:{p}:A:G" for p in (100, 200)], "CHR": [c, c], "POS": [100, 200],
                      "EA": ["G", "G"], "NEA": ["A", "A"], "BETA": [0.1, 0.2], "SE": [0.01, 0.01],
                      "P": [1e-3, 1e-4]}).to_csv(folder / name.replace("@", str(c)), sep="\t", index=False)
    (folder / name.replace("@", "1").__add__(".tbi")).write_text("not a table")  # must not be matched
    return name


def test_bare_file_name_uses_the_current_directory(tmp_path, monkeypatch):
    name = _write_split(tmp_path)
    monkeypatch.chdir(tmp_path)
    ss = gl.load(name, fmt="gwaslab", verbose=False)
    assert sorted(ss.data["CHR"].unique().tolist()) == [1, 2, 3] and len(ss.data) == 6


def test_no_matching_file_is_a_clear_error(tmp_path):
    with pytest.raises(Exception, match="No files match pattern"):
        gl.load(str(tmp_path / "none_chr@.tsv"), fmt="gwaslab", verbose=False)


def test_chrom_pat_filters_split_files(tmp_path):
    name = _write_split(tmp_path)
    ss = gl.load(str(tmp_path / name), fmt="gwaslab", chrom_pat="2", verbose=False)
    assert ss.data["CHR"].unique().tolist() == [2] and len(ss.data) == 2


def test_snpid_pat_filters_split_files(tmp_path):
    name = _write_split(tmp_path)
    ss = gl.load(str(tmp_path / name), fmt="gwaslab", snpid_pat="^3:", verbose=False)
    assert ss.data["SNPID"].astype(str).tolist() == ["3:100:A:G", "3:200:A:G"]
