"""Only an "@" in the file name is a per-chromosome pattern; one in a directory name is literal."""

import pandas as pd
import pytest

from gwaslab_agent import io
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.sumstats.format_config import _load_format_config
from gwaslab_agent.io.sumstats.read_table import _process_inpath_and_load_header

ROWS = {
    "1": pd.DataFrame({"SNPID": ["1:100:A:G", "1:200:C:T"], "CHR": [1, 1], "POS": [100, 200],
                       "EA": ["G", "T"], "NEA": ["A", "C"], "BETA": [0.1, -0.2], "SE": [0.01, 0.02],
                       "P": [1e-5, 0.3]}),
    "2": pd.DataFrame({"SNPID": ["2:300:G:A"], "CHR": [2], "POS": [300], "EA": ["A"], "NEA": ["G"],
                       "BETA": [0.5], "SE": [0.1], "P": [2e-8]}),
}


@pytest.fixture
def at_folder(tmp_path):
    folder = tmp_path / "a@b"
    folder.mkdir()
    return folder


def test_plain_file_in_folder_with_at_loads_as_one_file(at_folder):
    path = at_folder / "plain.tsv"
    ROWS["1"].to_csv(path, sep="\t", index=False)
    cols, files, chroms = _process_inpath_and_load_header(str(path), {}, {"sep": "\t"}, Log(verbose=False))
    assert (files, chroms) == (None, None)
    assert list(cols) == list(ROWS["1"].columns)
    data = io.read_sumstats(str(path), format="gwaslab").data
    assert data["POS"].tolist() == [100, 200]
    assert data["BETA"].tolist() == [0.1, -0.2]


def test_chromosome_pattern_in_folder_with_at_splits_by_file_name(at_folder):
    for chrom, frame in ROWS.items():
        frame.to_csv(at_folder / f"chr{chrom}.tsv", sep="\t", index=False)
    (at_folder / "chr1.tsv.tbi").write_text("")  # must not match: the whole name is matched
    pattern = str(at_folder / "chr@.tsv")
    _, files, chroms = _process_inpath_and_load_header(pattern, {}, {"sep": "\t"}, Log(verbose=False))
    assert chroms == ["1", "2"]
    assert files == [str(at_folder / "chr1.tsv"), str(at_folder / "chr2.tsv")]
    data = io.read_sumstats(pattern, format="gwaslab").data
    assert sorted(data["POS"].tolist()) == [100, 200, 300]


def test_auto_separator_detection_reads_first_chromosome_file(at_folder):
    # the "@" pattern is resolved in the folder named "a@b"; chr1.tsv.tbi is not a match
    (at_folder / "chr1.tsv.tbi").write_text("binary;index;not;a;table\n")
    ROWS["1"].to_csv(at_folder / "chr1.tsv", sep=",", index=False)
    _, _, readargs, _ = _load_format_config(fmt="auto", readargs={}, other=[], log=Log(verbose=False),
                                            sumstats_path=str(at_folder / "chr@.tsv"))
    assert readargs["sep"] == ","
