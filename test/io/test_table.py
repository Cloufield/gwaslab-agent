"""Typed tables and tool exchange use the same codecs."""

import pandas as pd

from gwaslab_agent import io


def test_table_roundtrip(tmp_path):
    data = pd.DataFrame({"SNPID": ["rs1"], "P": [0.1]})
    for suffix in (".csv.gz", ".tsv", ".parquet"):
        path = tmp_path / f"sumstats{suffix}"
        assert io.write_table(data, path) == path
        pd.testing.assert_frame_equal(io.read_table(path), data)


def test_tool_parser_preserves_missing_result_row(tmp_path):
    path = tmp_path / "ldsc.log"
    path.write_text("LDSC started but produced no results\n")
    result = io.read_table(path, format="ldsc")
    assert result.loc[0, ["Filename", "h2_obs", "h2_se"]].tolist() == ["ldsc.log", "NA", "NA"]
