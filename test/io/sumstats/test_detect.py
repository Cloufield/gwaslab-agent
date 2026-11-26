"""Inspect compressed study input before resolving column mappings."""

import gzip

from gwaslab_agent.io.sumstats.detect import read_header_and_rows


def test_csv_header_in_gzip(tmp_path):
    path = tmp_path / "sumstats.csv.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("SNPID,P\nrs1,0.1\n")
    header, rows, metadata = read_header_and_rows(path)
    assert header == ["SNPID", "P"] and rows == [["rs1", "0.1"]]
    assert metadata["delimiter"] == ","
