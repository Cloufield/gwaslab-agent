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


def test_tab_wins_over_a_comma_inside_every_row():
    from gwaslab_agent.io.sumstats.detect import sniff_delimiter

    sample = "CHR\tRSID\tNEA,EA\tP\n1\trs1\tC,T\t0.3\n1\trs2\tA,G\t0.01\n"
    assert sniff_delimiter(sample) == "\t"
    assert sniff_delimiter("CHR,POS,P\n1,10,0.1\n1,20,0.2\n") == ","
