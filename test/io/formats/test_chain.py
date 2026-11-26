"""Chain metadata preserves both sides of the coordinate mapping."""

import gzip

from gwaslab_agent.io.formats.chain import read_chain_sequence_names


def test_both_chain_labels_are_preserved(tmp_path):
    path = tmp_path / "test.chain.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("chain 100 chr1 1000 + 0 10 1 990 + 2 12 1\n10\n")
    assert read_chain_sequence_names(path) == [("chr1", "1")]
