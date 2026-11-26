"""build_fasta_records and load_and_build_fasta_records agree on empty input."""

import numpy as np

from gwaslab_agent.io.formats.fasta import build_fasta_records, load_and_build_fasta_records


def test_build_fasta_records_empty_matches_loader(tmp_path):
    record, starts, lengths = build_fasta_records({})
    assert record.dtype == np.uint8 and record.size == 0
    assert starts == {} and lengths == {}
    record, starts, lengths = build_fasta_records({}, pos_as_dict=False)
    assert record.size == 0 and starts.size == 0 and lengths.size == 0

    fasta = tmp_path / "r.fa"
    fasta.write_text(">1\nACGT\n")
    loaded = load_and_build_fasta_records(str(fasta), set(), set(), pos_as_dict=False)
    for built, expected in zip(build_fasta_records({}, pos_as_dict=False), loaded):
        assert built.dtype == expected.dtype and built.size == expected.size == 0
