"""Probe format metadata without reading a complete feature table."""

from gwaslab_agent.io.formats.contigs import contig_format, read_contigs


def test_bed_track_header_and_bounded_sampling(tmp_path):
    path = tmp_path / "region.bed"
    path.write_text("track name=example\nchr1\t0\t1\nchr2\t2\t3\n")
    assert read_contigs(path, contig_format(path), limit=1) == ["chr1"]
