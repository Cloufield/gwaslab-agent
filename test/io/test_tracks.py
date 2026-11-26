"""Typed sequence and track readers share formats and genomic coordinates."""

import pandas as pd
import pytest

from gwaslab_agent import io


def test_sequence_roundtrip_and_bed_alias_query(tmp_path):
    path = tmp_path / "region.fa.gz"
    io.write_sequence(path, {"chr1": "ACGT"})
    assert list(io.open_sequence(path).read()) == [("chr1", "ACGT")]
    bed = tmp_path / "track.bed"
    bed.write_text("chr1\t0\t1\nchr1\t1\t2\n")
    table = io.open_track(bed).read(region="1:2-2")
    assert table["chromStart"].tolist() == [1]


@pytest.mark.extra("pyBigWig")
def test_bigwig_write_and_indexed_read(tmp_path):
    track = tmp_path / "track.bw"
    intervals = pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [3], "value": [0.5]})
    io.write_track(track, intervals, chroms=[("chr1", 10)])
    reader = io.open_track(track, build="GRCh38")
    assert reader.stats(region="1:1-3") == 0.5
    assert reader.intervals(region="1:1-3")["chrom"].tolist() == ["chr1"]


@pytest.mark.extra("pyBigWig")
def test_bigbed_reads_packaged_binary_track():
    from importlib.resources import files

    sample_data = pytest.importorskip("pyBigWigTest")
    path = files(sample_data).joinpath("test.bigBed")
    if not path.is_file():
        pytest.skip("pyBigWig wheel does not include the example bigBed")
    reader = io.open_track(path)
    assert reader.format == "bigbed"
    assert not reader.read(region="chr1:10000001-10050000").empty


@pytest.mark.tool("bedToBigBed")
@pytest.mark.extra("pyBigWig")
def test_bigbed_write_and_indexed_read(tmp_path):
    track = tmp_path / "track.bb"
    data = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [5, 0], "end": [7, 3],
                         "label": ["two\tvalues", "with space\talso"]})
    io.write_track(track, data, chroms=[("chr1", 10)], rest_col="label")
    reader = io.open_track(track)
    assert reader.read(region="chr1:1-3")["rest"].tolist() == ["with space\talso"]
