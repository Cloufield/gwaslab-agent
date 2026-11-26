"""BED/BEDPE reading and conversion of 0-based half-open intervals to 1-based closed ranges."""

import gzip

import pandas as pd
import pytest

from gwaslab_agent.io.formats.bed import (
    bed_contains_position,
    bed_to_sumstats_coordinates,
    read_bed,
)
from gwaslab_agent.io.formats.bedpe import bedpe_to_sumstats_coordinates, read_bedpe


def test_bed_name_with_space_keeps_columns(tmp_path):
    path = tmp_path / "a.bed"
    path.write_text("chr1\t0\t100\tgene A\t5\t+\n")
    bed = read_bed(str(path))
    assert bed.columns.tolist() == ["chrom", "chromStart", "chromEnd", "name", "score", "strand"]
    assert bed.iloc[0].tolist() == ["chr1", 0, 100, "gene A", 5, "+"]


def test_bed_usecols_named_by_file_position(tmp_path):
    path = tmp_path / "a.bed"
    path.write_text("chr1\t0\t100\tfeat\t7\n")
    bed = read_bed(str(path), usecols=[0, 1, 2, 4])
    assert bed.columns.tolist() == ["chrom", "chromStart", "chromEnd", "score"]
    assert bed["score"].tolist() == [7]


@pytest.mark.parametrize("text", ["", "track name=x\n", "browser position chr1\ntrack name=x\n# note\n"])
def test_empty_or_header_only_bed_gives_empty_bed3(tmp_path, text):
    path = tmp_path / "empty.bed"
    path.write_text(text)
    bed = read_bed(str(path))
    assert bed.columns.tolist() == ["chrom", "chromStart", "chromEnd"]
    assert len(bed) == 0


def test_bed_track_line_then_records(tmp_path):
    path = tmp_path / "t.bed"
    path.write_text("track name=x description=\"a b\"\nchr2\t10\t20\n")
    assert read_bed(str(path)).iloc[0].tolist() == ["chr2", 10, 20]


@pytest.mark.parametrize("suffix", [".bed.gz", ".bed.bgz"])
def test_bed_gzip_suffixes(tmp_path, suffix):
    path = tmp_path / f"a{suffix}"
    with gzip.open(path, "wt") as handle:
        handle.write("chr1\t5\t9\n")
    assert read_bed(str(path)).iloc[0].tolist() == ["chr1", 5, 9]


def test_bed_zstd(tmp_path):
    zstandard = pytest.importorskip("zstandard")
    path = tmp_path / "a.bed.zst"
    path.write_bytes(zstandard.ZstdCompressor().compress(b"chr1\t5\t9\n"))
    assert read_bed(str(path)).iloc[0].tolist() == ["chr1", 5, 9]


def test_bed_to_sumstats_coordinates_half_open_to_closed():
    # BED [0, 100) covers 1-based bases 1..100; a zero-length [100, 100) covers none.
    bed = pd.DataFrame({"chrom": ["chr1", "chr1"], "chromStart": [0, 100], "chromEnd": [100, 100]})
    out = bed_to_sumstats_coordinates(bed)
    assert out["START"].tolist() == [1, 101]
    assert out["END"].tolist() == [100, 100]
    first, empty = out.iloc[[0]], out.iloc[[1]]
    assert bed_contains_position(first, out["CHR"].iloc[0], 1)
    assert bed_contains_position(first, out["CHR"].iloc[0], 100)
    assert not bed_contains_position(first, out["CHR"].iloc[0], 101)
    assert not bed_contains_position(empty, out["CHR"].iloc[1], 100)
    assert not bed_contains_position(empty, out["CHR"].iloc[1], 101)


def test_bedpe_reading_and_coordinates(tmp_path):
    path = tmp_path / "a.bedpe"
    path.write_text("track name=x\nchr1\t0\t100\tchr2\t50\t50\tloop 1\t3\n")
    bedpe = read_bedpe(str(path))
    assert bedpe.iloc[0].tolist() == ["chr1", 0, 100, "chr2", 50, 50, "loop 1", 3]
    out = bedpe_to_sumstats_coordinates(bedpe)
    assert out[["START1", "END1", "START2", "END2"]].iloc[0].tolist() == [1, 100, 51, 50]

    empty = tmp_path / "e.bedpe"
    empty.write_text("track name=x\n")
    assert read_bedpe(str(empty)).columns.tolist()[:6] == [
        "chrom1", "chromStart1", "chromEnd1", "chrom2", "chromStart2", "chromEnd2"]
