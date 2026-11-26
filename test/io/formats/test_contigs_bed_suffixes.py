"""BED files compressed as .bed.gz, .bed.bgz or .bed.zst are recognised and decompressed."""

import builtins
import gzip

import pandas as pd
import pytest

from gwaslab_agent import io
from gwaslab_agent.common.errors import DependencyError
from gwaslab_agent.io.formats.contigs import BED_SUFFIXES, contig_format, read_contigs
from gwaslab_agent.io.formats.tracks import detect_track_format

BED_TEXT = "track name=demo\nchr1\t10\t20\tpeak1\nchr2\t30\t45\tpeak2\n"
EXPECTED = pd.DataFrame({
    "chrom": pd.array(["chr1", "chr2"], dtype="string"),
    "chromStart": pd.array([10, 30], dtype="Int64"),
    "chromEnd": pd.array([20, 45], dtype="Int64"),
    "name": ["peak1", "peak2"],
})


def _write(path):
    data = BED_TEXT.encode()
    name = path.name.lower()
    if name.endswith((".gz", ".bgz")):
        data = gzip.compress(data)
    elif name.endswith(".zst"):
        zstandard = pytest.importorskip("zstandard")
        data = zstandard.ZstdCompressor().compress(data)
    path.write_bytes(data)
    return path


def test_bed_suffixes_cover_gzip_bgzf_and_zstd():
    assert BED_SUFFIXES == (".bed", ".bed.gz", ".bed.bgz", ".bed.zst")


@pytest.mark.parametrize("name", ["x.bed", "x.bed.gz", "x.bed.bgz", "x.bed.zst", "X.BED.ZST"])
def test_compressed_bed_is_detected_and_read_without_format(tmp_path, name):
    path = _write(tmp_path / name)
    assert contig_format(path) == "bed"
    assert detect_track_format(str(path)) == "bed"
    assert read_contigs(path, "bed", unique=True) == ["chr1", "chr2"]
    pd.testing.assert_frame_equal(io.read_intervals(path), EXPECTED)
    pd.testing.assert_frame_equal(io.open_track(path).read(), EXPECTED)


def test_zstd_bed_without_zstandard_is_dependency_error(tmp_path, monkeypatch):
    path = _write(tmp_path / "x.bed.zst")
    real_import = builtins.__import__

    def no_zstandard(name, *args, **kwargs):
        if name == "zstandard":
            raise ImportError("No module named 'zstandard'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_zstandard)
    with pytest.raises(DependencyError, match="zstandard is required"):
        io.read_intervals(path)
