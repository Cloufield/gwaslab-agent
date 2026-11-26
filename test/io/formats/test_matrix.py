"""Numeric matrix codecs preserve single-variant dimensions."""

import gzip

from gwaslab_agent.io.formats.matrix import read_matrix


def test_gzip_and_single_variant_matrix(tmp_path):
    path = tmp_path / "ref.txt.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("1\n")
    assert read_matrix(path).shape == (1, 1)


def test_gzip_text_roundtrip(tmp_path):
    import numpy as np

    from gwaslab_agent.io.formats.matrix import write_matrix

    values = np.array([[1, np.nan], [np.nan, 1]])
    path = tmp_path / "matrix.txt.gz"
    write_matrix(path, values)
    np.testing.assert_array_equal(read_matrix(path), values)
