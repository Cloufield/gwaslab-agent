"""PLINK and native LD codecs preserve matrix and variant order."""

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.io.formats.ld import VariantCorrelation, read_ld_bundle, read_plink_ld, write_ld_bundle
from gwaslab_agent.io.formats.matrix import read_matrix, subset_matrix


@pytest.mark.parametrize("layout,encoded", [
    ("square", [[1, -0.5], [-0.5, 1]]),
    ("square0", [[1, 0], [-0.5, 1]]),
    ("triangle", [1, -0.5, 1]),
])
@pytest.mark.parametrize("precision", [4, 8])
def test_plink_binary_layouts_and_variant_order(tmp_path, layout, encoded, precision):
    path = tmp_path / "ref.unphased.vcor1.bin"
    np.asarray(encoded, dtype=f"<f{precision}").tofile(path)
    (tmp_path / f"{path.name}.vars").write_text("rs2\nrs1\n")
    variants = pd.DataFrame({"ID": ["rs1", "rs2"], "POS": [1, 2]})
    ld = read_plink_ld(path, variants, id_column="ID", layout=layout, precision=precision, allele_coding="ref")
    assert ld.variants["ID"].tolist() == ["rs2", "rs1"]
    assert ld.statistic == "r"
    np.testing.assert_array_equal(ld.values, [[1, -0.5], [-0.5, 1]])
    with pytest.raises(InputError, match="file size"):
        read_plink_ld(path, variants, id_column="ID", layout=layout, precision=12 - precision, allele_coding="ref")


@pytest.mark.extra("zstandard")
def test_plink_zstd_triangle(tmp_path):
    import zstandard

    path = tmp_path / "ref.phased.vcor2.zst"
    with zstandard.open(path, "wt") as stream:
        stream.write("1\n0.25\t1\n")
    (tmp_path / "ref.phased.vcor2.vars").write_text("rs1\nrs2\n")
    ld = read_plink_ld(path, pd.DataFrame({"ID": ["rs1", "rs2"]}), id_column="ID", layout="triangle")
    assert ld.statistic == "r2"
    np.testing.assert_array_equal(ld.values, [[1, 0.25], [0.25, 1]])


def test_sparse_subsetting_and_ld_bundle(tmp_path):
    path = tmp_path / "ref.npz"
    sparse.save_npz(path, sparse.csr_matrix([[1, 0, -0.5], [0, 1, 0], [-0.5, 0, 1]]))
    matrix = subset_matrix(read_matrix(path), [2, 0])
    assert sparse.issparse(matrix)
    variants = pd.DataFrame({"ID": ["rs3", "rs1"], "CHR": pd.Series([1, 1], dtype="Int64")})
    bundle = tmp_path / "ref.ld.zip"
    write_ld_bundle(bundle, VariantCorrelation(matrix, variants, "r"))
    ld = read_ld_bundle(bundle)
    assert sparse.issparse(ld.values)
    np.testing.assert_array_equal(ld.values.toarray(), [[1, -0.5], [-0.5, 1]])
    pd.testing.assert_frame_equal(ld.variants, variants)
    invalid = VariantCorrelation(np.array([[object(), object()], [object(), object()]]), variants, "r")
    with pytest.raises(ValueError, match="Object arrays"):
        write_ld_bundle(bundle, invalid)
    assert sparse.issparse(read_ld_bundle(bundle).values)
    assert list(tmp_path.glob(".ref.ld.zip.*")) == []
