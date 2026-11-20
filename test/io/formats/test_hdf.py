"""Reference HDF5 code preserves order while reading only intersecting blocks."""

import numpy as np
import pytest

from gwaslab.io.formats.hdf import iter_prscs_blocks


@pytest.mark.extra("h5py")
def test_reads_selected_prscs_rows_in_file_order(tmp_path):
    import h5py

    path = tmp_path / "ldblk_1kg_chr1.hdf5"
    with h5py.File(path, "w") as stream:
        block = stream.create_group("blk_1")
        block["snplist"] = np.array([b"rs3", b"rs1", b"rs2"])
        block["ldblk"] = np.array([[1, 0.2, -0.4], [0.2, 1, 0.3], [-0.4, 0.3, 1]])
    [(ids, values)] = iter_prscs_blocks(tmp_path, "1kg", 1, variant_ids=["rs2", "rs3"])
    assert ids.tolist() == ["rs3", "rs2"]
    np.testing.assert_array_equal(values, [[1, -0.4], [-0.4, 1]])
