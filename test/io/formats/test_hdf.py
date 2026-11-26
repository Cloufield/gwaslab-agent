"""Read rsID lookup groups from the reference store."""

import pandas as pd
import pytest

from gwaslab_agent.io.formats.hdf import open_rsid_store, read_rsid_group, rsid_group_key


@pytest.mark.extra("tables")
def test_reads_present_rsid_group_and_returns_none_for_missing_group(tmp_path):
    path = tmp_path / "rsids.h5"
    expected = pd.DataFrame({"rsID": [101], "CHR": [1], "POS": [100]})
    with open_rsid_store(path, mode="w") as store:
        store.put(rsid_group_key(1), expected)
    pd.testing.assert_frame_equal(read_rsid_group(path, 1), expected)
    assert read_rsid_group(path, 2) is None
