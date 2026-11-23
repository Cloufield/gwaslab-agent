import pickle

import pandas as pd
import pytest

import gwaslab as gl


@pytest.fixture
def sumstats():
    return gl.Sumstats(pd.DataFrame({"CHR": [1], "POS": [42], "P": [0.01]}), verbose=False)


def test_current_pickle_round_trip(tmp_path, sumstats):
    path = tmp_path / "current.pickle"
    sumstats.to_pickle(str(path))
    loaded = gl.load_pickle(str(path))

    assert isinstance(loaded, gl.Sumstats)
    pd.testing.assert_frame_equal(loaded.data, sumstats.data)
    assert loaded.meta == sumstats.meta


def test_old_pickle_module_path_fails(tmp_path, sumstats):
    current = pickle.dumps(sumstats, protocol=0)
    module = b"gwaslab.sumstats.sumstats\nSumstats\n"
    assert module in current
    path = tmp_path / "old.pickle"
    path.write_bytes(current.replace(module, b"gwaslab.g_Sumstats\nSumstats\n"))

    with pytest.raises(ModuleNotFoundError, match=r"gwaslab\.g_Sumstats"):
        gl.load_pickle(str(path))
