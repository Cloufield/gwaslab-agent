"""Pickles written with v4 module paths load through the legacy module map."""

import pickle

from gwaslab.common.log import Log
import io

from gwaslab.io.sumstats.pickle import _GwaslabUnpickler


def test_v4_module_path_is_remapped():
    log = Log()
    log.write("hello", verbose=False)
    data = pickle.dumps(log, protocol=0)
    assert b"gwaslab.common.log" in data
    legacy = data.replace(b"gwaslab.common.log", b"gwaslab.info.g_Log")
    loaded = _GwaslabUnpickler(io.BytesIO(legacy)).load()

    assert type(loaded).__module__ == "gwaslab.common.log"
    assert "hello" in loaded.log_text
