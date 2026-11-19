"""Pickles written with v4 module paths load through the legacy module map."""

import pickle

from gwaslab.common.log import Log
import io

from gwaslab.sumstats.pickle import _GwaslabUnpickler


def test_v4_module_path_is_remapped():
    log = Log()
    log.write("hello", verbose=False)
    data = pickle.dumps(log, protocol=0)
    assert b"gwaslab.common.log" in data
    legacy = data.replace(b"gwaslab.common.log", b"gwaslab.info.g_Log")
    loaded = _GwaslabUnpickler(io.BytesIO(legacy)).load()

    assert type(loaded).__module__ == "gwaslab.common.log"
    assert "hello" in loaded.log_text


class VizParamsManager:  # stands in for the removed v4 class when writing the pickle
    def __init__(self):
        self.params = {"plot_mqq": {"skip": 2}}


def test_v4_viz_params_attribute_is_dropped():
    """Old Sumstats pickles hold a v4 ``VizParamsManager`` (removed in 8b.3); it is dropped on load."""
    from gwaslab.sumstats.pickle import _drop_removed_attributes

    log = Log()
    log.viz_params = VizParamsManager()
    data = pickle.dumps(log, protocol=2)
    module = VizParamsManager.__module__.encode()
    assert module in data
    legacy = data.replace(module + b"\n", b"gwaslab.viz.viz_aux_params\n")
    loaded = _GwaslabUnpickler(io.BytesIO(legacy)).load()
    _drop_removed_attributes(loaded)
    assert type(loaded).__module__ == "gwaslab.common.log"
    assert not hasattr(loaded, "viz_params")


class DownstreamResultManager:  # stands in for the removed pre-v5 result manager
    def __init__(self):
        self._clumps = {"clumps": "table"}
        self._ldsc_h2 = "h2"


def test_result_manager_moves_results_onto_the_object():
    """Pre-v5 pickles keep results in ``.downstream``; they become plain attributes on load."""
    from gwaslab.sumstats.pickle import _drop_removed_attributes

    log = Log()
    log.downstream = DownstreamResultManager()
    data = pickle.dumps(log, protocol=2)
    module = DownstreamResultManager.__module__.encode()
    legacy = data.replace(module + b"\n", b"gwaslab.downstream.ds_result_manager\n")
    loaded = _GwaslabUnpickler(io.BytesIO(legacy)).load()
    _drop_removed_attributes(loaded)
    assert not hasattr(loaded, "downstream")
    assert loaded.clumps == {"clumps": "table"} and loaded.ldsc_h2 == "h2"
