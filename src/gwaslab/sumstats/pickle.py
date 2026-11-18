from typing import TYPE_CHECKING, Optional, List, Union
import pickle
import os
import gc
import json
from gwaslab.common.log import Log
import pandas as pd

from gwaslab.schema.status import ensure_status_int
from gwaslab.schema.headers import cast_frame
from gwaslab.common.package_data import DATA_DIR

# Try to import ctypes for malloc_trim (Linux only)
try:
    import ctypes
    import platform
    MALLOC_TRIM_AVAILABLE = (platform.system() == 'Linux')
except ImportError:
    MALLOC_TRIM_AVAILABLE = False
    ctypes = None

if TYPE_CHECKING:
    from gwaslab.sumstats.sumstats import Sumstats
    from gwaslab.sumstats.multi import SumstatsMulti

def dump_pickle(glsumstats: 'Sumstats', path: str = "~/mysumstats.pickle", overwrite: bool = False) -> None:
    path = os.path.expanduser(path)
    glsumstats.log.write(" -Dumping the Sumstats Object.")
    if overwrite==False and os.path.exists(path):
        glsumstats.log.write(" -File exists. Skipping. If you want to overwrite, please use overwrite=True.")
    else:
        with open(path, 'wb') as file:
            glsumstats.log.write(" -Dump the Sumstats Object to : ", path)
            pickle.dump(glsumstats, file)

_LEGACY_MODULE_MAP_FILE = DATA_DIR / "legacy_module_map.json"


#: Classes removed in v5 step 7 (one multi-study class): their pickles cannot be loaded.
_REMOVED_CLASSES = {
    "SumstatsPair": "gl.SumstatsMulti([s1, s2])",
    "SumstatsSet": "gl.SumstatsMulti([s1, s2, ...])",
    "SumstatsT": "gl.Sumstats(...) per study, then gl.SumstatsMulti([...])",
    "Sumstatsp": "gl.Sumstats(...) per study, then gl.SumstatsMulti([...])",
}


#: Classes of attributes that v5 no longer keeps (the v4 viz parameter registry, §8 step
#: 8b.3): unpickled as :class:`_DroppedState` and removed from the loaded object.
_DROPPED_CLASSES = {
    ("gwaslab.viz.viz_aux_params", "VizParamsManager"),
    ("gwaslab.viz.components.params", "VizParamsManager"),
}


class _DroppedState:
    """Placeholder for an attribute whose class was removed; accepts any pickled state."""

    def __setstate__(self, state):
        pass


class _LegacyResults(_DroppedState):
    """A pre-v5 ``DownstreamResultManager``; its results move onto the Sumstats on load."""

    def __setstate__(self, state):
        self.state = state


def _drop_removed_attributes(obj) -> None:
    for key in [k for k, v in getattr(obj, "__dict__", {}).items() if isinstance(v, _DroppedState)]:
        value = obj.__dict__.pop(key)
        if isinstance(value, _LegacyResults):
            for name, result in (value.state or {}).items():
                obj.__dict__[name.lstrip("_")] = result
    for study in getattr(obj, "studies", None) or []:
        _drop_removed_attributes(study)


class _GwaslabUnpickler(pickle.Unpickler):
    """Unpickler that maps pre-v5 module paths to the v5 layout."""

    _module_map = None

    def find_class(self, module: str, name: str):
        if module.startswith("gwaslab") and name in _REMOVED_CLASSES:
            from gwaslab.common.errors import InputError

            raise InputError(
                f"this pickle holds a {name} object; {name} was removed in GWASLab v5. "
                f"Rebuild it from the component studies with {_REMOVED_CLASSES[name]} "
                "and save it with SumstatsMulti.to_gsf.",
                hint_op="multi.merge",
            )
        if (module, name) in _DROPPED_CLASSES:
            return _DroppedState
        if module.startswith("gwaslab") and name == "DownstreamResultManager":
            return _LegacyResults
        if _GwaslabUnpickler._module_map is None:
            _GwaslabUnpickler._module_map = json.loads(_LEGACY_MODULE_MAP_FILE.read_text())
        module = _GwaslabUnpickler._module_map.get(module, module)
        return super().find_class(module, name)


def load_pickle(path: str) -> Optional[Union['Sumstats', 'SumstatsMulti']]:
    """Load a Sumstats or SumstatsMulti object from a pickle file.

Parameters
----------
path : str
    File path to the pickle file. ``~`` is expanded.
Returns
-------
Optional[Union[Sumstats, SumstatsMulti]]
    The loaded object, or None if the file does not exist.

Raises
------
InputError
    The pickle holds a class removed in v5 (SumstatsPair, SumstatsSet, SumstatsT,
    Sumstatsp); rebuild it as a ``SumstatsMulti`` from its studies.
Notes
-----
Pickles written by any earlier gwaslab version load through ``_GwaslabUnpickler``,
which rewrites old module paths using ``data/legacy_module_map.json``.
"""
    path = os.path.expanduser(path)
    if not os.path.exists(path):
        Log().write("File not exists : ", path)
        return None
    with open(path, 'rb') as file:
        obj = _GwaslabUnpickler(file).load()
    _drop_removed_attributes(obj)
    if isinstance(getattr(obj, "data", None), pd.DataFrame):
        ensure_status_int(obj.data, log=getattr(obj, "log", None))  # schema invariant (§5.4); old pickles may hold string STATUS
        _, casts = cast_frame(obj.data)  # older pickles hold v4 dtypes (object IDs, float32 INFO, ...)
        for col, change in casts.items():
            obj.log.write(f" -Converted dtype of {col}: {change}")
    obj.log.write("Loaded dumped {} object from : {}".format(type(obj).__name__, path))
    return obj


def load_data_from_pickle(path: str, usecols: Optional[List[str]] = None) -> pd.DataFrame:
    obj = load_pickle(path)
    if obj is None:
        raise FileNotFoundError("Pickle file not found: {}".format(path))
    data = obj.data
    existing_cols = []
    if usecols is not None:
        for i in usecols:
            if i in data.columns:
                existing_cols.append(i)
        data = data.loc[:,existing_cols]
        gc.collect()
    return data

def _force_memory_release():
    """Force Python's memory allocator to release memory back to OS.
    Works on Linux by calling malloc_trim() from glibc.
    
    Note: This only works on Linux with glibc. On other systems,
    Python's memory allocator may not release memory back to the OS
    even after objects are deleted and garbage collected.
"""
    if MALLOC_TRIM_AVAILABLE:
        try:
            # Call malloc_trim(0) to force glibc to return freed memory to OS
            # This is the key to actually seeing memory reduction in RSS
            libc = ctypes.CDLL("libc.so.6")
            result = libc.malloc_trim(0)
            # malloc_trim returns 1 if memory was released, 0 otherwise
            return result == 1
        except (OSError, AttributeError):
            # malloc_trim not available or failed
            return False
    return False


def _offload(df: pd.DataFrame, path: str, log: Log) -> None:
    # Get DataFrame size for logging
    df_size_mb = df.memory_usage(deep=True).sum() / (1024 * 1024) if hasattr(df, 'memory_usage') else 0
    
    with open(path, 'wb') as file:
        pickle.dump(df, file)
        log.write("Dumpping dataframe to : ", path)
        if df_size_mb > 0:
            log.write("  -DataFrame size: {:.2f} MB".format(df_size_mb))
    
    # Force memory release after pickling
    del df
    gc.collect()
    _force_memory_release()  # Force memory allocator to release memory to OS (Linux only)

def _reload(path: str, log: Log, delete_files: Optional[List[str]] = None) -> pd.DataFrame:
    """Reload data from temporary pickle file.
    
Parameters
----------
path : str
    Path to the pickle file to reload
log : Log
    Logger instance
delete_files : list of str, optional
    Additional files to delete after successful reload
Returns
-------
pd.DataFrame
    Reloaded dataframe
"""
    with open(path, 'rb') as file:
        df =  pickle.load(file)
        log.write("Loaded dataframe back from : ", path)
    try:
        os.remove(path)
    except OSError:
        pass
    
    # Delete additional files if provided
    if delete_files is not None:
        n_deleted = 0
        for file_path in delete_files:
            if os.path.exists(file_path):
                try:
                    os.remove(file_path)
                    n_deleted += 1
                except OSError as e:
                    log.write(" -Warning: Could not delete file {}: {}".format(file_path, str(e)))
        if n_deleted > 0:
            log.write(" -Cleaned up {} additional file(s) after successful reload...".format(n_deleted))
    
    return df