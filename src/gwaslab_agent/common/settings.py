from gwaslab_agent.common.package_data import DATA_DIR
import errno
import json
import os
import warnings
from contextlib import ExitStack, contextmanager
from os import path
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Any, Dict, Optional

from filelock import FileLock

from gwaslab_agent.common.errors import DependencyError
from gwaslab_agent.common.log import Log

_PACKAGE_DATA = DATA_DIR
_LEGACY_CONFIG = _PACKAGE_DATA / "config.json"
_SETTINGS_FILENAME = "settings.json"

_PERSISTABLE_KEYS = frozenset({"data_directory", "config"})


class Options_dic:
    """A class to manage and modify configuration paths for gwaslab.

Attributes
        paths (dict): Current configuration paths
        default (dict): Default paths for reset functionality
"""

    def __init__(self, path_dic):
        self.paths = path_dic
        self.default = path_dic.copy()

    def set_option(self, key, path_value, persist: bool = False):
        """Update a specific configuration path.
"""
        if persist and key in _PERSISTABLE_KEYS:
            # Where _resolve_default_paths reads it back: data_directory from ~/.gwaslab_agent,
            # config from the current data directory.
            target = _default_data_directory() if key == "data_directory" else self.paths.get("data_directory")
            save_settings({key: path_value}, data_dir=target)
        self.paths[key] = path_value

    def reset_option(self):
        """Reset all paths to their default values.
"""
        self.paths = self.default.copy()

    def get_option(self):
        """Return the options as a dict.
"""
        return self.paths


def _default_data_directory() -> str:
    return path.expanduser("~/.gwaslab_agent/")


def _settings_path(data_dir: Optional[str] = None) -> Path:
    base = Path(data_dir or _default_data_directory())
    return base / _SETTINGS_FILENAME


def load_settings(data_dir: Optional[str] = None) -> Dict[str, Any]:
    """Load user overrides from ~/.gwaslab_agent/settings.json.
"""
    settings_file = _settings_path(data_dir)
    if not settings_file.is_file():
        return {}
    try:
        with open(settings_file, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
        return payload if isinstance(payload, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def save_settings(updates: Dict[str, Any], data_dir: Optional[str] = None) -> None:
    """Merge updates into settings.json under the data directory.
"""
    if not updates:
        return
    current_data_dir = data_dir or options.paths.get("data_directory") or _default_data_directory()
    settings_file = _settings_path(current_data_dir)
    settings_file.parent.mkdir(parents=True, exist_ok=True)
    payload = load_settings(str(current_data_dir))
    payload.update(updates)
    with open(settings_file, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=4, ensure_ascii=False)


def _resolve_default_paths() -> Dict[str, str]:
    """Build default path dict: env > settings.json > built-in defaults.
"""
    data_dir = os.environ.get("GWASLAB_AGENT_DATA_DIR")
    config_path = os.environ.get("GWASLAB_AGENT_CONFIG")

    if not data_dir:
        settings = load_settings()
        data_dir = settings.get("data_directory")
    if not data_dir:
        data_dir = _default_data_directory()

    data_dir = path.expanduser(data_dir)
    if not data_dir.endswith("/"):
        data_dir = data_dir + "/"

    if not config_path:
        settings = load_settings(data_dir)
        config_path = settings.get("config")
    if not config_path:
        config_path = path.join(data_dir, "config.json")

    return {
        "config": config_path,
        "reference": str(_PACKAGE_DATA / "reference.json"),
        "formatbook": str(_PACKAGE_DATA / "formatbook.json"),
        "data_directory": data_dir,
    }


def _migrate_legacy_config(new_config_path: str, log=None) -> bool:
    """Copy legacy package-local config.json to the user config path when needed.

    Returns True if migration was performed.
"""
    legacy = _LEGACY_CONFIG
    new_path = Path(new_config_path)
    if new_path.exists():
        return False
    if not legacy.is_file():
        return False
    try:
        with open(legacy, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
    except (OSError, json.JSONDecodeError):
        return False
    if not payload.get("downloaded"):
        return False

    new_path.parent.mkdir(parents=True, exist_ok=True)
    _write_registry(new_path, payload)
    msg = (
        f"Migrated legacy config from {legacy} to {new_config_path}. "
        "The old file was kept in the package directory."
    )
    if log is not None:
        log.write(f" -{msg}")
    else:
        warnings.warn(msg, UserWarning, stacklevel=2)
    return True


def ensure_user_layout(log=None) -> None:
    """Create data directory and empty config registry when missing.

    A data directory that cannot be written (a read-only home in an agent sandbox) is left
    as it is: lookups of files already registered still work, and the first registry write
    raises a ``DependencyError`` that says how to choose another directory.
"""
    try:
        data_dir = options.paths["data_directory"]
        os.makedirs(data_dir, exist_ok=True)

        config_path = Path(options.paths["config"]).expanduser().resolve()
        if not config_path.exists():
            with _registry_lock(config_path):
                if not _migrate_legacy_config(str(config_path), log=log) and not config_path.exists():
                    _write_registry(config_path, {"downloaded": {}})
    except OSError as exc:
        if exc.errno not in _NOT_WRITABLE:
            raise


_NOT_WRITABLE = (errno.EACCES, errno.EPERM, errno.EROFS)


def _not_writable(exc: OSError, config_path: Path) -> DependencyError:
    """The error for a registry folder GWASLab may not write, with the variable that moves it."""
    return DependencyError(
        f"GWASLab cannot write its reference registry {config_path} "
        f"({exc.strerror or exc}: {exc.filename or config_path.parent}). "
        "Set GWASLAB_AGENT_DATA_DIR to a writable folder, for example "
        'export GWASLAB_AGENT_DATA_DIR="$PWD/gwaslab-data". To keep using files already '
        f"downloaded, first copy {config_path.name} into that folder.",
        hint_command='export GWASLAB_AGENT_DATA_DIR="$PWD/gwaslab-data"',
    )


def read_registry() -> dict:
    """Return the registry without taking its lock.

    Writers replace the file in one atomic step, so a reader sees either the old or the new
    registry. A registry that does not exist yet reads as empty.
    """
    config_path = Path(options.paths["config"]).expanduser().resolve()
    try:
        with config_path.open(encoding="utf-8") as handle:
            registry = json.load(handle)
    except FileNotFoundError:
        return {}
    if not isinstance(registry, dict):
        raise ValueError(f"Invalid GWASLab registry: {config_path}")
    return registry


def _registry_lock(config_path: Path) -> FileLock:
    config_path.parent.mkdir(parents=True, exist_ok=True)
    return FileLock(str(config_path) + ".lock")


def _write_registry(config_path: Path, registry: dict) -> None:
    temporary_path = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", dir=config_path.parent, delete=False) as handle:
            temporary_path = Path(handle.name)
            json.dump(registry, handle, indent=4, ensure_ascii=False)
        os.replace(temporary_path, config_path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


@contextmanager
def registry_transaction(*, recover_invalid: bool = False, rollback: Optional[ExitStack] = None):
    """Serialize registry updates and publish changed records with one atomic replace.

    When the registry folder cannot be written, the registry is still read (without the lock,
    which needs a file next to it), and only a change to it raises ``DependencyError``.
    """
    from copy import deepcopy

    config_path = Path(options.paths["config"]).expanduser().resolve()
    lock, denied = None, None
    try:
        lock = _registry_lock(config_path)
        lock.acquire()
    except OSError as exc:
        if exc.errno not in _NOT_WRITABLE:
            raise
        lock, denied = None, exc
    try:
        try:
            with config_path.open(encoding="utf-8") as handle:
                registry = json.load(handle)
            if not isinstance(registry, dict):
                raise ValueError(f"Invalid GWASLab registry: {config_path}")
            original = deepcopy(registry)
        except FileNotFoundError:
            original, registry = None, {}
        except ValueError:
            if not recover_invalid:
                raise
            original, registry = None, {}
        try:
            yield registry
            if registry != original:
                if denied is not None:
                    raise _not_writable(denied, config_path) from denied
                try:
                    _write_registry(config_path, registry)
                except OSError as exc:
                    if exc.errno not in _NOT_WRITABLE:
                        raise
                    raise _not_writable(exc, config_path) from exc
        except BaseException:
            if rollback is not None:
                rollback.close()
            raise
        else:
            if rollback is not None:
                rollback.pop_all()
    finally:
        if lock is not None:
            lock.release()


default_dic = _resolve_default_paths()
options = Options_dic(default_dic)
ensure_user_layout()


def _deep_merge(a: Dict[str, Any], b: Dict[str, Any]) -> Dict[str, Any]:
    """Recursively merge dictionary b into dictionary a.

Parameters
----------
a : dict
    The base dictionary to merge into
b : dict
    The dictionary to merge into a
Returns
-------
dict
    The merged dictionary
"""
    # If a is not a dict, b replaces it entirely
    if not isinstance(a, dict):
        return b

    # Both a and b must be dicts to merge further
    for k, v in b.items():
        if isinstance(v, dict):
            a[k] = _deep_merge(a.get(k), v)
        else:
            a[k] = v

    return a

def update_description(key: str, dicts: Dict[str, Any], log: Optional[Log] = None) -> None:
    """Update configuration by deep-merging metadata into config["downloaded"][key].

Parameters
----------
key : str
    Reference identifier.
dicts : dict
    Possibly nested dictionary to merge into the entry.
"""
    if log is not None:
        log.write(" - Updating description records in config file...")

    with registry_transaction(recover_invalid=True) as cfg:
        entries = cfg.setdefault("downloaded", {})
        entries[key] = _deep_merge(entries.get(key, {}), dicts)

    if log is not None:
        log.write(f"   -> Deep-merged into downloaded/{key}")
