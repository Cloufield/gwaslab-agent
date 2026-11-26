"""L4 api: user configuration ops."""

from __future__ import annotations

from gwaslab_agent.common.registry import op


@op(group="config", input="none", output="value", topic="reference")
def set_default_directory(dir_path: str, persist: bool = True) -> None:
    """Set the default directory for downloaded reference data.

Parameters
----------
dir_path : str
    Directory for downloaded reference data; created when missing.
persist : bool
    Save the choice to ``~/.gwaslab_agent/settings.json``.
"""
    from gwaslab_agent.reference.download import set_default_directory as _set_default_directory

    return _set_default_directory(dir_path, persist=persist)


@op(group="config", input="none", output="value", topic="reference")
def get_default_directory() -> str:
    """Return the configured default directory for reference data.

Returns
-------
str
    Path of the default data directory.
"""
    from gwaslab_agent.reference.download import get_default_directory as _get_default_directory

    return _get_default_directory()
