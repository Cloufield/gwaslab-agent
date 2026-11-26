"""``gwaslab_agent.api.reference``: ``verbose=False`` keeps the reference helpers quiet."""

from __future__ import annotations

import gwaslab_agent as gl


def test_get_path_honours_verbose(capfd):
    capfd.readouterr()
    assert gl.get_path("no_such_reference_xyz", raise_on_missing=False, verbose=False) is False
    quiet = capfd.readouterr()
    assert quiet.out == "" and quiet.err == ""
    gl.get_path("no_such_reference_xyz", raise_on_missing=False, verbose=True)
    loud = capfd.readouterr()
    assert "No local file found for 'no_such_reference_xyz'" in loud.out + loud.err


def test_scan_and_list_honour_verbose(tmp_path, capfd):
    capfd.readouterr()
    gl.scan_downloaded_files(directory=str(tmp_path / "missing"), verbose=False)
    gl.check_available_ref(verbose=False)
    quiet = capfd.readouterr()
    assert quiet.out == "" and quiet.err == ""
