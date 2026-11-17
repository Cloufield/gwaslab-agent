"""Tests for shared bd_io download utilities."""

from __future__ import annotations

import hashlib
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from gwaslab.common.download import NetworkError, get_json, http_get, stream_download, verify_md5


def test_stream_download_atomic_replace(tmp_path):
    dest = tmp_path / "file.bin"
    part = tmp_path / "file.bin.part"

    class FakeResponse:
        status_code = 200
        url = "http://example.com/file.bin"

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def raise_for_status(self):
            return None

        def iter_content(self, chunk_size=0):
            yield b"hello"

    with patch("requests.get", return_value=FakeResponse()):
        out = stream_download("http://example.com/file.bin", str(dest))

    assert out == str(dest)
    assert dest.read_bytes() == b"hello"
    assert not part.exists()


def test_verify_md5(tmp_path):
    target = tmp_path / "data.txt"
    target.write_text("abc", encoding="utf-8")
    digest = hashlib.md5(b"abc").hexdigest()
    log = MagicMock()
    assert verify_md5(str(target), digest, log=log) is True
    assert verify_md5(str(target), "deadbeef", log=log) is False


def _response(status=200, body=b"", fail_after=None):
    import requests

    class Response:
        status_code = status
        url = "http://example.com/x"

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def close(self):
            pass

        def json(self):
            import json
            return json.loads(body)

        def iter_content(self, chunk_size=0):
            yield body
            if fail_after:
                raise requests.exceptions.ChunkedEncodingError("broken")

    return Response()


def test_http_errors_become_network_error(tmp_path):
    import requests

    with patch("requests.get", side_effect=requests.exceptions.ConnectionError("down")):
        with pytest.raises(NetworkError, match="request failed"):
            http_get("http://example.com/x")
    with patch("requests.get", return_value=_response(404)):
        with pytest.raises(NetworkError, match="HTTP 404"):
            http_get("http://example.com/x")
        assert http_get("http://example.com/x", check=False).status_code == 404
    with patch("requests.get", return_value=_response(200, b'{"a": 1}')):
        assert get_json("http://example.com/x") == {"a": 1}
    with patch("requests.get", return_value=_response(200, b"not json")):
        with pytest.raises(NetworkError, match="not JSON"):
            get_json("http://example.com/x")


def test_interrupted_download_leaves_no_partial_file(tmp_path):
    dest = tmp_path / "file.bin"
    with patch("requests.get", return_value=_response(200, b"half", fail_after=True)):
        with pytest.raises(NetworkError, match="interrupted"):
            stream_download("http://example.com/file.bin", str(dest))
    assert not dest.exists() and not (tmp_path / "file.bin.part").exists()
