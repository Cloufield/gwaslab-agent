"""Tests for shared bd_io download utilities."""

from __future__ import annotations

import hashlib
from io import StringIO
from unittest.mock import MagicMock, patch

import pytest

from gwaslab_agent.common.download import NetworkError, get_json, http_get, stream_download, verify_md5
from gwaslab_agent.common.log import Log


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


@pytest.mark.parametrize("headers, amount", [
    ({"Content-Length": "2097152"}, "1.0 MiB / 2.0 MiB (50%)"),
    ({}, "1.0 MiB"),
    ({"Content-Length": "2097152", "Content-Encoding": "gzip"}, "1.0 MiB"),
])
def test_stream_download_logs_progress(tmp_path, headers, amount):
    buf = StringIO()
    block = b"x" * 1048576
    response = _response()
    response.headers = headers
    response.iter_content = lambda chunk_size: iter((block, block))
    url = "https://example.org/data"
    with (patch("requests.get", return_value=response),
          patch("gwaslab_agent.common.download.monotonic", side_effect=[0, 5, 6])):
        stream_download(url, str(tmp_path / "staged"), progress_log=Log(sink=buf), label="variants.tsv.gz")

    assert [line.split(" -", 1)[1] for line in buf.getvalue().splitlines()] == [
        "Downloading variants.tsv.gz", f"Downloading variants.tsv.gz: {amount}", "Downloaded variants.tsv.gz (2,097,152 bytes)",
    ]
    assert (tmp_path / "staged").stat().st_size == 2 * len(block)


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


def _tar(path, members, mode="w:gz"):
    import io
    import tarfile

    with tarfile.open(path, mode) as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))


@pytest.mark.parametrize("ext, mode", [(".tar.gz", "w:gz"), (".tgz", "w:gz"), (".tar.bz2", "w:bz2")])
def test_unpack_archive_gives_folder_prefix(tmp_path, ext, mode):
    from gwaslab_agent.common.download import unpack

    archive = tmp_path / f"eur_w_ld_chr{ext}"
    _tar(archive, {"eur_w_ld_chr/1.l2.ldscore.gz": b"x", "eur_w_ld_chr/1.l2.M_5_50": b"1"}, mode)
    out = unpack(str(archive))
    assert out == str(tmp_path / "eur_w_ld_chr") + "/"
    assert (tmp_path / "eur_w_ld_chr" / "1.l2.M_5_50").read_bytes() == b"1"
    assert unpack(str(archive), extract_dir="other") == str(tmp_path / "other") + "/"


def test_unpack_members_at_archive_root(tmp_path):
    # recombination_hg38.tar.gz holds ./genetic_map_GRCh38_chr*.txt.gz: the path is the directory itself
    from gwaslab_agent.common.download import unpack

    archive = tmp_path / "recombination_hg38.tar.gz"
    _tar(archive, {"./genetic_map_GRCh38_chr1.txt.gz": b"m"}, "w:gz")
    out = unpack(str(archive), extract_dir=".")
    assert out == str(tmp_path) + "/"
    assert (tmp_path / "genetic_map_GRCh38_chr1.txt.gz").read_bytes() == b"m"


def test_unpack_refuses_paths_outside_and_ignores_other_files(tmp_path):
    import tarfile

    from gwaslab_agent.common.download import unpack

    archive = tmp_path / "bad.tar.gz"
    _tar(archive, {"../escape.txt": b"x"})
    with pytest.raises(tarfile.FilterError):
        unpack(str(archive))
    assert not (tmp_path.parent / "escape.txt").exists()
    plain = tmp_path / "x.vcf.gz"
    plain.write_bytes(b"x")
    assert unpack(str(plain)) is None
