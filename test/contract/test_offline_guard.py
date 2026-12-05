"""Tests without the ``network`` mark cannot reach remote hosts (test/_support/offline.py)."""

import os
import socket
import subprocess
import sys
from pathlib import Path

import pytest
from _support import offline


def _forget_attempts():
    """These tests trip the guard on purpose; clear the log so the fixture does not fail them."""
    Path(os.environ[offline.ENV]).unlink(missing_ok=True)


def test_remote_lookup_is_refused_and_logged():
    with pytest.raises(offline.NetworkBlocked, match="example.org"):
        socket.getaddrinfo("example.org", 443)
    assert "example.org" in Path(os.environ[offline.ENV]).read_text(encoding="utf-8")
    _forget_attempts()


def test_remote_connect_is_refused():
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock, pytest.raises(offline.NetworkBlocked):
        sock.connect(("93.184.215.14", 443))
    _forget_attempts()


def test_loopback_is_allowed():
    assert socket.getaddrinfo("localhost", 80)
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as server:
        server.bind(("127.0.0.1", 0))
        server.listen()
        with socket.create_connection(server.getsockname(), timeout=5):
            pass
    assert not Path(os.environ[offline.ENV]).exists()


def test_python_subprocess_inherits_the_guard():
    code = "import socket; socket.getaddrinfo('example.org', 443)"
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                          check=False)
    assert proc.returncode != 0
    assert "NetworkBlocked" in proc.stderr
    assert "example.org" in Path(os.environ[offline.ENV]).read_text(encoding="utf-8")
    _forget_attempts()
