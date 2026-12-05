"""Refuse network access in tests that are not marked ``network``.

The guard is installed once per Python process and is active only while
``GWASLAB_TEST_OFFLINE_LOG`` names a file. ``test/conftest.py`` sets that variable for every
test without the ``network`` mark, and Python subprocesses of those tests inherit it and
install the guard through ``offline_site/sitecustomize.py`` on ``PYTHONPATH``.

Loopback addresses and Unix sockets stay allowed. Each refused attempt is appended to the
log file, so the test fails even when the code under test catches the error. Native code
that opens its own sockets (htslib remote URLs, for example) is not covered.
"""

import os
import socket

ENV = "GWASLAB_TEST_OFFLINE_LOG"
_LOCAL = {"localhost", "127.0.0.1", "::1", "0.0.0.0", ""}
_ORIGINAL = {}


class NetworkBlocked(RuntimeError):
    """A test without the ``network`` mark tried to reach a remote host."""


def _is_local(host) -> bool:
    if isinstance(host, bytes):
        host = host.decode(errors="replace")
    host = str(host)
    return host in _LOCAL or host.startswith("127.") or host.endswith(".localhost")


def _refuse_remote(target, host) -> None:
    log = os.environ.get(ENV)
    if not log or _is_local(host):
        return
    with open(log, "a", encoding="utf-8") as handle:
        handle.write(f"{target}\n")
    raise NetworkBlocked(
        f"a test not marked network tried to reach {target}; "
        "use a local fixture, or mark the test @pytest.mark.network"
    )


def install() -> None:
    """Wrap socket connects and name lookups; a no-op when already installed."""
    if _ORIGINAL:
        return
    _ORIGINAL.update(connect=socket.socket.connect, connect_ex=socket.socket.connect_ex,
                     getaddrinfo=socket.getaddrinfo)

    def connect(self, address):
        if self.family in (socket.AF_INET, socket.AF_INET6):
            _refuse_remote(address, address[0])
        return _ORIGINAL["connect"](self, address)

    def connect_ex(self, address):
        if self.family in (socket.AF_INET, socket.AF_INET6):
            _refuse_remote(address, address[0])
        return _ORIGINAL["connect_ex"](self, address)

    def getaddrinfo(host, *args, **kwargs):
        if host is not None:
            _refuse_remote(host, host)
        return _ORIGINAL["getaddrinfo"](host, *args, **kwargs)

    socket.socket.connect = connect
    socket.socket.connect_ex = connect_ex
    socket.getaddrinfo = getaddrinfo
