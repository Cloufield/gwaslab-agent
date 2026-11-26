"""Shared gzip compression defaults for io writers (GNU ``gzip`` default level)."""

GZIP_COMPRESSLEVEL = 6

PANDAS_GZIP_COMPRESSION = {"method": "gzip", "compresslevel": GZIP_COMPRESSLEVEL}


def open_text(path, mode="rt", *, encoding="utf-8", errors="strict", compression="infer", newline=None):
    """Open plain, gzip/BGZF or Zstandard text by suffix or explicit compression."""
    from gzip import open as gzip_open
    from os import fspath

    path = fspath(path)
    if compression == "infer":
        suffix = path.lower()
        if suffix.endswith((".gz", ".bgz", ".bgzf")):
            compression = "gzip"
        elif suffix.endswith(".zst"):
            compression = "zstd"
        else:
            compression = None
    if compression == "gzip":
        return gzip_open(path, mode, encoding=encoding, errors=errors, newline=newline, compresslevel=GZIP_COMPRESSLEVEL)
    if compression == "zstd":
        from gwaslab_agent.common.extras import missing_extra

        try:
            import zstandard
        except ImportError as exc:
            raise missing_extra("zstandard") from exc
        return zstandard.open(path, mode, encoding=encoding, errors=errors, newline=newline)
    if compression is not None:
        raise ValueError(f"Unsupported text compression: {compression}")
    return open(path, mode, encoding=encoding, errors=errors, newline=newline)
