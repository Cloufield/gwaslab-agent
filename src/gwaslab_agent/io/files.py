"""Publish single files or new data directories after successful encoding."""

import os
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from gwaslab_agent.common.errors import InputError


def has_chr_placeholder(path) -> bool:
    """True when the file name (not a parent directory) contains the ``@`` chromosome placeholder."""
    return "@" in os.path.basename(str(path))


def chr_path(path, chrom) -> str:
    """``path`` with ``chrom`` substituted for ``@`` in the file name only (directories may contain ``@``)."""
    head, tail = os.path.split(str(path))
    return os.path.join(head, tail.replace("@", str(chrom)))


def require_input_file(path, label: str = "Input") -> None:
    """Raise ``InputError`` naming ``path`` when a local input path does not exist."""
    from os import PathLike

    if isinstance(path, (str, PathLike)) and "://" not in str(path) and not Path(path).exists():
        raise InputError(f"{label} file not found: {path}")


@contextmanager
def stage_output(path, *, directory=False):
    """Stage beside the destination, preserving its filename and format suffix."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if directory and path.exists() and (not path.is_dir() or any(path.iterdir())):
        raise FileExistsError(f"Output dataset already exists: {path}")
    with TemporaryDirectory(prefix=f".{path.name}.", dir=path.parent) as staging:
        staged_path = Path(staging) / path.name
        yield staged_path
        if not staged_path.exists():
            raise InputError(f"Writer did not create {path.name}")
        staged_path.replace(path)


def read_text(path, **options):
    """Decode text through the shared compressed stream."""
    from gwaslab_agent.io.formats.compress import open_text

    with open_text(path, **options) as stream:
        return stream.read()


def read_json(path, **options):
    """Read a business JSON document."""
    import json

    return json.loads(read_text(path), **options)


def write_json(path, value, **options):
    """Publish JSON after encoding succeeds."""
    import json

    with stage_output(path) as staged:
        staged.write_text(json.dumps(value, **options), encoding="utf-8")


def gzip_file(source, destination):
    """Compress a file as a stream and publish the resulting gzip file."""
    import gzip
    import shutil

    with stage_output(destination) as staged:
        with Path(source).open("rb") as original, gzip.open(staged, "wb") as encoded:
            shutil.copyfileobj(original, encoded)


def publish_new_files(files):
    """Publish a complete fileset in order and roll back links on failure."""
    from os import link

    published = []
    try:
        for staged, target in files:
            link(staged, target)
            published.append(Path(target))
    except BaseException:
        for target in reversed(published):
            target.unlink()
        raise


def replace_fileset(files):
    """Replace a staged fileset in order, restoring the previous files on failure."""
    from os import link

    files = list(files)
    if not files:
        return
    primary = Path(files[-1][1])
    lock = primary.with_name(f".{primary.name}.publishing")
    lock.mkdir()
    try:
        with TemporaryDirectory(prefix=".previous-", dir=lock) as directory:
            backups = {}
            for index, (_, target) in enumerate(files):
                if target.exists():
                    backup = Path(directory) / str(index)
                    link(target, backup)
                    backups[target] = backup
            replaced = []
            try:
                for staged, target in files:
                    staged.replace(target)
                    replaced.append(target)
            except BaseException:
                for target in reversed(replaced):
                    if target in backups:
                        backups[target].replace(target)
                    else:
                        target.unlink()
                raise
    finally:
        lock.rmdir()
