"""The miniature reference set is documented and unchanged (ARCHITECTURE.md §5.7).

Every file under ``test/ref/`` is in ``SHA256SUMS`` with its checksum and is named in the
README table (a directory entry such as ``eas_ldscores/`` names all its files).

    python test/contract/test_ref_set.py --write    # rewrite SHA256SUMS after a deliberate change
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

REF = Path(__file__).resolve().parents[2] / "test" / "ref"
SUMS = REF / "SHA256SUMS"
OWN = {"README.md", "SHA256SUMS"}


def files() -> list[str]:
    """Files git would track: committed or new, not ignored (clumping writes PLINK files here)."""
    import subprocess

    try:
        out = subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard", "."],
                             cwd=REF, capture_output=True, text=True, check=True).stdout.split()
    except (OSError, subprocess.CalledProcessError):  # not a git checkout
        out = [p.relative_to(REF).as_posix() for p in REF.rglob("*") if p.is_file()]
    return sorted(rel for rel in out if (REF / rel).is_file() and rel.split("/")[-1] not in OWN
                  and not rel.split("/")[-1].startswith("."))


def digest(rel: str) -> str:
    h = hashlib.sha256()
    with open(REF / rel, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def recorded() -> dict[str, str]:
    out = {}
    for line in SUMS.read_text().splitlines():
        h, rel = line.split(maxsplit=1)
        out[rel] = h
    return out


def test_checksums_match():
    want, have = recorded(), files()
    assert sorted(want) == have, {"unlisted": sorted(set(have) - set(want)),
                                  "missing": sorted(set(want) - set(have))}
    changed = [rel for rel in have if digest(rel) != want[rel]]
    assert changed == [], f"changed without updating SHA256SUMS: {changed}"


def test_every_file_is_documented():
    readme = (REF / "README.md").read_text()
    undocumented = []
    for rel in files():
        name = rel.split("/")[0] + "/" if "/" in rel else rel
        stem = name.split(".")[0]
        if name not in readme and not (name.endswith(".tbi") and stem in readme):
            undocumented.append(rel)
    assert undocumented == []


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        SUMS.write_text("".join(f"{digest(rel)}  {rel}\n" for rel in files()))
        print(f"wrote {SUMS}")
