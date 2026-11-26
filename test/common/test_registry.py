"""common.registry: @op validation, schema extraction, needs/requires checks, manifest checks."""

from __future__ import annotations

from pathlib import Path
from typing import Literal, Optional

import pandas as pd
import pytest

from gwaslab_agent.common.errors import DependencyError, InputError
from gwaslab_agent.common.registry import build_manifest, check_manifest, op, op_schema


class Fake:
    def __init__(self, data: pd.DataFrame) -> None:
        self.data = data

    @op(group="qc", input="sumstats", output="sumstats", needs=["CHR"], produces=["CHR"])
    def fix_thing(self, *, remove: bool = False, mode: Literal["a", "b"] = "a",
                  cols: Optional[list[str]] = None, out: Optional[Path] = None) -> "Fake":
        """Fix a thing.

Parameters
----------
remove : bool
    Remove bad rows.
mode : str
    Which mode.
cols : list of str
    Columns.
out : Path
    Output.
"""
        return self

    @op(group="ops", input="sumstats", output="value", requires=["tool:definitely-not-a-binary"])
    def needs_tool(self) -> int:
        """Needs a tool."""
        return 1


def test_schema_types_and_docs():
    entry = op_schema(Fake.fix_thing, qualname="x:Fake.fix_thing")
    params = {p["name"]: p for p in entry["params"]}
    assert params["remove"]["type"] == "bool" and params["remove"]["description"] == "Remove bad rows."
    assert params["mode"]["choices"] == ["a", "b"]
    assert params["cols"]["type"] == "list[str]"
    assert params["out"]["type"] == "path"
    assert entry["command"] == "gwaslab-agent qc fix-thing"
    assert entry["summary"] == "Fix a thing."


def test_needs_raises_input_error():
    with pytest.raises(InputError):
        Fake(pd.DataFrame({"POS": [1]})).fix_thing()
    Fake(pd.DataFrame({"CHR": [1]})).fix_thing()


def test_requires_raises_dependency_error():
    with pytest.raises(DependencyError):
        Fake(pd.DataFrame()).needs_tool()


def test_bad_declarations_rejected():
    with pytest.raises(ValueError):
        op(group="nope", input="sumstats", output="table")
    with pytest.raises(ValueError):
        op(group="ops", input="sumstats", output="table", n_inputs=2)


def test_check_manifest_reports_rules():
    class Bad:
        @op(group="ops", input="sumstats", output="table")
        def thing(self, windowsizekb: int = 500, chrom: str = "CHR", se: bool = False, inplace: bool = False, **kwargs):
            """Do a thing."""

        @op(group="ops", input="sumstats", output="table", name="thing")
        def thing2(self):
            """Do a thing."""

    issues = check_manifest(build_manifest([Bad], version="t"))
    text = "\n".join(issues)
    assert "windowsizekb should be window_kb" in text
    assert "column-name parameter chrom" in text
    assert "column-name parameter se" not in text
    assert "inplace is not allowed" in text
    assert "takes **kwargs" in text
    assert "duplicate op id" in text
    assert "summary duplicates" in text


def test_check_manifest_reports_topics():
    class Topics:
        @op(group="ops", input="sumstats", output="table", topic="stats")
        def ok(self):
            """Fine."""

        @op(group="ops", input="sumstats", output="table")
        def untagged(self):
            """No topic."""

        @op(group="ops", input="sumstats", output="table", topic="nope", see_also="stats")
        def unknown(self):
            """Unknown topic."""

        @op(group="ops", input="sumstats", output="table", topic="stats", see_also="stats")
        def same(self):
            """see_also equals topic."""

    text = "\n".join(check_manifest(build_manifest([Topics], version="t"), topics={"stats", "qc"}))
    assert "ops.ok" not in text
    assert "ops.untagged: topic None" in text
    assert "ops.unknown: topic 'nope'" in text
    assert "ops.same: see_also 'stats'" in text


def test_explicit_tool_path_satisfies_requires():
    class T:
        data = pd.DataFrame()

        @op(group="analysis", input="sumstats", output="value", requires=["tool:plink2"])
        def run(self, plink2: str = "plink2") -> int:
            """Run plink2."""
            return 1

    assert T().run(plink2="/opt/custom/plink2") == 1


class Chooser:
    def __init__(self, files: list[Path]) -> None:
        self.data = pd.DataFrame({"CHR": [1]})
        self.meta: dict = {}
        self.files = files

    @op(group="ops", input="sumstats", output="sumstats")
    def choose(self) -> "Chooser":
        """Read files the op chose itself."""
        from gwaslab_agent.common.registry import record_input

        for name, path in zip(("ref", "ref", "other"), self.files):
            record_input(name, path)
        return self

    @op(group="ops", input="sumstats", output="sumstats")
    def outer(self) -> "Chooser":
        """Run choose as a nested op."""
        return self.choose()


def test_record_input_adds_chosen_files_to_the_outermost_step(tmp_path):
    import hashlib

    from gwaslab_agent.common.registry import record_input

    files = [tmp_path / name for name in ("a.txt", "b.txt", "c.txt")]
    for i, path in enumerate(files):
        path.write_bytes(b"x" * (i + 1))
    record_input("ref", files[0])  # outside an op: nothing to record into
    for call in ("choose", "outer"):
        obj = Chooser(files)
        getattr(obj, call)()
        steps = obj.meta["gwaslab"]["steps"]
        assert [s["op"] for s in steps] == [f"ops.{call}"]
        expected = {name: {"path": str(path),
                           "blake2b": hashlib.blake2b(str(i + 1).encode() + b"x" * (i + 1), digest_size=16).hexdigest()}
                    for name, (i, path) in (("ref", (0, files[0])), ("other", (2, files[2])))}
        assert steps[0]["inputs"] == expected  # the first file recorded under a name is kept
        assert steps[0]["params"] == {}
