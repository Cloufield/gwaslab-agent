"""Every op gives the same table through the Python API and the CLI (ARCHITECTURE.md §5.7, L4–L5).

Both sides start from the same GSF. The Python side calls the method on ``load_gsf``; the CLI
side runs ``gwaslab <group> <op> --in X --out Y`` in-process (``gwaslab_cli.v5.main``), which
parses the flags from the manifest and writes a GSF. The two tables must have the same
content checksum (``pipeline.outputs.table_checksum``, stable across the GSF round trip).

Every sumstats → sumstats op in the manifest is either in ``CASES`` or in ``EXCLUDED`` with
the reason; a new op fails ``test_every_sumstats_op_is_covered`` until it is placed.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from _support.op_cases import CASES, EXCLUDED, build_inputs
from gwaslab.common.registry import MANIFEST_PATH, load_manifest
from gwaslab.pipeline.outputs import table_checksum

MANIFEST = {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}

def _cli_args(entry: dict[str, Any], kwargs: dict[str, Any]) -> list[str]:
    """Render keyword arguments as the op's CLI flags (from the manifest)."""
    by_name = {p["name"]: p for p in entry["params"]}
    args: list[str] = []
    for name, value in kwargs.items():
        p = by_name[name]
        flag = p["flag"]
        if p["type"] == "bool":
            args.append(flag if value else "--no-" + flag[2:])
        elif isinstance(value, (list, tuple)):
            args += [flag, *map(str, value)]
        elif isinstance(value, dict):
            args += [flag, json.dumps(value)]
        else:
            args += [flag, str(value)]
    return args


@pytest.fixture(scope="module")
def gsfs(tmp_path_factory):
    from gwaslab.sumstats.sumstats import load_gsf

    paths = build_inputs(tmp_path_factory.mktemp("parity"))
    return {key: (path, load_gsf(path, verbose=False)) for key, path in paths.items()}


def _python(entry: dict[str, Any], baseline, kwargs: dict[str, Any]) -> str:
    obj = baseline.copy()
    method = entry["qualname"].split(".")[-1]
    result = getattr(obj, method)(**kwargs)
    if isinstance(result, tuple) and result and hasattr(result[0], "data"):
        result = result[0]
    return table_checksum(result if result is not None and hasattr(result, "data") else obj)


def _cli(entry: dict[str, Any], gsf: Path, kwargs: dict[str, Any], out: Path, capsys) -> str:
    from gwaslab.sumstats.sumstats import load_gsf
    from gwaslab_cli import v5

    group, name = entry["id"].split(".", 1)
    argv = [group, name.replace("_", "-"), "--in", str(gsf), "--out", str(out), "--quiet",
            *_cli_args(entry, kwargs)]
    capsys.readouterr()
    code = v5.main(argv)
    printed = capsys.readouterr().out.strip().splitlines()
    assert len(printed) == 1, printed
    result = json.loads(printed[0])
    assert code == 0 and result["status"] == "ok", result
    return table_checksum(load_gsf(str(out), verbose=False))


@pytest.mark.parametrize("case", sorted(CASES))
def test_api_and_cli_give_the_same_table(case, gsfs, tmp_path, capsys):
    op_id = case.split("[")[0]
    which, kwargs = CASES[case]
    entry = MANIFEST[op_id]
    path, baseline = gsfs[which]
    assert _python(entry, baseline, kwargs) == _cli(entry, path, kwargs, tmp_path / "out.gsf", capsys)


def test_every_sumstats_op_is_covered():
    ops = {i for i, o in MANIFEST.items() if o["input"] == "sumstats" and o["output"] == "sumstats"}
    covered = {c.split("[")[0] for c in CASES} | set(EXCLUDED)
    assert ops - covered == set(), "add these ops to CASES or EXCLUDED"
    assert covered - ops == set(), "these ops are gone or changed kind"
    assert not ({c.split("[")[0] for c in CASES} & set(EXCLUDED))
