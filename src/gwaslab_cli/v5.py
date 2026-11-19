"""v5 command dispatcher (ARCHITECTURE.md §4.3).

``gwaslab <group> <op> ...``, ``run``, ``list``, ``describe``, ``version`` and ``dev``. Every
invocation prints exactly one JSON object on stdout and exits with the code of §4.5.
``list ops``, ``describe`` and ``version`` import no ``gwaslab`` module.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

from gwaslab_cli.build_parser import CliUsageError
from gwaslab_cli.manifest import GROUPS, list_pipelines, list_styles, read_manifest, read_pipeline
from gwaslab_cli.result import emit, error_result

LIST_KINDS = ("ops", "pipelines", "formats", "refs", "styles")


def _find(manifest: dict[str, Any], op_id: str) -> dict[str, Any]:
    for o in manifest["ops"]:
        if o["id"] == op_id:
            return o
    raise CliUsageError(f"unknown op {op_id}; run `gwaslab list ops`", hint_command="gwaslab list ops")


def _version() -> dict[str, Any]:
    """Installed package version from the distribution metadata (no ``gwaslab`` import)."""
    from importlib.metadata import PackageNotFoundError, version

    try:
        value = version("gwaslab")
    except PackageNotFoundError:
        value = None
    return {"op": "version", "status": "ok", "outputs": {}, "value": value, "warnings": []}


def _legacy_flags(argv: list[str]) -> CliUsageError:
    """The v4 flag CLI (``gwaslab --input ... --qc ...``) was removed (ARCHITECTURE.md §9)."""
    return CliUsageError(
        f"the v4 flag CLI was removed ({argv[0]} ...); use `gwaslab run <pipeline>` for a fixed "
        "workflow (`gwaslab list pipelines`) or `gwaslab <group> <op>` for one step "
        "(`gwaslab list ops`)",
        hint_command="gwaslab list pipelines")


def _list(kind: str) -> dict[str, Any]:
    if kind == "ops":
        manifest = read_manifest()
        value = [{"id": o["id"], "command": o["command"], "input": o["input"], "output": o["output"],
                  "summary": o["summary"]} for o in manifest["ops"]]
    elif kind == "formats":
        from gwaslab.reference.common_data import get_formats_list

        value = sorted(get_formats_list())
    elif kind == "refs":
        from gwaslab.common.log import log_to
        from gwaslab.reference.download import check_downloaded_ref

        with log_to(sys.stderr):  # the log goes to stderr (§4.5)
            value = _plain(check_downloaded_ref())
    elif kind == "pipelines":
        value = list_pipelines()
    else:  # styles: plot themes in gwaslab/viz/themes (§8 step 8b.1)
        value = list_styles()
    return {"op": f"list.{kind}", "status": "ok", "outputs": {}, "value": value, "warnings": []}


def _plain(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    return str(value)


def _dispatch(argv: list[str]) -> dict[str, Any]:
    head = argv[0]
    if head.startswith("-"):
        raise _legacy_flags(argv)
    if head == "version":
        return _version()
    if head == "list":
        if len(argv) != 2 or argv[1] not in LIST_KINDS:
            raise CliUsageError(f"usage: gwaslab list {'|'.join(LIST_KINDS)}")
        return _list(argv[1])
    if head == "describe":
        if len(argv) != 2:
            raise CliUsageError("usage: gwaslab describe <group>.<op> | <pipeline>")
        if "." in argv[1] and not argv[1].endswith((".yaml", ".yml")):
            entry = _find(read_manifest(), argv[1])
        else:
            entry = read_pipeline(argv[1])
            if entry is None:
                raise CliUsageError(f"unknown op or pipeline {argv[1]}; run `gwaslab list ops` or `gwaslab list pipelines`")
        return {"op": "describe", "status": "ok", "outputs": {}, "value": entry, "warnings": []}
    if head == "run":
        from gwaslab_cli.run_pipeline import run_pipeline

        return run_pipeline(argv[1:])
    if head == "dev":
        from gwaslab_cli import dev

        sub = argv[1] if len(argv) > 1 else ""
        check = "--check" in argv[2:]
        root = Path(argv[argv.index("--root") + 1]) if "--root" in argv else Path.cwd()
        if sub == "manifest":
            return dev.cmd_manifest(check)
        if sub == "skill-ref":
            return dev.cmd_skill_ref(check, root)
        if sub == "docs":
            return dev.cmd_docs(check, root)
        if sub == "check":
            return dev.cmd_check(root)
        if sub == "audit":
            if len(argv) < 3 or argv[2].startswith("-"):
                raise CliUsageError("usage: gwaslab dev audit OP_ID [--no-run] [--root DIR]")
            from gwaslab_cli.audit import cmd_audit

            return cmd_audit(argv[2], root, run="--no-run" not in argv[3:])
        if sub == "structure":
            from gwaslab_cli.structure import cmd_structure

            return cmd_structure(check, "--write-baseline" in argv[2:], root)
        raise CliUsageError("usage: gwaslab dev manifest|skill-ref|docs|structure [--check] [--root DIR] | check | audit OP_ID")
    if head not in GROUPS:
        raise CliUsageError(f"unknown command {head}; run `gwaslab --help` or `gwaslab list ops`",
                            hint_command="gwaslab list ops")
    if len(argv) < 2 or argv[1].startswith("-"):
        ops = [o["command"] for o in read_manifest()["ops"] if o["group"] == head]
        raise CliUsageError(f"usage: gwaslab {head} <op>; ops: {', '.join(ops)}")
    entry = _find(read_manifest(), f"{head}.{argv[1].replace('-', '_')}")
    from gwaslab_cli.execute import run_op

    return run_op(entry, argv[2:])


def _op_id(argv: list[str]) -> str | None:
    head = argv[0]
    if head.startswith("-"):
        return None
    if head in ("run", "version"):
        return head
    return ".".join(a.replace("-", "_") for a in argv[:2])


def main(argv: list[str]) -> int:
    """Run a v5 command; print the JSON result; return the exit code."""
    if not argv or argv[0] in ("-h", "--help"):
        return _help([])
    op_id = _op_id(argv)
    if "-h" in argv[1:] or "--help" in argv[1:]:
        return _help(argv)
    try:
        result = _dispatch(argv)
    except Exception as exc:  # noqa: BLE001 — top-level CLI guard: every failure becomes one JSON result
        result, code = error_result(op_id, exc)
        if code == 1:
            import traceback

            traceback.print_exc(file=sys.stderr)
        emit(result)
        return code
    emit(result)
    return 0


USAGE = (
    "usage: gwaslab <group> <op> [--in PATH] [--out PATH] [params] [--quiet] [--log PATH] [--threads N] [--dry-run]\n"
    "       gwaslab run <pipeline.yaml|builtin> [--in NAME=PATH]... [--out-dir DIR] [--set KEY=VALUE]... [--resume]\n"
    "       gwaslab list ops|pipelines|formats|refs|styles\n"
    "       gwaslab describe <group>.<op> | <pipeline>\n"
    "       gwaslab version\n"
    "       gwaslab dev manifest|skill-ref|docs|structure [--check] | check | audit OP_ID\n"
    f"groups: {', '.join(GROUPS)}\n"
)


def _help(argv: list[str]) -> int:
    """``--help``: human-readable usage on stderr (agents use ``describe``)."""
    if argv and argv[0].startswith("-"):  # v4 flags with --help
        result, code = error_result(None, _legacy_flags(argv))
        emit(result)
        return code
    try:
        if len(argv) >= 2 and argv[0] in GROUPS and not argv[1].startswith("-"):
            from gwaslab_cli.build_parser import build_op_parser

            entry = _find(read_manifest(), f"{argv[0]}.{argv[1].replace('-', '_')}")
            build_op_parser(entry).print_help(file=sys.stderr)
            return 0
    except CliUsageError as exc:
        result, code = error_result(None, exc)
        emit(result)
        return code
    sys.stderr.write(USAGE)
    return 0
