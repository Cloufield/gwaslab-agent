"""Dispatch v5 execution and lightweight queries against the installed op catalog."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import _gwaslab_catalog as catalog
from gwaslab_cli.build_parser import CliUsageError, Parser
from gwaslab_cli.manifest import command_index, list_styles, read_manifest
from gwaslab_cli.result import emit, error_result

LIST_KINDS = ("ops", "topics", "pipelines", "formats", "refs", "styles")
CORE_COMMANDS = ("version", "list", "search", "describe", "run", "dev")


def _search_parser() -> Parser:
    parser = Parser(prog="gwaslab search", description="Find operations by task or public name.",
                    allow_abbrev=False)
    parser.add_argument("query", nargs="?", default="")
    parser.add_argument("--topic", help="topic ID from `gwaslab list topics`")
    parser.add_argument("--input", choices=catalog.INPUT_KINDS, help="operation input kind")
    return parser


def _refs_parser() -> Parser:
    parser = Parser(prog="gwaslab list refs", description="List registered local datasets.", allow_abbrev=False)
    parser.add_argument("--kind", choices=("ref", "sumstats", "pgs"))
    parser.add_argument("--source", help="registry source, for example gwas_catalog or pgs_catalog")
    return parser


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


def _list(kind: str, args: list[str]) -> dict[str, Any]:
    if args and kind != "refs":
        raise CliUsageError(f"usage: gwaslab list {kind}")
    if kind == "ops":
        value = catalog.list_ops()
    elif kind == "topics":
        value = catalog.list_topics()
    elif kind == "formats":
        from gwaslab.io.formatbook import get_formats_list

        value = sorted(get_formats_list())
    elif kind == "refs":
        from gwaslab.common.log import log_to
        from gwaslab.reference.download import check_downloaded_ref

        filters = _refs_parser().parse_args(args)
        with log_to(sys.stderr):  # the log goes to stderr (§4.5)
            value = _plain(check_downloaded_ref(kind=filters.kind, source=filters.source))
    elif kind == "pipelines":
        value = catalog.list_pipelines()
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


def _dispatch(argv: list[str], entry: dict[str, Any] | None) -> dict[str, Any]:
    head = argv[0]
    if head.startswith("-"):
        raise _legacy_flags(argv)
    if head == "version":
        return _version()
    if head == "list":
        if len(argv) < 2 or argv[1] not in LIST_KINDS:
            raise CliUsageError(f"usage: gwaslab list {'|'.join(LIST_KINDS)}")
        return _list(argv[1], argv[2:])
    if head == "search":
        args = _search_parser().parse_args(argv[1:])
        try:
            value = catalog.search(args.query, topic=args.topic, input=args.input)
        except ValueError as exc:
            raise CliUsageError(str(exc), hint_command="gwaslab list topics") from exc
        return {"op": "search", "status": "ok", "outputs": {}, "value": value, "warnings": []}
    if head == "describe":
        try:
            if len(argv) == 2:
                value = catalog.describe(argv[1])
            elif len(argv) == 3:
                value = _resolve_command(argv[1:])
            else:
                raise CliUsageError("usage: gwaslab describe <op-id> | <group> <op> | <pipeline>")
        except ValueError as exc:
            raise CliUsageError(str(exc), hint_command="gwaslab list ops") from exc
        return {"op": "describe", "status": "ok", "outputs": {}, "value": value, "warnings": []}
    if head == "run":
        from gwaslab_cli.run_pipeline import run_pipeline

        return run_pipeline(argv[1:])
    if head == "dev":
        from gwaslab_cli import dev

        sub = argv[1] if len(argv) > 1 else ""
        check = "--check" in argv[2:]
        root = Path(argv[argv.index("--root") + 1]) if "--root" in argv else Path.cwd()
        if sub == "manifest":
            return dev.cmd_manifest(check, root)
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
    if entry is None:
        raise CliUsageError(f"unknown command {head}; run `gwaslab --help` or `gwaslab list ops`",
                            hint_command="gwaslab list ops")
    from gwaslab_cli.execute import run_op

    return run_op(entry, argv[2:])


def _resolve_command(argv: list[str]) -> dict[str, Any]:
    commands = command_index(read_manifest()["ops"])
    head = argv[0]
    if len(argv) == 1 or argv[1].startswith("-"):
        if any(group == head for group, _ in commands):
            raise CliUsageError(f"usage: gwaslab {head} <op>", hint_command=f"gwaslab {head} --help")
    else:
        entry = commands.get((head, argv[1].replace("_", "-")))
        if entry is not None:
            return entry
    raise CliUsageError(f"unknown command {' '.join(argv[:2])}; run `gwaslab list ops`",
                        hint_command="gwaslab list ops")


def _op_id(argv: list[str]) -> str | None:
    head = argv[0]
    if head.startswith("-"):
        return None
    if head in ("run", "search", "describe", "version"):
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
        entry = None
        if not argv[0].startswith("-") and argv[0] not in CORE_COMMANDS:
            entry = _resolve_command(argv)
            op_id = entry["id"]
        result = _dispatch(argv, entry)
    except Exception as exc:  # noqa: BLE001 — top-level CLI guard: every failure becomes one JSON result
        result, code = error_result(op_id, exc)
        if code == 1:
            import traceback

            traceback.print_exc(file=sys.stderr)
        emit(result)
        return code
    if op_id == "reference.download_datasets" and not result.get("dry_run"):
        failed = sum(item["status"] == "error" for item in result["value"])
        if failed:
            from gwaslab.common.errors import OpError

            failure, code = error_result(op_id, OpError(f"{failed} of {len(result['value'])} datasets failed"))
            emit({**result, **failure})
            return code
    emit(result)
    return 0


USAGE = (
    "usage: gwaslab <group> <op> [--in PATH] [--out PATH] [params] [--quiet] [--log PATH] [--threads N] [--dry-run]\n"
    "       gwaslab run <pipeline.yaml|builtin> [--in NAME=PATH]... [--out-dir DIR] [--set KEY=VALUE]... [--resume]\n"
    "       gwaslab list ops|topics|pipelines|formats|refs|styles\n"
    "       gwaslab list refs [--kind ref|sumstats|pgs] [--source SOURCE]\n"
    "       gwaslab search [QUERY] [--topic TOPIC] [--input none|sumstats|multi]\n"
    "       gwaslab describe <op-id> | <group> <op> | <pipeline>\n"
    "       gwaslab version\n"
    "       gwaslab dev manifest|skill-ref|docs|structure [--check] | check | audit OP_ID\n"
)


def _help(argv: list[str]) -> int:
    """``--help``: human-readable usage on stderr (agents use ``describe``)."""
    if argv and argv[0].startswith("-"):  # v4 flags with --help
        result, code = error_result(None, _legacy_flags(argv))
        emit(result)
        return code
    try:
        if argv and argv[0] == "search":
            _search_parser().print_help(file=sys.stderr)
            return 0
        if argv[:2] == ["list", "refs"]:
            _refs_parser().print_help(file=sys.stderr)
            return 0
        if argv and argv[0] not in CORE_COMMANDS and not argv[1].startswith("-"):
            from gwaslab_cli.build_parser import build_op_parser

            entry = _resolve_command(argv)
            build_op_parser(entry).print_help(file=sys.stderr)
            return 0
        ops = read_manifest()["ops"]
        if argv and argv[0] not in CORE_COMMANDS:
            group = argv[0]
            paths = {path for path in command_index(ops) if path[0] == group}
            if not paths:
                _resolve_command(argv)
            sys.stderr.write(f"usage: gwaslab {group} <op>\n" +
                             "".join(f"  {name}\n" for _, name in sorted(paths)))
            return 0
    except CliUsageError as exc:
        result, code = error_result(None, exc)
        emit(result)
        return code
    groups = sorted({o["command"].split()[1] for o in ops})
    sys.stderr.write(USAGE + f"groups: {', '.join(groups)}\n")
    return 0
