"""Dispatch v5 execution and lightweight queries against the installed op catalog."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import _gwaslab_agent_catalog as catalog
from gwaslab_agent_cli.build_parser import CliUsageError, Parser
from gwaslab_agent_cli.manifest import command_index, list_styles, read_manifest
from gwaslab_agent_cli.result import emit, error_result

LIST_KINDS = ("ops", "topics", "pipelines", "formats", "refs", "styles")
CORE_COMMANDS = ("version", "list", "search", "describe", "run", "dev")


def _search_parser() -> Parser:
    parser = Parser(prog="gwaslab-agent search", description="Find operations by task or public name.",
                    allow_abbrev=False)
    parser.add_argument("query", nargs="?", default="")
    parser.add_argument("--topic", help="topic ID from `gwaslab-agent list topics`")
    parser.add_argument("--input", choices=catalog.INPUT_KINDS, help="operation input kind")
    return parser


def _refs_parser() -> Parser:
    parser = Parser(prog="gwaslab-agent list refs", description="List registered local datasets.", allow_abbrev=False)
    parser.add_argument("--kind", choices=("ref", "sumstats", "pgs"))
    parser.add_argument("--source", help="registry source, for example gwas_catalog or pgs_catalog")
    return parser


def _version() -> dict[str, Any]:
    """Installed package version from the distribution metadata, else the manifest (no ``gwaslab`` import)."""
    from importlib.metadata import PackageNotFoundError, version

    try:
        value = version("gwaslab-agent")
    except PackageNotFoundError:  # a source checkout on PYTHONPATH: the version the manifest was built from
        value = catalog.read_manifest().get("gwaslab_version")
    return {"op": "version", "status": "ok", "outputs": {}, "value": value, "warnings": []}


def _legacy_flags(argv: list[str]) -> CliUsageError:
    """The v4 flag CLI (``gwaslab-agent --input ... --qc ...``) was removed (ARCHITECTURE.md §9)."""
    return CliUsageError(
        f"the v4 flag CLI was removed ({argv[0]} ...); use `gwaslab-agent run <pipeline>` for a fixed "
        "workflow (`gwaslab-agent list pipelines`) or `gwaslab <group> <op>` for one step "
        "(`gwaslab-agent list ops`)",
        hint_command="gwaslab-agent list pipelines")


def _list(kind: str, args: list[str]) -> dict[str, Any]:
    if args and kind != "refs":
        raise CliUsageError(f"usage: gwaslab-agent list {kind}")
    if kind == "ops":
        value = catalog.list_ops()
    elif kind == "topics":
        value = catalog.list_topics()
    elif kind == "formats":
        value = catalog.list_formats()  # reads the formatbook JSON without importing gwaslab
    elif kind == "refs":
        from gwaslab_agent.common.log import log_to
        from gwaslab_agent.reference.download import check_downloaded_ref

        filters = _refs_parser().parse_args(args)
        with log_to(sys.stderr):  # the log goes to stderr (§4.5)
            value = _plain(check_downloaded_ref(kind=filters.kind, source=filters.source))
    elif kind == "pipelines":
        value = catalog.list_pipelines()
    else:  # styles: plot themes in gwaslab_agent/viz/themes (§8 step 8b.1)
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
        if len(argv) > 1:
            raise CliUsageError("usage: gwaslab-agent version (takes no arguments)")
        return _version()
    if head == "list":
        if len(argv) < 2 or argv[1] not in LIST_KINDS:
            raise CliUsageError(f"usage: gwaslab-agent list {'|'.join(LIST_KINDS)}")
        return _list(argv[1], argv[2:])
    if head == "search":
        args = _search_parser().parse_args(argv[1:])
        try:
            value = catalog.search(args.query, topic=args.topic, input=args.input)
        except ValueError as exc:
            raise CliUsageError(str(exc), hint_command="gwaslab-agent list topics") from exc
        return {"op": "search", "status": "ok", "outputs": {}, "value": value, "warnings": []}
    if head == "describe":
        if any(a.startswith("-") for a in argv[1:]):
            flags = " ".join(a for a in argv[1:] if a.startswith("-"))
            raise CliUsageError(f"gwaslab-agent describe takes no flags, got {flags}; "
                                "usage: gwaslab-agent describe <op-id> | <group> <op> | <pipeline>")
        try:
            if len(argv) == 2:
                value = catalog.describe(argv[1])
            elif len(argv) == 3:
                value = _resolve_command(argv[1:])
            else:
                raise CliUsageError("usage: gwaslab-agent describe <op-id> | <group> <op> | <pipeline>")
        except ValueError as exc:
            raise CliUsageError(str(exc), hint_command="gwaslab-agent list ops") from exc
        return {"op": "describe", "status": "ok", "outputs": {}, "value": value, "warnings": []}
    if head == "run":
        from gwaslab_agent_cli.run_pipeline import run_pipeline

        return run_pipeline(argv[1:])
    if head == "dev":
        return _dev(argv[1:])
    if entry is None:
        raise CliUsageError(f"unknown command {head}; run `gwaslab-agent --help` or `gwaslab-agent list ops`",
                            hint_command="gwaslab-agent list ops")
    from gwaslab_agent_cli.execute import run_op

    return run_op(entry, argv[2:])


DEV_COMMANDS = ("formatbook", "manifest", "skill-ref", "docs", "structure", "check", "audit")
DEV_USAGE = ("usage: gwaslab-agent dev formatbook|manifest|skill-ref|docs [--check] [--root DIR]\n"
             "       gwaslab-agent dev structure [--check | --write-baseline] [--root DIR]\n"
             "       gwaslab-agent dev check [--root DIR]\n"
             "       gwaslab-agent dev audit OP_ID [--no-run] [--root DIR]")


def _dev_parser() -> Parser:
    parser = Parser(prog="gwaslab-agent dev", usage=DEV_USAGE[len("usage: "):], add_help=False, allow_abbrev=False)
    parser.add_argument("sub", choices=DEV_COMMANDS)
    parser.add_argument("op_id", nargs="?")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--write-baseline", dest="write_baseline", action="store_true")
    parser.add_argument("--no-run", dest="no_run", action="store_true")
    parser.add_argument("--root", type=Path, default=None, metavar="DIR")
    return parser


def _dev(argv: list[str]) -> dict[str, Any]:
    """``gwaslab-agent dev ...``: maintainer generators and checks, run from the repository root."""
    if not argv:
        raise CliUsageError(DEV_USAGE)
    ns = _dev_parser().parse_args(argv)
    sub, root = ns.sub, ns.root or Path.cwd()
    allowed = {"formatbook": {"check"}, "manifest": {"check"}, "skill-ref": {"check"}, "docs": {"check"},
               "structure": {"check", "write_baseline"}, "check": set(), "audit": {"no_run", "op_id"}}[sub]
    given = {k for k in ("check", "write_baseline", "no_run", "op_id") if getattr(ns, k)}
    if given - allowed:
        names = {"check": "--check", "write_baseline": "--write-baseline", "no_run": "--no-run", "op_id": "OP_ID"}
        extra = ", ".join(names[k] for k in sorted(given - allowed))
        raise CliUsageError(f"gwaslab-agent dev {sub} does not take {extra}\n{DEV_USAGE}")
    if sub == "audit" and not ns.op_id:
        raise CliUsageError("usage: gwaslab-agent dev audit OP_ID [--no-run] [--root DIR]")
    writes = sub == "audit" or (sub in ("formatbook", "manifest", "skill-ref", "docs") and not ns.check) or ns.write_baseline
    if writes and not (root / "docs").is_dir():
        raise CliUsageError(f"{root.resolve()} has no docs/ folder; run `gwaslab-agent dev {sub}` from the repository "
                            "root or pass --root REPO (only --check runs elsewhere)")
    from gwaslab_agent_cli import dev

    if sub == "formatbook":
        from gwaslab_agent_cli.formatbook_build import cmd_formatbook

        return cmd_formatbook(ns.check, root)
    if sub == "manifest":
        return dev.cmd_manifest(ns.check, root)
    if sub == "skill-ref":
        return dev.cmd_skill_ref(ns.check, root)
    if sub == "docs":
        return dev.cmd_docs(ns.check, root)
    if sub == "check":
        return dev.cmd_check(root)
    if sub == "audit":
        from gwaslab_agent_cli.audit import cmd_audit

        return cmd_audit(ns.op_id, root, run=not ns.no_run)
    from gwaslab_agent_cli.structure import cmd_structure

    return cmd_structure(ns.check, ns.write_baseline, root)


def _resolve_command(argv: list[str]) -> dict[str, Any]:
    commands = command_index(read_manifest()["ops"])
    head = argv[0]
    if len(argv) == 1 or argv[1].startswith("-"):
        if any(group == head for group, _ in commands):
            raise CliUsageError(f"usage: gwaslab-agent {head} <op>", hint_command=f"gwaslab-agent {head} --help")
    else:
        entry = commands.get((head, argv[1].replace("_", "-")))
        if entry is not None:
            return entry
    raise CliUsageError(f"unknown command {' '.join(argv[:2])}; run `gwaslab-agent list ops`",
                        hint_command="gwaslab-agent list ops")


def _op_id(argv: list[str]) -> str | None:
    head = argv[0]
    if head.startswith("-"):
        return None
    if head in ("run", "search", "describe", "version"):
        return head
    return ".".join(a.replace("-", "_") for a in argv[:2])


def main(argv: list[str]) -> int:
    """Run a v5 command; print the JSON result; return the exit code.

    ``gwaslab``, ``--help`` and ``<group> --help`` print help on stderr and nothing on stdout.
    """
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
    except KeyboardInterrupt:
        emit({"op": op_id, "status": "error", "error": {"type": "Interrupted", "message": "interrupted (Ctrl-C)"}})
        return 130
    except SystemExit as exc:  # an op called sys.exit(): still one JSON result
        if exc.code in (0, None):
            emit({"op": op_id, "status": "ok", "outputs": {}, "value": None,
                  "warnings": ["the op exited early (sys.exit(0)) without a result"]})
            return 0
        emit({"op": op_id, "status": "error",
              "error": {"type": "SystemExit", "message": f"the op exited with code {exc.code}"}})
        return 1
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
            from gwaslab_agent.common.errors import OpError

            failure, code = error_result(op_id, OpError(f"{failed} of {len(result['value'])} datasets failed"))
            emit({**result, **failure})
            return code
    emit(result)
    return 0


USAGE = (
    "usage: gwaslab-agent <group> <op> [--in PATH] [--out PATH] [params] [--quiet] [--log PATH] [--threads N] [--dry-run]\n"
    "       gwaslab-agent run <pipeline.yaml|builtin> [--in NAME=PATH]... [--out-dir DIR] [--set KEY=VALUE]... [--resume]\n"
    "       gwaslab-agent list ops|topics|pipelines|formats|refs|styles\n"
    "       gwaslab-agent list refs [--kind ref|sumstats|pgs] [--source SOURCE]\n"
    "       gwaslab-agent search [QUERY] [--topic TOPIC] [--input none|sumstats|multi]\n"
    "       gwaslab-agent describe <op-id> | <group> <op> | <pipeline>\n"
    "       gwaslab-agent version\n"
    "       gwaslab-agent dev formatbook|manifest|skill-ref|docs [--check] [--root DIR]\n"
    "       gwaslab-agent dev structure [--check | --write-baseline] [--root DIR]\n"
    "       gwaslab-agent dev check [--root DIR] | audit OP_ID [--no-run] [--root DIR]\n"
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
            from gwaslab_agent_cli.build_parser import build_op_parser

            entry = _resolve_command(argv)
            build_op_parser(entry).print_help(file=sys.stderr)
            return 0
        ops = read_manifest()["ops"]
        if argv and argv[0] not in CORE_COMMANDS:
            group = argv[0]
            paths = {path: e for path, e in command_index(ops).items() if path[0] == group}
            if not paths:
                _resolve_command(argv)
            sys.stderr.write(f"usage: gwaslab-agent {group} <op>\n" + "".join(
                f"  {name}\n" if e["command"].split()[-1] == name
                else f"  {name} (alias of {e['command'].split()[-1]})\n"
                for (_, name), e in sorted(paths.items())))
            return 0
    except CliUsageError as exc:
        result, code = error_result(None, exc)
        emit(result)
        return code
    groups = sorted({o["command"].split()[1] for o in ops})
    sys.stderr.write(USAGE + f"groups: {', '.join(groups)}\n")
    return 0
