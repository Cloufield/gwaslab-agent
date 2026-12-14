"""Build the argparse parser of one op from its manifest entry (ARCHITECTURE.md §4.2, §4.3)."""

from __future__ import annotations

import argparse
import json
from typing import Any, NoReturn

GLOBAL_FLAGS = ("in", "out", "quiet", "log", "threads", "dry_run")


class CliUsageError(Exception):
    """Bad command line; reported as ``UsageError`` with exit code 2."""

    exit_code = 2

    def __init__(self, message: str, *, hint_command: str | None = None) -> None:
        super().__init__(message)
        self.hint_command = hint_command

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {"type": "UsageError", "message": str(self)}
        if self.hint_command:
            out["hint"] = {"op": None, "command": self.hint_command}
        return out


class Parser(argparse.ArgumentParser):
    """ArgumentParser that raises instead of printing usage and exiting."""

    def error(self, message: str) -> NoReturn:
        raise CliUsageError(f"{self.prog}: {message}")


def _json_value(text: str) -> Any:
    try:
        return json.loads(text)
    except ValueError:
        return text


def _json_object(text: str) -> dict:
    try:
        value = json.loads(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"not valid JSON: {exc}") from exc
    if not isinstance(value, dict):
        raise argparse.ArgumentTypeError("expected a JSON object")
    return value


_SCALAR = {"int": int, "float": float, "str": str, "path": str}
NONE_WORDS = ("none", "null")


class NoneArg(str):
    """``none`` or ``null`` given for a parameter; ``execute`` turns it into ``None`` when the op accepts it."""


def _value_type(convert: Any, choices: list[Any] | None) -> Any:
    """Converter that reads ``none``/``null`` as :class:`NoneArg` and matches text choices case-insensitively."""
    by_lower = {}
    for c in choices or []:
        if isinstance(c, str):
            by_lower.setdefault(c.lower(), []).append(c)

    def parse(text: str) -> Any:
        matches = by_lower.get(text.lower(), [])
        if text not in (choices or []) and len(matches) == 1:
            return matches[0]
        if text.lower() in NONE_WORDS and text not in (choices or []) and not matches:
            return NoneArg(text)
        return convert(text)

    parse.__name__ = getattr(convert, "__name__", "value")  # argparse names the type in its messages
    return parse


def add_global_flags(parser: argparse.ArgumentParser, *, entry: dict[str, Any] | None) -> None:
    """Add the flags shared by every op command."""
    if entry is None or entry["input"] != "none":
        input_options = entry["cli"]["input_options"] if entry else []
        parser.add_argument("--in", dest="g_in", action="append", default=[], metavar="PATH",
                            help="input raw summary statistics or GSF" if input_options else
                            "input GSF file (repeat for multi-study ops)")
        for option in input_options:
            flag = option["flag"]
            parser.add_argument(flag, dest="g_" + flag[2:].replace("-", "_"), choices=option["choices"],
                                help=f"{option['description']} Default: {option['default']}.".replace("%", "%%"))
    has_out_param = entry is not None and any(p["name"] == "out" for p in entry["params"])
    if not has_out_param:
        parser.add_argument("--out", dest="g_out", default=None, metavar="PATH", help="output path")
    parser.add_argument("--quiet", dest="g_quiet", action="store_true", help="no log on stderr")
    parser.add_argument("--log", dest="g_log", default=None, metavar="PATH", help="also write the log here")
    parser.add_argument("--threads", dest="g_threads", type=int, default=None, metavar="N",
                        help="worker threads")
    parser.add_argument("--dry-run", dest="g_dry_run", action="store_true",
                        help="validate and print the resolved call; run nothing")


def build_op_parser(entry: dict[str, Any]) -> Parser:
    """Parser for ``gwaslab-agent <group> <op>``; parameters left out keep the op defaults."""
    parser = Parser(prog=entry["command"], description=entry["summary"], add_help=True,
                    allow_abbrev=False)
    for p in entry["params"]:
        name = p["name"]
        if name in GLOBAL_FLAGS and name != "out":
            continue
        kwargs: dict[str, Any] = {"dest": f"p_{name}", "default": argparse.SUPPRESS,
                                  "help": (p["description"] or "").replace("%", "%%") or None}
        ptype = p["type"]
        if ptype == "bool":
            kwargs["action"] = argparse.BooleanOptionalAction
        elif ptype in _SCALAR:
            kwargs["type"] = _value_type(_SCALAR[ptype], p["choices"])
        elif ptype.startswith("list["):
            kwargs["nargs"] = "+"
            kwargs["action"] = "extend"  # --cols P --cols MAF -> [P, MAF]
            kwargs["type"] = _value_type(_SCALAR.get(ptype[5:-1], str), p["choices"])
        elif ptype == "dict":
            kwargs["type"] = _value_type(_json_object, None)
        else:
            kwargs["type"] = _json_value  # transitional: untyped v4 parameters take JSON or text
        if p["choices"]:
            # NoneArg is not among the choices: validated against the signature in execute
            kwargs["choices"] = _Choices(p["choices"])
        if p["required"]:
            kwargs["required"] = True
        parser.add_argument(p["flag"], **kwargs)
    add_global_flags(parser, entry=entry)
    return parser


class _Choices(list):
    """Choice list that also lets :class:`NoneArg` through (``in`` is what argparse checks)."""

    def __contains__(self, value: object) -> bool:
        return isinstance(value, NoneArg) or list.__contains__(self, value)


def op_params(namespace: argparse.Namespace) -> dict[str, Any]:
    """Op keyword arguments given on the command line."""
    return {k[2:]: v for k, v in vars(namespace).items() if k.startswith("p_")}
