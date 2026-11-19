"""L0 schema: the STATUS tables of the docs page, generated from the registry.

``docs/StatusCode.md`` holds the output between ``<!-- status:NAME -->`` and
``<!-- /status:NAME -->`` markers; ``sync_status_page`` rewrites them and
``test/schema/test_status.py`` checks that the page is in sync (ARCHITECTURE §3 ``schema/status``:
the docs page is generated from ``FIELDS``).
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Dict

from gwaslab.schema.status.fields import FIELDS, PRESETS, RESETS
from gwaslab.schema.status.legacy import LEGACY_MERGES


def _value_list(f) -> str:
    if f.kind == "bits":
        return "<br>".join(f"`0x{v:0{f.width}X}` `{n}`" for n, v in f.values.items())
    return "<br>".join(f"`{v:X}` `{n}`" for n, v in f.values.items() if v)


def _fields() -> str:
    rows = ["| Hex digit | Field | Kind | Values | Meaning | Written by |", "|---|---|---|---|---|---|"]
    for f in sorted(FIELDS.values(), key=lambda f: -f.digit):
        digit = f"{f.digit + f.width - 1}–{f.digit}" if f.width > 1 else str(f.digit)
        kind = "bits" if f.kind == "bits" else "state"
        owners = ", ".join(f"`{o}`" for o in f.owners)
        rows.append(f"| {digit} | `{f.name}` | {kind} | {_value_list(f)} | {f.doc} | {owners} |")
    return "\n".join(rows)


def _layout() -> str:
    cols = []
    for f in sorted(FIELDS.values(), key=lambda f: -f.digit):
        label = f"{f.digit + f.width - 1}–{f.digit}" if f.width > 1 else str(f.digit)
        cols.append((label, f.name))
    width = [max(len(a), len(b)) for a, b in cols]
    top = "  ".join(a.ljust(w) for (a, _), w in zip(cols, width)).rstrip()
    bottom = "  ".join(b.ljust(w) for (_, b), w in zip(cols, width)).rstrip()
    return f"```\n{top}\n{bottom}\n```"


def _cond(name, cond) -> str:
    if name == "preset":
        return " and ".join(f"preset `{p}`" for p in ([cond] if isinstance(cond, str) else cond))
    if isinstance(cond, (list, tuple)):
        return f"`{name}` in " + ", ".join(f"`{c}`" for c in cond)
    return f"`{name}` = `{cond}`"


def _presets() -> str:
    rows = ["| Preset | True when (alternatives are OR, conditions within one are AND) |", "|---|---|"]
    for name, alternatives in PRESETS.items():
        alts = [" and ".join(_cond(k, v) for k, v in conds.items()) for conds in alternatives]
        rows.append(f"| `{name}` | " + "<br>**or** ".join(alts) + " |")
    return "\n".join(rows)


def _resets() -> str:
    rows = ["| Writing | Resets to `0` (on the rows where a checked value changes; every written row with `data_changed=True`) |", "|---|---|"]
    for name, targets in RESETS.items():
        shown = [f"`{t}`" if ":" not in t else "`snpid` (built values only)" for t in targets]
        rows.append(f"| `{name}` | {', '.join(shown)} |")
    return "\n".join(rows)


def _when(digit: int, values) -> str:
    others = sorted(set(range(10)) - set(values))
    if len(others) == 1:
        return f"digit {digit} ≠ {others[0]}"
    return f"digit {digit} in {', '.join(map(str, values))}"


def _merges() -> str:
    rows = ["| v4 digit | Value | Only when | Why |", "|---|---|---|---|"]
    for digit, value, when, why in LEGACY_MERGES:
        d = "1–2" if digit == 1 else str(digit)
        v = "other" if value is None else f"`{value}`"
        w = "" if when is None else _when(*when)
        rows.append(f"| {d} | {v} | {w} | {why} |")
    return "\n".join(rows)


def status_doc_blocks() -> Dict[str, str]:
    """The generated markdown of each block of the STATUS docs page."""
    return {"layout": _layout(), "fields": _fields(), "resets": _resets(), "presets": _presets(),
            "merges": _merges()}


def sync_status_page(path, check: bool = False) -> bool:
    """Rewrite the generated blocks of ``path``; with ``check``, only report whether they differ.

    Returns True when the page was (or, with ``check``, would be) changed.
    """
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    new = text
    for name, body in status_doc_blocks().items():
        pattern = re.compile(rf"(<!-- status:{name} -->\n)(?:.*?\n)?(<!-- /status:{name} -->)", re.S)
        if not pattern.search(new):
            raise ValueError(f"{path} has no <!-- status:{name} --> block")
        new = pattern.sub(lambda m: m.group(1) + body + "\n" + m.group(2), new)
    if new != text and not check:
        path.write_text(new, encoding="utf-8")
    return new != text
