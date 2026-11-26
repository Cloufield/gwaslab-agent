"""L0 schema: the STATUS references of the docs page, generated from the registry.

``docs/StatusCode.md`` holds the output between ``<!-- status:NAME -->`` and
``<!-- /status:NAME -->`` markers; ``sync_status_page`` rewrites them and
``test/schema/test_status.py`` checks that the page is in sync (ARCHITECTURE §3 ``schema/status``:
the docs page is generated from ``FIELDS``).
"""
from __future__ import annotations

import re
from html import escape
from pathlib import Path
from typing import Dict

from gwaslab_agent.schema.status.code import new_status, set_status
from gwaslab_agent.schema.status.fields import FIELDS, PRESETS, RESETS, Field
from gwaslab_agent.schema.status.legacy import LEGACY_MERGES


def _digit_label(field: Field) -> str:
    if field.width == 1:
        return str(field.digit)
    return f"{field.digit + field.width - 1}–{field.digit}"


def _fields() -> str:
    entries = []
    for field in sorted(FIELDS.values(), key=lambda field: -field.digit):
        name = escape(field.name)
        is_bits = field.kind == "bits"
        kind = "Flags" if is_bits else "State"
        values = {"none": 0, **field.values} if is_bits else field.values
        values_html = []
        for label, value in values.items():
            number = f"0x{value:0{field.width}X}" if is_bits else f"{value:X}"
            values_html.append(f"<li><code>{number}</code> <code>{escape(label)}</code></li>")
        owners = ", ".join(f"`{owner}`" for owner in field.owners)
        entries.append("\n".join([
            '<details class="status-field" markdown="1">',
            f'<summary><code>{name}</code><span>{kind} · {_digit_label(field)}</span></summary>',
            f'<div id="status-field-{name}" class="status-field__body" markdown="1">',
            '', field.doc, '',
            '<ul class="status-field__values">', *values_html, '</ul>',
            '', f'**Written by** {owners}', '',
            '</div>',
            '</details>',
        ]))
    return "\n\n".join(entries)


def _layout() -> str:
    example = set_status(
        new_status(1), chr="valid", pos="valid", allele="snp",
        align="match", source="fasta", strand="not_applicable",
    )
    code = int(example.iloc[0])
    lines = [
        '<div class="status-layout">',
        '<div class="status-layout__heading">'
        f'<strong>Example field code</strong><code>0x{code:016X}</code></div>',
        '<ol class="status-layout__digits" role="list">',
    ]
    for field in sorted(FIELDS.values(), key=lambda field: -field.digit):
        name = escape(field.name)
        value = (code >> field.shift) & field.mask
        value_class = ' class="status-layout__set"' if value else ''
        lines.append(
            f'<li><a href="#status-field-{name}"><span>Digit {_digit_label(field)}</span>'
            f'<code{value_class}>{value:0{field.width}X}</code><code>{name}</code></a></li>'
        )
    lines.extend(["</ol>", "</div>"])
    return "\n".join(lines)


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
