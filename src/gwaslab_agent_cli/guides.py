"""Task guides (``docs/guides/<stage>/<slug>.md``): directives, checks and skill export.

A guide is a hand-written page with YAML front matter that names the ops it explains. The
front matter and a fixed section order let the same page feed three outputs:

- the docs site: ``gwaslab-agent dev docs`` writes the rendered directives into the page itself,
  between ``<!-- gl:KIND ARGS -->`` and ``<!-- /gl -->`` (:func:`fill_guides`), so any
  builder (zensical, mkdocs) and GitHub show them; ``--check`` fails when a block is stale;
- the agent skill: ``gwaslab-agent dev skill-ref`` writes :func:`render_skill_task` of every
  guide with ``skill: true`` to ``references/tasks/<slug>.md``;
- checks: ``gwaslab-agent dev docs --check`` runs :func:`check_guides`.

Directives (write the opening comment; ``gwaslab-agent dev docs`` adds the content and the end
marker):

``<!-- gl:summary -->``
    Op card(s) for the ``ops`` of the front matter: CLI command, Python call, input,
    output, needed columns, requirements, link to the full parameter table.
``<!-- gl:requirements OP -->``
    Bullet list of the needed columns and requirements of ``OP`` from the manifest.
``<!-- gl:options OP NAME... -->``
    Table of the named parameters of ``OP`` (Python name, CLI flag, default, description).
"""

from __future__ import annotations

import json
import re
import shlex
import textwrap
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import urlsplit

GUIDES_DIR = Path("docs/guides")

#: stage -> title; the folder under docs/guides and the nav section
STAGES: dict[str, str] = {
    "load-save": "Load and save",
    "qc": "Quality control",
    "harmonize": "Harmonization",
    "loci": "Loci and variants",
    "analysis": "Analysis",
    "plot": "Plotting",
    "reference-data": "Reference data",
}

REQUIRED_KEYS = ("title", "summary", "ops", "stage", "skill")

#: H2 sections of a guide, in this order (all required)
SECTIONS = ("When to use", "Quick start", "Before you start", "Recipes", "Key options",
            "Troubleshooting", "See also")
#: optional sections and the required section each follows; required once a page's ops are audited
OPTIONAL_SECTIONS = {"How it works": "Before you start"}
#: a step of "How it works" names the start of the log line it prints: `log: text`
#: (`log?: text` when the step runs only with some option or input)
_STEP_ANCHOR = re.compile(r"`log(\?)?:\s*([^`]+)`")


def _section_order() -> list[str]:
    order = list(SECTIONS)
    for name, after in OPTIONAL_SECTIONS.items():
        order.insert(order.index(after) + 1, name)
    return order


def section(body: str, name: str) -> str:
    """Text of the H2 section ``name`` of a page body ('' when absent)."""
    m = re.search(rf"^## {re.escape(name)}\s*$(.*?)(?=^## |\Z)", body, flags=re.M | re.S)
    return m.group(1) if m else ""


def step_anchors(body: str) -> list[tuple[str, bool]]:
    """``(log text, optional)`` of every step in the guide's *How it works*, in order."""
    return [(m.group(2).strip(), bool(m.group(1))) for m in _STEP_ANCHOR.finditer(section(body, "How it works"))]


def check_step_log(anchors: list[tuple[str, bool]], run_log: str) -> list[str]:
    """Problems when the log of a run does not show the documented steps in their order.

    Every ``log:`` anchor must appear; ``log?:`` anchors may be missing. Those that appear must
    come in the documented order.
    """
    problems, at = [], 0
    for text, optional in anchors:
        found = run_log.find(text, at)
        if found < 0:
            if not optional:
                where = "before" if text in run_log else "in"
                problems.append(f"step `log: {text}` not found {where} the expected place of the log")
            continue
        at = found + len(text)
    return problems

# the filled content never contains another directive, so a new (not yet filled) directive
# cannot run on to the end marker of the next block
_DIRECTIVE = re.compile(r"<!--\s*gl:(\w+)((?:\s+[\w.]+)*)\s*-->"
                        r"(?:\n(?:(?!<!--\s*gl:).)*?\n<!-- /gl -->)?", re.S)
_END = "<!-- /gl -->"
_FENCE = re.compile(r"^(\s*)```(\w*)\s*$")
_SNIPPET_LINE = re.compile(r'--8<-- "([^"]+)"')
#: v4 calls that must not appear in a guide or the code it includes: (pattern, fix)
V4_CALLS = [
    (re.compile(r"gl\.Sumstats\("), "read files with gl.load(path, fmt=...)"),
]


@dataclass
class Guide:
    path: Path  # relative to the docs folder, e.g. guides/plot/regional-plot.md
    meta: dict[str, Any]
    body: str

    @property
    def slug(self) -> str:
        return self.path.stem


# --------------------------------------------------------------------------- parsing

def split_front_matter(text: str) -> tuple[dict[str, Any], str]:
    """Return (front matter, body) of a markdown page; ({}, text) without front matter."""
    import yaml

    if not text.startswith("---\n"):
        return {}, text
    end = text.find("\n---\n", 4)
    if end < 0:
        return {}, text
    return yaml.safe_load(text[4:end]) or {}, text[end + 5:]


def load_guides(docs_dir: Path) -> list[Guide]:
    """Every guide under ``docs_dir/guides``, sorted by path."""
    guides = []
    for path in sorted((docs_dir / "guides").rglob("*.md")):
        if path.name == "index.md":
            continue
        meta, body = split_front_matter(path.read_text(encoding="utf-8"))
        guides.append(Guide(path.relative_to(docs_dir), meta, body))
    return guides


def ops_by_id(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {o["id"]: o for o in manifest["ops"]}


# --------------------------------------------------------------------------- rendering

def _rst(text: str) -> str:
    """Docstring ``literal`` -> markdown `literal`."""
    return re.sub(r"``([^`]+)``", r"`\1`", text or "")


def _python_name(op: dict[str, Any]) -> str:
    return f"{op['python']['call']}()"


def requirement_text(req: str, mode: str) -> str:
    """Human text of a manifest ``requires`` entry."""
    kind, _, what = req.partition(":")
    if kind == "extra":
        from gwaslab_agent.common.extras import EXTRAS

        dist, extra = EXTRAS.get(what, (what, None))
        return f"Python package `{dist}`" + (f" (`pip install \"gwaslab-agent[{extra}]\"`)" if extra else "")
    if kind == "tool":
        return f"`{what.replace('R:', '')}`" + (" (R package)" if what.startswith("R:") else " on `PATH`")
    if kind == "network":
        return ("network access for some options or files not cached yet (see the parameters)"
                if what == "optional" else "network access")
    if kind == "ref":
        return f"reference `{what}` (`gwaslab-agent reference download-ref {what}`)"
    return f"`{req}`"


def citation_short(entry: dict[str, Any]) -> str:
    """``Authors (year) doi:...`` for a manifest citation record."""
    head, sep, _ = entry["text"].partition("). ")
    return f"{head}{')' if sep else ''} doi:{entry['doi']}"


CITATIONS_PAGE = "PaperReference.md"
_CITATIONS_START = "<!-- op-citations: generated by `gwaslab-agent dev docs` from the op manifest -->"
_CITATIONS_END = "<!-- /op-citations -->"


def fill_citations(docs: Path, manifest: dict[str, Any]) -> dict[Path, str]:
    """``PaperReference.md`` with its per-op citation table regenerated from ``@op(cite=...)``."""
    path = docs / CITATIONS_PAGE
    text = path.read_text(encoding="utf-8")
    if text.count(_CITATIONS_START) != 1 or text.count(_CITATIONS_END) != 1:
        raise ValueError(f"{CITATIONS_PAGE} needs one op-citations block")
    rows = ["| Operation | Cite | Also cite, when |", "| --- | --- | --- |"]

    def link(c: dict[str, Any]) -> str:
        return f"[{citation_short(c).rpartition(' doi:')[0]}]({c['url']})"

    for op in manifest["ops"]:
        always, when = op.get("citations", []), op.get("citations_when", [])
        if always or when:
            cite = " · ".join(link(c) for c in always) or "—"
            extra = " · ".join(f"{link(c)} ({c['when']})".replace("|", "\\|") for c in when) or "—"
            rows.append(f"| [`{op['id']}`](reference/{op['group']}.md#{op['id'].replace('.', '').lower()}) "
                        f"| {cite} | {extra} |")
    head, _, rest = text.partition(_CITATIONS_START)
    _, _, tail = rest.partition(_CITATIONS_END)
    return {path: f"{head}{_CITATIONS_START}\n" + "\n".join(rows) + f"\n{_CITATIONS_END}{tail}"}


def _reference_link(op: dict[str, Any], page: Path) -> str:
    depth = len(page.parent.parts)
    anchor = op["id"].replace(".", "").lower()
    return "../" * depth + f"reference/{op['group']}.md#{anchor}"


def render_op_card(op: dict[str, Any], mode: str, page: Path | None = None) -> str:
    needs = ", ".join(f"`{c}`" for c in op["needs"]) or "—"
    reqs = [requirement_text(r, mode) for r in op["requires"]]
    if mode == "skill":
        lines = [f"- Op `{op['id']}`: CLI `{op['command']}`, Python `{_python_name(op)}`",
                 f"- Input {op['input']} → output {op['output']}; needs {needs}"]
        if reqs:
            lines.append("- Requires " + "; ".join(reqs))
        if op.get("citations"):
            lines.append("- Cite " + "; ".join(citation_short(c) for c in op["citations"]))
        if op.get("citations_when"):
            lines.append("- Also cite, when used: " + "; ".join(f"{citation_short(c)} ({c['when']})"
                                                              for c in op["citations_when"]))
        lines.append(f"- All parameters: `gwaslab-agent describe {op['id']}`")
        return "\n".join(lines)
    pills = [f'<span class="gl-pill gl-pill--in">in · {op["input"]}</span>'] if op["input"] != "none" else []
    pills.append(f'<span class="gl-pill gl-pill--out">out · {op["output"]}</span>')
    if op["needs"]:
        pills.append(f'<span class="gl-pill">needs · {", ".join(op["needs"])}</span>')
    pills += [f'<span class="gl-pill gl-pill--req">'
              f'{"network?" if r == "network:optional" else r.split(":", 1)[-1].replace("R:", "")}</span>'
              for r in op["requires"]]
    link = _reference_link(op, page) if page is not None else ""
    return "\n".join([
        '<div class="gl-opcard" markdown>',
        f'<div class="gl-opcard__calls"><code>{op["command"]}</code>'
        f'<code>{_python_name(op)}</code></div>',
        f'<div class="gl-opcard__pills">{"".join(pills)}</div>',
        "",
        f"[All parameters →]({link}){{ .gl-opcard__link }}",
        "</div>",
    ])


def render_requirements(op: dict[str, Any], mode: str) -> str:
    lines = []
    if op["input"] == "sumstats" and op["group"] in ("qc", "io"):
        lines.append("- Sumstats loaded (`gl.load(...)`; CLI `gwaslab-agent io load ... --out s.gsf`).")
    elif op["input"] == "sumstats":
        lines.append("- Sumstats loaded and checked: `ss.qc()` (CLI `gwaslab-agent qc check`).")
    elif op["input"] == "multi":
        lines.append("- Two or more studies: `gwaslab-agent io merge` (Python `gl.SumstatsMulti`).")
    if op["needs"]:
        lines.append("- Columns " + ", ".join(f"`{c}`" for c in op["needs"]) + ".")
    lines += [f"- {requirement_text(r, mode)}." for r in op["requires"]]
    return "\n".join(lines) if lines else "- Nothing beyond loaded sumstats."


def render_options(op: dict[str, Any], names: list[str]) -> str:
    params = {p["name"]: p for p in op["params"]}
    lines = ["| Python | CLI | Default | Meaning |", "|---|---|---|---|"]
    for n in names:
        p = params[n]
        default = "required" if p["required"] else f"`{json.dumps(p['default'])}`"
        desc = _rst(p["description"]).replace("|", "\\|").replace("\n", " ")
        lines.append(f"| `{n}` | `{p['flag']}` | {default} | {desc} |")
    return "\n".join(lines)


_STEP = re.compile(r"^(\d+)\.\s+\*\*(.+?)\*\*(.*?)(?=^\d+\.\s|\Z)", re.M | re.S)
_IO_LABEL = {"sumstats": "Sumstats", "multi": "SumstatsMulti", "none": "options", "table": "table",
             "figure": "figure", "files": "files", "value": "value"}


def how_it_works_steps(body: str) -> list[tuple[str, bool]]:
    """``(step name, optional)`` of the numbered steps of *How it works*.

    The name is the bold text that starts the step; a step is optional when its log anchor
    is ``log?:``.
    """
    steps = []
    for m in _STEP.finditer(section(body, "How it works")):
        name = m.group(2).strip().rstrip(".")
        anchors = _STEP_ANCHOR.findall(m.group(3))
        steps.append((name, bool(anchors) and all(opt for opt, _ in anchors)))
    return steps


def _inline(text: str) -> str:
    """Escape for HTML; `code` spans become <code>."""
    import html

    return re.sub(r"`([^`]+)`", r"<code>\1</code>", html.escape(text, quote=False))


def render_flow(op: dict[str, Any], body: str, mode: str) -> str:
    """The steps of *How it works* as cards on a line (``docs/stylesheets/flow.css``).

    Drawn from the numbered list, which stays the one source; site only.
    """
    if mode == "skill":
        return ""
    steps = how_it_works_steps(body)
    anchors = {i: a for i, a in enumerate(_step_anchor_by_step(body), 1)}
    out_label = _IO_LABEL.get(op["output"], op["output"])
    out_note = "changed in place" if op["output"] in ("sumstats", "multi") else "returned"
    rows = ['<ol class="gl-diagram-flow" aria-label="Operation steps" role="list" markdown="0">',
            f'<li class="glf-node glf-io gl-diagram-card gl-diagram-input">'
            f'<strong class="gl-diagram-title">{_IO_LABEL.get(op["input"], op["input"])}</strong>'
            '<span class="gl-diagram-meta">input</span></li>']
    for i, (name, optional) in enumerate(steps, 1):
        log = anchors.get(i)
        sub = f'<span class="gl-diagram-meta">log <code>{_inline(log)}</code></span>' if log else ""
        cls = "glf-node gl-diagram-card" + (" gl-diagram-input" if optional else "")
        tag = '<span class="glf-tag gl-diagram-label">optional</span>' if optional else ""
        rows.append(f'<li class="{cls}"><em aria-hidden="true">{i}</em>'
                    f'<strong class="gl-diagram-title">{_inline(name)}</strong>{tag}{sub}</li>')
    rows.append(f'<li class="glf-node glf-io gl-diagram-card gl-diagram-input">'
                f'<strong class="gl-diagram-title">{out_label}</strong>'
                f'<span class="gl-diagram-meta">{out_note}</span></li>')
    rows.append("</ol>")
    return "\n".join(rows)


def _step_anchor_by_step(body: str) -> list[str]:
    """The first log anchor text of each numbered step ('' when it has none)."""
    out = []
    for m in _STEP.finditer(section(body, "How it works")):
        found = [t for opt, t in _STEP_ANCHOR.findall(m.group(3)) if not opt] or \
                [t for _, t in _STEP_ANCHOR.findall(m.group(3))]
        out.append(found[-1].strip() if found else "")
    return out


def render_directives(body: str, meta: dict[str, Any], ops: dict[str, dict[str, Any]], *,
                      mode: str, page: Path | None = None) -> str:
    """Render the ``<!-- gl:... -->`` directives of ``body`` (old generated content is replaced).

    ``mode="site"`` keeps the directive comment and the end marker around the content, so the
    page can be filled again; ``mode="skill"`` leaves the content only.
    """

    def content(kind: str, args: list[str]) -> str:
        if kind == "summary":
            ids = args or meta.get("ops", [])
            return "\n\n".join(render_op_card(ops[i], mode, page) for i in ids)
        if kind == "requirements":
            return render_requirements(ops[args[0]], mode)
        if kind == "options":
            return render_options(ops[args[0]], args[1:])
        if kind == "flow":
            return render_flow(ops[args[0]], body, mode)
        raise ValueError(f"unknown directive gl:{kind}")

    def repl(m: re.Match) -> str:
        kind, args = m.group(1), m.group(2).split()
        text = content(kind, args)
        if mode == "skill":
            return text
        head = f"<!-- gl:{kind}{' ' + ' '.join(args) if args else ''} -->"
        return f"{head}\n{text}\n{_END}"

    return _DIRECTIVE.sub(repl, body)


def fill_guides(docs_dir: Path, manifest: dict[str, Any]) -> dict[Path, str]:
    """Every guide with its directives rendered for the site, keyed by absolute path."""
    ops = ops_by_id(manifest)
    out = {}
    for g in load_guides(docs_dir):
        path = docs_dir / g.path
        text = path.read_text(encoding="utf-8")
        head = text[:len(text) - len(g.body)]
        out[path] = head + render_directives(g.body, g.meta, ops, mode="site", page=g.path)
    return out


# --------------------------------------------------------------------------- skill export

def _snippet(root: Path, spec: str) -> str:
    """Text of a pymdownx snippet ``path`` or ``path:section`` (paths from the repo root)."""
    path, _, section = spec.partition(":")
    text = (root / path).read_text(encoding="utf-8")
    if section:
        start = text.index(f"--8<-- [start:{section}]")
        start = text.index("\n", start) + 1
        end = text.index(f"--8<-- [end:{section}]", start)
        text = text[:text.rindex("\n", 0, end) + 1][start:]
    return textwrap.dedent(text).strip("\n")


def _admonitions_to_quotes(lines: list[str]) -> list[str]:
    out: list[str] = []
    i = 0
    head = re.compile(r'^(\s*)(?:!!!|\?\?\?\+?)\s+(\w+)(?:\s+"([^"]*)")?\s*$')
    while i < len(lines):
        m = head.match(lines[i])
        if not m:
            out.append(lines[i])
            i += 1
            continue
        indent, title = m.group(1), m.group(3) or m.group(2).capitalize()
        block = []
        i += 1
        while i < len(lines) and (not lines[i].strip() or lines[i].startswith(indent + "    ")):
            block.append(lines[i][len(indent) + 4:] if lines[i].strip() else "")
            i += 1
        while block and not block[-1]:
            block.pop()
        if title.lower().startswith("changes from v4"):
            continue  # agents run v5 only
        out.append(f"{indent}> **{title}.**")
        out += [f"{indent}> {b}".rstrip() for b in block]
        out.append("")
    return out


def render_skill_task(guide: Guide, ops: dict[str, dict[str, Any]], root: Path,
                      skill_slugs: dict[Path, str]) -> str:
    """Plain markdown of a guide for ``references/tasks/``: no images, tabs or site markup."""
    body = render_directives(guide.body, guide.meta, ops, mode="skill")
    lines: list[str] = []
    in_tab = False
    for line in body.splitlines():
        m = re.match(r'^===\s+"([^"]+)"\s*$', line)
        if m:
            lines += [f"{m.group(1)}:", ""]
            in_tab = True
            continue
        if in_tab:
            if line.startswith("    "):
                line = line[4:]
            elif line.strip():
                in_tab = False
        if re.fullmatch(r"\s*(?:!\[[^\]]*\]\([^)]*\)|\[!\[[^\]]*\]\([^)]*\)\]\([^)]*\))"
                        r"(?:\{[^}]*\})?\s*", line):
            continue
        m = re.match(r'^(\s*)--8<-- "([^"]+)"\s*$', line)
        if m:
            lines += [m.group(1) + s if s else "" for s in _snippet(root, m.group(2)).splitlines()]
            continue
        lines.append(line)
    lines = _admonitions_to_quotes(lines)
    text = "\n".join(lines)

    def link(m: re.Match) -> str:
        label, target = m.group(1), m.group(2)
        if re.match(r"^[a-z]+://", target) or not target.split("#")[0].endswith(".md"):
            return m.group(0) if "://" in target else label
        resolved = Path(*_normalize((guide.path.parent / target.split("#")[0]).parts))
        slug = skill_slugs.get(resolved)
        return f"[{label}]({slug}.md)" if slug else label

    text = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)(\{[^}]*\})?", link, text)
    text = re.sub(r"\n{3,}", "\n\n", text).strip()
    head = (f"<!-- Generated by `gwaslab-agent dev skill-ref` from docs/{guide.path.as_posix()}. "
            "Do not edit. -->\n\n")
    return head + text + "\n"


def _normalize(parts: tuple[str, ...]) -> list[str]:
    out: list[str] = []
    for p in parts:
        if p == "..":
            if out:
                out.pop()
        elif p != ".":
            out.append(p)
    return out


def render_skill_index(guides: list[Guide]) -> str:
    lines = ["<!-- Generated by `gwaslab-agent dev skill-ref` from docs/guides. Do not edit. -->", "",
             "# Task guides", "",
             "One file per task: when to use it, commands, prerequisites, options, and fixes "
             "for common errors. Read the file of the task at hand.", ""]
    for stage, title in STAGES.items():
        rows = [g for g in guides if g.meta.get("stage") == stage]
        if not rows:
            continue
        lines += [f"## {title}", "", "| File | Ops | Task |", "|---|---|---|"]
        lines += [f"| [{g.slug}.md]({g.slug}.md) | {', '.join(f'`{o}`' for o in g.meta['ops'])} "
                  f"| {g.meta['summary']} |" for g in rows]
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def render_skill_tasks(docs_dir: Path, manifest: dict[str, Any], root: Path) -> dict[str, str]:
    """``references/tasks/*.md`` keyed by file name."""
    guides = [g for g in load_guides(docs_dir) if g.meta.get("skill")]
    slugs = {g.path: g.slug for g in guides}
    ops = ops_by_id(manifest)
    pages = {f"{g.slug}.md": render_skill_task(g, ops, root, slugs) for g in guides}
    pages["index.md"] = render_skill_index(guides)
    return pages


# --------------------------------------------------------------------------- checks

#: longest code line in a guide's bash or python block: what fits the site's code column
#: (~750 px of 10 px characters) without a horizontal scroll bar
CODE_WIDTH = 68


def wrap_command(command: str, width: int = CODE_WIDTH) -> str:
    """A CLI command over several lines (`` \\`` continuations), one or more ``--flag value`` per line."""
    tokens = shlex.split(command)
    head, groups = [], []
    for t in tokens:
        if t.startswith("-") and not re.fullmatch(r"-?\d[\d.e-]*", t):
            groups.append([t])
        elif groups:
            groups[-1].append(t)
        else:
            head.append(t)
    quote = lambda parts: " ".join(shlex.quote(x) for x in parts)  # noqa: E731
    lines, line = [], quote(head)
    for g in groups:
        part = quote(g)
        if len(line) + 1 + len(part) + 2 > width:
            lines.append(line + " \\")
            line = "  " + part
        else:
            line += " " + part
    lines.append(line)
    return "\n".join(lines)


def long_code_lines(body: str, root: Path) -> list[str]:
    """``bash``/``python`` code lines (and included snippet lines) wider than :data:`CODE_WIDTH`."""
    found, fence = [], None
    for raw in body.splitlines():
        m = _FENCE.match(raw)
        if m:
            fence = None if fence is not None else (m.group(2), len(m.group(1)))
            continue
        if fence is None or fence[0] not in ("bash", "python", "py"):
            continue
        line = raw[fence[1]:].rstrip()
        snippet = _SNIPPET_LINE.search(line)
        if snippet and "<" not in snippet.group(1):
            try:
                lines = textwrap.dedent(_snippet(root, snippet.group(1))).splitlines()  # as shown
            except (OSError, ValueError):
                continue
            found += [f"{snippet.group(1)}: {x.strip()[:40]}..." for x in lines if len(x) > CODE_WIDTH]
        elif len(line) > CODE_WIDTH:
            found.append(f"{line.strip()[:40]}...")
    return found


def _bash_commands(body: str) -> list[str]:
    """``gwaslab-agent ...`` commands in ```bash fences (continuations joined, tab prefix removed)."""
    commands, fence, buf = [], None, ""
    for raw in body.splitlines():
        m = _FENCE.match(raw)
        if m:
            fence = None if fence is not None else (m.group(2), len(m.group(1)))
            continue
        if fence is None or fence[0] != "bash":
            continue
        line = raw[fence[1]:].rstrip()
        buf = (buf + " " + line.rstrip("\\").strip()) if buf else line.rstrip("\\").strip()
        if line.endswith("\\"):
            continue
        if buf.startswith("gwaslab-agent "):
            commands.append(buf)
        buf = ""
    return commands


#: Subcommands of ``gwaslab-agent list`` and ``gwaslab-agent dev`` (``gwaslab_agent_cli.v5``).
SUBCOMMANDS = {
    "list": ("ops", "topics", "pipelines", "formats", "refs", "styles"),
    "dev": ("formatbook", "manifest", "skill-ref", "docs", "structure", "check", "audit"),
}


def check_command(command: str, ops: dict[str, dict[str, Any]]) -> str | None:
    """None when ``command`` parses with the op's CLI parser, else the problem."""
    from gwaslab_agent_cli.build_parser import build_op_parser

    tokens = shlex.split(command)
    if len(tokens) >= 2 and tokens[1] == "search":
        from gwaslab_agent_cli.build_parser import CliUsageError
        from gwaslab_agent_cli.v5 import _search_parser

        try:
            _search_parser().parse_args(tokens[2:])
        except CliUsageError as exc:
            return str(exc)
        return None
    if len(tokens) >= 3 and tokens[1] in ("run", "describe") and not tokens[2].startswith(("-", "<")):
        from gwaslab_agent_cli.manifest import pipelines_dir

        name = tokens[2]
        known = (name in ops or (pipelines_dir() / f"{name}.yaml").exists() or name.endswith((".yaml", ".yml"))
                 or (tokens[1] == "describe" and len(tokens) == 4 and _command_op(tokens[2:4], ops)))
        return None if known else f"unknown {'pipeline' if tokens[1] == 'run' else 'op or pipeline'} {name}"
    if len(tokens) >= 3 and tokens[1] in SUBCOMMANDS and not tokens[2].startswith(("-", "<")):
        known_sub = SUBCOMMANDS[tokens[1]]
        return None if tokens[2] in known_sub else f"unknown subcommand {tokens[2]} (one of {', '.join(known_sub)})"
    if len(tokens) < 3 or tokens[1] in ("run", "list", "describe", "version", "dev") or "<" in tokens[2]:
        return None
    op = _command_op(tokens[1:3], ops)
    if op is None:
        return f"unknown op {' '.join(tokens[1:3])}"
    from gwaslab_agent_cli.build_parser import CliUsageError

    try:
        build_op_parser(op).parse_args(tokens[3:])
    except (CliUsageError, SystemExit, ValueError) as exc:
        return f"{op['id']}: {exc}"
    return None


SKILLS = Path("plugins/gwaslab-agent/skills")
def _command_op(path: list[str], ops: dict[str, dict[str, Any]]) -> dict[str, Any] | None:
    group, name = path
    command = f"gwaslab-agent {group} {name.replace('_', '-')}"
    return next((op for op in ops.values()
                 if command == op["command"] or command in op["cli"]["aliases"]), None)


_EXIT_TABLE = re.compile(r"^[ \t]*\|[ \t]*Exit[ \t]*\|[^\n]*\n((?:[ \t]*\|[^\n]*\n?)+)", re.MULTILINE)
_EXIT_ROW = re.compile(r"^[ \t]*\|[ \t]*(\d+)[ \t]*\|", re.MULTILINE)
_SKILL_CODE = re.compile(r"^[ \t]*```[^\n]*\n[\s\S]*?^[ \t]*```[ \t]*$|`[^`\n]+`", re.MULTILINE)
_SKILL_INLINE_LINK = re.compile(r"\[[^\]\n]+\]\(([^)\s]+)\)")
_SKILL_LINK_DEFINITION = re.compile(r"^[ \t]*\[([^\]\n]+)\]:[ \t]+(\S+)", re.MULTILINE)
_SKILL_LINK_USE = re.compile(r"\[[^\]\n]+\]\[([^\]\n]+)\]")


def _skill_link_issues(path: Path, skill_root: Path, text: str) -> list[str]:
    """Check that relative links resolve inside the installed skill bundle."""
    text = _SKILL_CODE.sub("code", text)
    definitions = {label.casefold(): target for label, target in _SKILL_LINK_DEFINITION.findall(text)}
    issues = [f"undefined link reference [{label}]" for label in dict.fromkeys(_SKILL_LINK_USE.findall(text))
              if label.casefold() not in definitions]
    targets = _SKILL_INLINE_LINK.findall(text) + list(definitions.values())
    for target in dict.fromkeys(targets):
        url = urlsplit(target.strip("<>"))
        if url.scheme or url.netloc or not url.path:
            continue
        destination = (path.parent / url.path).resolve()
        if not destination.is_relative_to(skill_root) or not destination.exists():
            issues.append(f"link target `{target}` is missing from the skill bundle")
    return issues


def _unlinked_tasks(entrypoint: Path) -> list[str]:
    """Task guides under ``references/tasks`` that the skill's entry point does not link to."""
    tasks = entrypoint.parent / "references" / "tasks"
    if not tasks.is_dir():
        return []
    text = _SKILL_CODE.sub("code", entrypoint.read_text(encoding="utf-8"))
    targets = _SKILL_INLINE_LINK.findall(text) + [t for _, t in _SKILL_LINK_DEFINITION.findall(text)]
    linked = {(entrypoint.parent / urlsplit(t.strip("<>")).path).resolve() for t in targets}
    return [f"task guide references/tasks/{p.name} is not linked from SKILL.md"
            for p in sorted(tasks.glob("*.md")) if p.resolve() not in linked]


def check_skills(root: Path, manifest: dict[str, Any]) -> list[str]:
    """Check commands, bundled links and exit codes in the authored skill documentation."""
    from gwaslab_agent.common import errors

    ops = ops_by_id(manifest)
    from gwaslab_agent_cli.manifest import command_index

    groups = {group for group, _ in command_index(manifest["ops"])}
    codes = {0} | {c.exit_code for c in vars(errors).values()
                   if isinstance(c, type) and issubclass(c, BaseException) and hasattr(c, "exit_code")}
    problems = []
    for entrypoint in sorted((root / SKILLS).glob("*/SKILL.md")):
        skill_root = entrypoint.parent.resolve()
        problems.extend(f"{entrypoint.relative_to(root).as_posix()}: {issue}" for issue in _unlinked_tasks(entrypoint))
        references = sorted((entrypoint.parent / "references" / "workflows").rglob("*.md"))
        for path in [entrypoint, *references]:
            where = path.relative_to(root).as_posix()
            text = path.read_text(encoding="utf-8")
            problems.extend(f"{where}: {issue}" for issue in _skill_link_issues(path, skill_root, text))
            inline = [c for c in re.findall(r"`(gwaslab-agent [^`]+)`", text) if "..." not in c]
            for command in dict.fromkeys(_bash_commands(text) + inline):
                words = command.split()
                if command in inline and len(words) == 3 and words[1] in groups:  # a name, not a call
                    problem = None if _command_op(words[1:3], ops) else f"unknown op {' '.join(words[1:3])}"
                else:
                    problem = check_command(command, ops)
                if problem:
                    problems.append(f"{where}: `{command}`: {problem}")
            for exit_table in _EXIT_TABLE.findall(text):
                table = {int(c) for c in _EXIT_ROW.findall(exit_table)}
                if table != codes:
                    problems.append(f"{where}: exit codes {sorted(table)} but gwaslab_agent.common.errors has {sorted(codes)}")
    return problems


OWNERS = Path("docs_build/op_owners.yaml")


def op_owners(docs_dir: Path) -> tuple[dict[str, list[str]], list[str]]:
    """Owner pages of every op (written guides + ``planned``) and the problems found on the way.

    Returns ``({op_id: [page, ...]}, problems)``; a correct setup has exactly one page per op.
    ``reference_only`` ops are owned by the pseudo page ``reference_only``.
    """
    import yaml

    owners: dict[str, list[str]] = {}
    problems: list[str] = []
    for g in load_guides(docs_dir):
        for op_id in g.meta.get("ops") or []:
            owners.setdefault(op_id, []).append(g.path.as_posix())
    path = docs_dir.parent / OWNERS
    if not path.exists():
        return owners, [f"{OWNERS} is missing"]
    raw = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    for page, ops in (raw.get("planned") or {}).items():
        for op_id in ops or []:
            owners.setdefault(op_id, []).append(page)
    for op_id, reason in (raw.get("reference_only") or {}).items():
        if not reason:
            problems.append(f"{OWNERS}: reference_only {op_id} gives no reason")
        owners.setdefault(op_id, []).append("reference_only")
    return owners, problems


def check_owners(docs_dir: Path, manifest: dict[str, Any]) -> list[str]:
    """Every op has exactly one owner page (ARCHITECTURE §5.6; ``docs_build/PLAN.md`` 2.1)."""
    owners, problems = op_owners(docs_dir)
    known = set(ops_by_id(manifest))
    for op_id in sorted(known - set(owners)):
        problems.append(f"{op_id} has no page: list it in a guide's ops or in {OWNERS}")
    for op_id, pages in sorted(owners.items()):
        if op_id not in known:
            problems.append(f"{op_id} ({', '.join(pages)}) is not an op of the manifest")
        elif len(pages) > 1:
            problems.append(f"{op_id} has {len(pages)} pages: {', '.join(pages)}; keep one")
    return problems


def check_guides(docs_dir: Path, manifest: dict[str, Any]) -> list[str]:
    """Problems of every guide: front matter, op ids, sections, directives, CLI commands."""
    ops = ops_by_id(manifest)
    problems: list[str] = []
    slugs: dict[str, Path] = {}
    for g in load_guides(docs_dir):
        where = g.path.as_posix()

        def bad(msg: str) -> None:
            problems.append(f"{where}: {msg}")

        missing = [k for k in REQUIRED_KEYS if k not in g.meta]
        if missing:
            bad(f"front matter lacks {', '.join(missing)}")
            continue
        if g.meta["stage"] not in STAGES:
            bad(f"stage {g.meta['stage']!r} not in {list(STAGES)}")
        elif g.path.parent.name != g.meta["stage"]:
            bad(f"stage {g.meta['stage']!r} but folder {g.path.parent.name!r}")
        for op_id in g.meta["ops"]:
            if op_id not in ops:
                bad(f"unknown op {op_id}")
        if g.slug in slugs:
            bad(f"slug {g.slug} also used by {slugs[g.slug]}")
        slugs[g.slug] = g.path
        headings = [h.strip() for h in re.findall(r"^## (.+)$", g.body, flags=re.M)]
        order = _section_order()
        present = [h for h in headings if h in order]
        if present != [s for s in order if s in present] or not set(SECTIONS) <= set(present):
            bad(f"sections must be {' / '.join(order)} (optional: {', '.join(OPTIONAL_SECTIONS)}); "
                f"found {' / '.join(headings)}")
        if "How it works" in present and not step_anchors(g.body):
            bad("How it works names no step log line (`log: text`)")
        stray = _DIRECTIVE.sub("", g.body).count(_END)
        if stray:
            bad(f"{stray} {_END} without a matching <!-- gl:... --> directive")
        for m in _DIRECTIVE.finditer(g.body):
            kind, args = m.group(1), m.group(2).split()
            if kind == "flow" and not how_it_works_steps(g.body):
                bad("gl:flow needs numbered steps (`1. **Name.** ...`) in How it works")
            if kind not in ("summary", "requirements", "options", "flow"):
                bad(f"unknown directive gl:{kind}")
                continue
            targets = args[:1] if kind != "summary" else args
            for op_id in targets:
                if op_id not in ops:
                    bad(f"gl:{kind} names unknown op {op_id}")
            if kind == "options" and args and args[0] in ops:
                names = {p["name"] for p in ops[args[0]]["params"]}
                for n in args[1:]:
                    if n not in names:
                        bad(f"gl:options {args[0]} has no parameter {n}")
        code = _DIRECTIVE.sub("", g.body)  # generated blocks are refreshed, not checked
        for spec in _SNIPPET_LINE.findall(g.body):
            try:
                code += "\n" + _snippet(docs_dir.parent, spec)
            except (OSError, ValueError):
                if "<" not in spec:  # template placeholders
                    bad(f"snippet {spec} not found")
        for pattern, fix in V4_CALLS:
            if pattern.search(code):
                bad(f"v4 call `{pattern.pattern}`: {fix}")
        for line in long_code_lines(g.body, docs_dir.parent):
            bad(f"code line longer than {CODE_WIDTH} characters (wrap it): {line}")
        for command in _bash_commands(g.body):
            problem = check_command(command, ops)
            if problem:
                bad(f"`{command}`: {problem}")
    return problems
