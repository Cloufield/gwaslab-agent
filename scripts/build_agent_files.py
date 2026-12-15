"""Add the files that help AI agents find and read the documentation site.

Run after ``zensical build`` from the repository root::

    python scripts/build_agent_files.py site

It writes into the built site:

- ``<page>.md`` next to every page: the Markdown source with snippet includes expanded,
  linked from the page head (``rel="alternate"``) and from a "View as Markdown" button;
- ``llms.txt``: an index of the site for language models (https://llmstxt.org);
- ``llms-full.txt``: the agent setup, installation, tutorial and core-concept pages in one file;
- ``robots.txt``: allows every crawler and names the sitemap;
- JSON-LD ``SoftwareSourceCode`` metadata in the home page head.
"""

from __future__ import annotations

import argparse
import html
import json
from pathlib import Path
import re
import sys
import tomllib

import markdown
import yaml

ROOT = Path(__file__).resolve().parents[1]

SUMMARY = (
    "GWASLab v5 processes and analyzes GWAS summary statistics from Python, the command line "
    "or an AI agent: loading and format conversion, quality control, harmonization and "
    "liftover, lead variants, LD, fine-mapping, LDSC, Mendelian randomization, "
    "meta-analysis and publication figures."
)

INTRO = """\
GWASLab v5 is the Python package `gwaslab-agent` (GPL-3.0). It is not `gwaslab`, which is
GWASLab 4.x. To set it up for a user, install it with `pip install -U "gwaslab-agent[viz]"`
in a Python 3.12+ environment and enable the agent skill in
[plugins/gwaslab-agent/skills/gwaslab/]({repo}tree/main/plugins/gwaslab-agent/skills/gwaslab),
as described in [Agent setup]({site}get-started/agents.md). Every command prints JSON and
returns a documented exit code; `gwaslab-agent list topics` lists what it can do.

Every page of this site is also served as Markdown: replace the trailing `/` of a page URL
with `.md`, or use the links below."""

# Top-level navigation sections, in the order llms.txt lists them, and whether
# llms-full.txt includes them. Sections not named here go under "Optional". The guides
# and examples are left out of llms-full.txt to keep it small enough to read in one fetch.
# Descriptions for pages whose first paragraph does not say what the page is for.
DESCRIPTIONS = {
    "get-started/agents.md": ("The prompt to give a coding agent (Claude Code, Codex, DeepSeek Harness) "
                              "so it installs GWASLab v5 and enables the gwaslab skill."),
}

FULL_SKIP = {"LICENSE.md", "PaperReference.md"}

SECTIONS = {
    "Agent setup": True,
    "Get started": True,
    "Guides": False,
    "Examples": False,
    "API & CLI": False,
    "Methods": False,
}

MARKDOWN_ICON = (
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24"><path d="M20.56 18H3.44C2.65 '
    "18 2 17.37 2 16.59V7.41C2 6.63 2.65 6 3.44 6h17.12c.79 0 1.44.63 1.44 1.41v9.18c0 .78-.65 "
    "1.41-1.44 1.41M6.81 15.19v-3.66l1.92 2.35 1.92-2.35v3.66h1.93V8.81h-1.93l-1.92 2.35-1.92"
    '-2.35H4.89v6.38zM19.69 12h-1.92V8.81h-1.92V12h-1.93l2.89 3.28z"/></svg>'
)


def _yaml_loader() -> type[yaml.SafeLoader]:
    """A safe loader that reads mkdocs.yml's ``!!python/name`` tags as plain strings."""

    class Loader(yaml.SafeLoader):
        pass

    Loader.add_multi_constructor("tag:yaml.org,2002:python/", lambda loader, suffix, node: None)
    return Loader


def read_config(root: Path) -> dict:
    return yaml.load((root / "mkdocs.yml").read_text(encoding="utf-8"), Loader=_yaml_loader())


def nav_sections(nav: list) -> list[tuple[str, list[tuple[str, str]]]]:
    """Top-level sections as ``(section, [(title, source path), ...])``, depth-first."""

    def walk(items: list, out: list[tuple[str, str]]) -> None:
        for item in items:
            if isinstance(item, str):
                out.append(("", item))
                continue
            for title, value in item.items():
                if isinstance(value, str):
                    out.append((title, value))
                else:
                    walk(value, out)

    sections = []
    for item in nav:
        if isinstance(item, str):
            sections.append(("", [("", item)]))
            continue
        for title, value in item.items():
            pages: list[tuple[str, str]] = []
            walk([{title: value}] if isinstance(value, str) else value, pages)
            sections.append((title, pages))
    return sections


def page_route(source: str) -> str:
    """The site path a docs source page is served at, without the site prefix."""
    stem = source[: -len(".md")]
    if stem == "index":
        return ""
    if stem.endswith("/index"):
        return stem[: -len("index")]
    return stem + "/"


def markdown_route(source: str) -> str:
    """Where the Markdown copy of a page is served: the source path itself."""
    return source


def expand_snippets(text: str, root: Path, snippet_config: dict) -> str:
    md = markdown.Markdown(extensions=["pymdownx.snippets"],
                           extension_configs={"pymdownx.snippets": {"base_path": [str(root)], **snippet_config}})
    return "\n".join(md.preprocessors["snippet"].run(text.split("\n")))


def strip_front_matter(text: str) -> str:
    if text.startswith("---\n"):
        end = text.find("\n---\n", 4)
        if end != -1:
            return text[end + 5:]
    return text


def page_title(text: str, fallback: str) -> str:
    match = re.search(r"^# (.+)$", text, flags=re.M)
    return match.group(1).strip() if match else fallback


def page_description(text: str, limit: int = 200) -> str:
    """The first prose paragraph after the title, cut at a sentence end near ``limit``."""
    body = strip_front_matter(text)
    title = re.search(r"^# .+$", body, flags=re.M)
    if title:
        body = body[title.end():]
    for block in re.split(r"\n\s*\n", body):
        block = block.strip()
        if (not block or block.startswith(("#", "!!!", "???", "<", "|", "```", "-", "*", "1.", ">", "=", "[", "!["))
                or block.startswith(("    ", "$$", "Generated by")) or block.endswith(":") or "--8<--" in block):
            continue
        plain = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", " ".join(block.split()))
        plain = re.sub(r"\[([^\]]+)\]\[[^\]]*\]", r"\1", plain)
        plain = plain.replace("**", "")
        if len(plain) <= limit:
            return plain
        ends = [m.start() for m in re.finditer(r"(?<!\bal)(?<!\be\.g)(?<!\bi\.e)\. ", plain[:limit])]
        cut = ends[-1] if ends else -1
        return plain[: cut + 1] if cut > 40 else plain[:limit].rsplit(" ", 1)[0] + "…"
    return ""


def inject_markdown_links(page: Path, md_url: str, md_href: str) -> bool:
    text = page.read_text(encoding="utf-8")
    if 'type="text/markdown"' in text:
        return False
    alternate = f'<link rel="alternate" type="text/markdown" href="{html.escape(md_url)}">'
    text = text.replace("</head>", f"  {alternate}\n</head>", 1)
    button = (f'<a href="{html.escape(md_href)}" title="View as Markdown" '
              f'class="md-content__button md-icon" type="text/markdown">{MARKDOWN_ICON}</a>')
    anchor = '<a id="__skip" tabindex="-1"></a>'
    if anchor in text:
        text = text.replace(anchor, anchor + "\n" + button, 1)
    page.write_text(text, encoding="utf-8")
    return True


def json_ld(project: dict, site_url: str, repo_url: str) -> str:
    data = {
        "@context": "https://schema.org",
        "@type": "SoftwareSourceCode",
        "name": "GWASLab v5 (gwaslab-agent)",
        "alternateName": ["gwaslab-agent", "GWASLab"],
        "description": SUMMARY,
        "url": site_url,
        "codeRepository": repo_url.rstrip("/"),
        "programmingLanguage": "Python",
        "runtimePlatform": f"Python {project.get('requires-python', '>=3.12')}",
        "license": "https://spdx.org/licenses/GPL-3.0-only.html",
        "version": project["version"],
        "keywords": project.get("keywords", []),
        "author": {"@type": "Person", "name": "HE Yunye"},
        "sameAs": [f"https://pypi.org/project/{project['name']}/"],
    }
    return '<script type="application/ld+json">' + json.dumps(data, ensure_ascii=False) + "</script>"


def build(site: Path, root: Path = ROOT) -> dict[str, int]:
    config = read_config(root)
    site_url = config["site_url"].rstrip("/") + "/"
    repo_url = config["repo_url"].rstrip("/") + "/"
    snippet_config = {}
    for ext in config.get("markdown_extensions", []):
        if isinstance(ext, dict) and "pymdownx.snippets" in ext:
            snippet_config = dict(ext["pymdownx.snippets"] or {})
    docs = root / config.get("docs_dir", "docs")

    # Markdown copies of every built page.
    sources: dict[str, str] = {}
    written = 0
    for path in sorted(docs.rglob("*.md")):
        source = path.relative_to(docs).as_posix()
        page = site / page_route(source) / "index.html"
        if not page.is_file():
            continue
        text = expand_snippets(path.read_text(encoding="utf-8"), root, snippet_config)
        sources[source] = text
        target = site / markdown_route(source)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
        href = Path(source).name if source.endswith("index.md") else "../" + Path(source).name
        inject_markdown_links(page, site_url + markdown_route(source), href)
        written += 1

    # llms.txt and llms-full.txt from the navigation.
    sections = dict(nav_sections(config["nav"]))
    order = [s for s in SECTIONS if s in sections] + [s for s in sections if s not in SECTIONS and s and s != "Home"]
    lines = ["# GWASLab v5 (gwaslab-agent)", "", f"> {SUMMARY}", "",
             INTRO.format(site=site_url, repo=repo_url), ""]
    full = ["# GWASLab v5 (gwaslab-agent): agent setup, tutorial and core concepts", "", f"> {SUMMARY}", "",
            f"Source: {site_url}. Generated from the documentation; the full index is {site_url}llms.txt.", ""]
    optional = False
    for name in order:
        if name not in SECTIONS and not optional:
            lines += ["## Optional", ""]
            optional = True
        if name in SECTIONS:
            lines += [f"## {name}", ""]
        seen = set()
        for title, source in sections[name]:
            if source in seen or source not in sources:
                continue
            seen.add(source)
            text = sources[source]
            heading = page_title(strip_front_matter(text), title or name)
            label = heading or title
            if optional and name not in SECTIONS and label != name:
                label = f"{name}: {label}"
            desc = DESCRIPTIONS.get(source) or page_description(text)
            lines.append(f"- [{label}]({site_url}{markdown_route(source)})" + (f": {desc}" if desc else ""))
            if SECTIONS.get(name) and source not in FULL_SKIP:
                full += ["", "---", "", f"<!-- {site_url}{page_route(source)} -->", "",
                         strip_front_matter(text).strip(), ""]
        if name in SECTIONS:
            lines.append("")
    lines += ["", "## Source", "",
              f"- [Repository]({repo_url}): code, issues and the agent plugin",
              f"- [Agent skill]({repo_url}blob/main/plugins/gwaslab-agent/skills/gwaslab/SKILL.md): "
              "the instructions an agent loads to use GWASLab",
              f"- [Update log]({site_url}UpdateLogs.md): changes by version, including changes to calculated results", ""]
    (site / "llms.txt").write_text("\n".join(lines).replace("\n\n\n", "\n\n"), encoding="utf-8")
    (site / "llms-full.txt").write_text("\n".join(full).rstrip() + "\n", encoding="utf-8")

    (site / "robots.txt").write_text(f"User-agent: *\nAllow: /\n\nSitemap: {site_url}sitemap.xml\n", encoding="utf-8")

    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    home = site / "index.html"
    text = home.read_text(encoding="utf-8")
    if "application/ld+json" not in text:
        home.write_text(text.replace("</head>", f"  {json_ld(project, site_url, repo_url)}\n</head>", 1), encoding="utf-8")
    return {"markdown_pages": written, "llms_entries": sum(1 for line in lines if line.startswith("- ["))}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("site", type=Path, nargs="?", default=ROOT / "site", help="built site directory")
    args = parser.parse_args(argv)
    if not (args.site / "index.html").is_file():
        raise SystemExit(f"{args.site} has no index.html: run zensical build first")
    sys.stdout.write(json.dumps(build(args.site)) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
