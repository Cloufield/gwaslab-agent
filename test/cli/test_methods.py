"""Check the generated methods pages and their references to the implementing code."""

import re
from pathlib import Path

import pytest

from gwaslab_agent_cli.guides import split_front_matter
from gwaslab_agent_cli.manifest import read_manifest
from gwaslab_agent_cli.methods import PAGES, SOURCES, _method_sections, _render_methods, render_methods

ROOT = Path(__file__).resolve().parents[2]


def _kinds() -> dict[str, str]:
    """Topic kind per generated page name (``formula`` unless the source says ``procedure``)."""
    return {
        f"{path.stem}.md": split_front_matter(path.read_text(encoding="utf-8"))[0].get("kind", "formula")
        for path in (ROOT / SOURCES).glob("*.md") if path.stem != "index"
    }


def test_methods_pages_are_current():
    pages = render_methods(ROOT, read_manifest())
    committed = {
        path.name: path.read_text(encoding="utf-8")
        for path in (ROOT / PAGES).glob("*.md")
    }
    assert pages == committed
    assert r"z &= \hat\beta/s" in pages["z-p-chi-square.md"]
    assert "../reference/qc.md#qcfill_data" in pages["z-p-chi-square.md"]
    assert "Wigginton" in pages["hardy-weinberg.md"]


def test_overview_cards_share_formulas_and_citations_with_method_cards():
    pages = render_methods(ROOT, read_manifest())
    kinds = _kinds()
    assert "procedure" in kinds.values()
    overview = pages.pop("index.md")
    cards = overview.split('class="calc-card calc-card--topic"')[1:]
    assert len(cards) == len(pages)
    with_source = 0
    for title, method_page in pages.items():
        card = next(content for content in cards if f"]({title})" in content)
        assert 'class="calc-card calc-card--method"' in method_page
        if kinds[title] == "formula":
            formula = method_page.split("$$\n", 1)[1].split("\n$$", 1)[0]
            assert f"$$\n{formula}\n$$" in card
        else:
            assert "**Implementation**" in method_page
            assert "$$" not in card
        sources = [line for line in card.splitlines() if line.startswith("**Source** ")]
        assert sources or kinds[title] == "procedure"
        for source in sources:
            assert source.removeprefix("**Source** ") in method_page
        with_source += bool(sources)
    for label in ("**Definition**", "**Interpretation**"):
        assert overview.count(label) == len(pages)
    assert overview.count("**Source**") == with_source


def test_formula_method_requires_a_documented_function():
    source = ROOT / "src"
    with pytest.raises(ValueError, match="unknown method function"):
        _method_sections(source, "gwaslab_agent.algorithm.core.conversions.does_not_exist")
    with pytest.raises(ValueError, match="needs Notes and References"):
        _method_sections(source, "gwaslab_agent.algorithm.core.conversions.z_to_p")


@pytest.mark.parametrize(("meta", "body", "message"), [
    ({"kind": "procedure"}, "<!-- implementation -->", "needs an implementation list"),
    ({"kind": "procedure", "implementation": ["gwaslab_agent.algorithm.allele.palindrome.missing"]},
     "<!-- implementation -->", "unknown method function"),
    ({"kind": "procedure", "implementation": ["gwaslab_agent.algorithm.allele.palindrome.is_palindromic_pair"]},
     "No marker.", "one <!-- implementation --> marker"),
    ({"kind": "procedure", "implementation": ["gwaslab_agent.algorithm.allele.palindrome.is_palindromic_pair"],
      "methods": {"Rule": "gwaslab_agent.algorithm.core.conversions.z_to_p"}},
     "<!-- implementation -->", "describe the rule in its text"),
    ({"kind": "rule"}, "", "unknown kind"),
])
def test_procedure_topic_is_checked(meta, body, message):
    with pytest.raises(ValueError, match=message):
        _render_methods(ROOT, "demo", meta, body)


def test_procedure_topic_lists_its_implementation_and_first_reference():
    meta = {"kind": "procedure", "implementation": ["gwaslab_agent.algorithm.allele.palindrome.is_palindromic_pair"]}
    body = "Rule text.\n\n<!-- implementation -->\n\n## References\n\n- [A](https://a.example) and [B](https://b.example)\n"
    page, formula, citation = _render_methods(ROOT, "demo", meta, body)
    assert formula == ""
    assert citation == "[A](https://a.example)"
    assert "- `gwaslab_agent.algorithm.allele.palindrome.is_palindromic_pair`" in page
    _, _, citation = _render_methods(ROOT, "demo", meta, "Rule text.\n\n<!-- implementation -->\n")
    assert citation == ""


def test_methods_navigation_contains_every_topic_once():
    pages = render_methods(ROOT, read_manifest())
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    items = re.findall(r"^\s+- .+: methods/([\w-]+\.md)$", nav, re.M)
    assert items == list(pages)
