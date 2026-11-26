"""Check the generated pages and their references to calculation code."""

import re
from pathlib import Path

import pytest

from gwaslab_agent_cli.calculations import PAGES, _method_sections, render_calculations
from gwaslab_agent_cli.manifest import read_manifest

ROOT = Path(__file__).resolve().parents[1]


def test_calculations_pages_are_current():
    pages = render_calculations(ROOT, read_manifest())
    committed = {
        path.name: path.read_text(encoding="utf-8")
        for path in (ROOT / PAGES).glob("*.md")
    }
    assert pages == committed
    assert r"z &= \hat\beta/s" in pages["z-p-chi-square.md"]
    assert "../reference/qc.md#qcfill_data" in pages["z-p-chi-square.md"]
    assert "Wigginton" in pages["hardy-weinberg.md"]


def test_overview_cards_share_formulas_and_citations_with_method_cards():
    pages = render_calculations(ROOT, read_manifest())
    overview = pages.pop("index.md")
    cards = overview.split('class="calc-card calc-card--topic"')[1:]
    assert len(cards) == len(pages)
    for title, method_page in pages.items():
        card = next(content for content in cards if f"]({title})" in content)
        assert 'class="calc-card calc-card--method"' in method_page
        formula = method_page.split("$$\n", 1)[1].split("\n$$", 1)[0]
        assert f"$$\n{formula}\n$$" in card
        source = next(line for line in card.splitlines() if line.startswith("**Source** "))
        assert source.removeprefix("**Source** ") in method_page
    for label in ("**Definition**", "**Interpretation**", "**Source**"):
        assert overview.count(label) == len(pages)


def test_calculation_method_requires_a_documented_function():
    source = ROOT / "src"
    with pytest.raises(ValueError, match="unknown calculation function"):
        _method_sections(source, "gwaslab_agent.algorithm.core.conversions.does_not_exist")
    with pytest.raises(ValueError, match="needs Notes and References"):
        _method_sections(source, "gwaslab_agent.algorithm.core.conversions.z_to_p")


def test_calculations_navigation_contains_every_topic_once():
    pages = render_calculations(ROOT, read_manifest())
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    items = re.findall(r"^\s+- .+: calculations/([\w-]+\.md)$", nav, re.M)
    assert items == list(pages)
