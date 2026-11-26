"""The skill's generated reserved-columns reference (``gwaslab-agent dev skill-ref``)."""

from __future__ import annotations

from gwaslab_agent.schema import headers as H
from gwaslab_agent_cli.skill_columns import _load_params, render_skill_columns


def test_every_header_is_listed_once():
    rows = [line.split(" | ")[0][2:] for line in render_skill_columns().splitlines()
            if line.startswith("| ") and not line.startswith("| column")]
    assert sorted(rows) == sorted(H.REGISTRY.headers)


def test_flags_are_the_public_load_flags():
    page = render_skill_columns()
    assert "| OR | --or- | or_ |" in page and "| BETA_95L | --beta-95l | beta_95l |" in page
    flags = {flag for _, flag in _load_params().values()}
    for line in page.splitlines():
        cells = line.split(" | ")
        if line.startswith("| ") and len(cells) > 2 and cells[1].startswith("--"):
            assert cells[1] in flags, line
