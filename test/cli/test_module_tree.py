"""The generated module tree and architecture agree with the source inventory."""

import json
import re
from pathlib import Path

from gwaslab_agent_cli.architecture import architecture_data
from gwaslab_agent_cli.module_tree import render_module_tree

REPO = Path(__file__).resolve().parents[2]


def test_module_tree_covers_the_installed_catalog_and_source_files():
    src = REPO / "src"
    manifest = json.loads((src / "gwaslab_agent/data/ops_manifest.json").read_text())
    page = render_module_tree(src, manifest)
    diagram = architecture_data(src, REPO, {})
    tree = page.split("```", 2)[1]
    expected = {root: len(list((src / root).rglob("*.py")))
                for root in ("gwaslab_agent", "gwaslab_agent_cli", "_gwaslab_agent_catalog")}
    counts = {root: int(count) for root, count in re.findall(r"^(\w+)/  \[L5\] (\d+) modules?", tree, re.MULTILINE)}
    assert counts == expected
    assert len(re.findall(r"[├└]── \S+\.py\s", tree)) == sum(expected.values()) == len(diagram["modules"])
    assert sorted(re.findall(r"^    - op `([^`]+)`", page, re.MULTILINE)) == sorted(op["id"] for op in manifest["ops"])
    assert ["gwaslab_agent.catalog", "_gwaslab_agent_catalog"] in diagram["module_imports"]
    assert ["gwaslab_agent_cli.v5", "_gwaslab_agent_catalog"] in diagram["module_imports"]
    assert "- re-export `search` from `_gwaslab_agent_catalog.search`" in page
    assert "- re-export `open_genotypes` from `gwaslab_agent.io.genotypes.open_genotypes`" in page


def test_module_tree_indexes_nested_namespaces_and_properties(tmp_path):
    root = tmp_path / "demo"
    nested = root / "namespace" / "nested"
    nested.mkdir(parents=True)
    (root / "__init__.py").write_text(
        'from .namespace.nested.model import Model as PublicModel\n__all__ = ["PublicModel"]\n'
    )
    (nested / "model.py").write_text(
        "class Model:\n"
        "    @property\n"
        "    def value(self): ...\n"
        "    @value.setter\n"
        "    def value(self, new): ...\n"
    )

    page = render_module_tree(tmp_path, {"ops": []})
    assert "demo/  [L5] 2 modules, 0 ops" in page
    assert "namespace/" in page and "nested/" in page
    assert "- re-export `PublicModel` from `demo.namespace.nested.model.Model`" in page
    assert "    - class `Model`: `value`\n" in page
    diagram = architecture_data(tmp_path, tmp_path, {})
    assert ["demo", "demo.namespace.nested.model"] in diagram["module_imports"]
