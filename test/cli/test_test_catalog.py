"""Static catalog and opt-in runtime evidence for the documentation site."""

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from gwaslab_agent_cli.test_catalog import test_catalog_data as catalog_data

ROOT = Path(__file__).resolve().parents[2]


def test_static_catalog_only_publishes_marked_cases(tmp_path):
    files = {
        "src/gwaslab_agent/qc/fix.py": "",
        "test/qc/test_fix.py": """
import pytest
pytestmark = pytest.mark.extra("polars")
@pytest.mark.docs_case("gwaslab_agent.qc.fix")
@pytest.mark.parametrize("value", [1, 2])
def test_feature(value):
    "A featured example."

class TestMethods:
    @pytest.mark.tool("bcftools")
    def test_method(self):
        pass

raise RuntimeError("The catalog must never import tests")
""",
        "test/contract/test_parity.py": "def test_parity(): pass\n",
        "test/test_unmapped.py": "def test_unmapped(): pass\n",
    }
    for relative, content in files.items():
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")

    architecture = {"modules": [
        {"name": "gwaslab_agent.qc.fix", "package": "gwaslab_agent.qc"},
        {"name": "gwaslab_agent.qc.sort", "package": "gwaslab_agent.qc"},
    ]}
    catalog = catalog_data(tmp_path, architecture)
    assert catalog == catalog_data(tmp_path, architecture)
    assert catalog["modules"] == {"gwaslab_agent.qc.fix": "gwaslab_agent.qc"}
    case, = catalog["tests"]
    assert case["parametrized"]
    assert case["id"] == "test/qc/test_fix.py::test_feature"
    assert case["dependencies"] == ["extra: polars"]


def test_malformed_docs_case_names_file_and_line(tmp_path):
    test = tmp_path / "test" / "test_bad.py"
    test.parent.mkdir()
    test.write_text('import pytest\n\n@pytest.mark.docs_case(MODULE)\ndef test_bad(): pass\n')
    architecture = {"modules": [{"name": "gwaslab_agent.qc.fix", "package": "gwaslab_agent.qc"}]}
    with pytest.raises(ValueError, match=r"^test/test_bad.py:3: docs_case requires a literal module name"):
        catalog_data(tmp_path, architecture)


def test_offline_featured_selection_rejects_network_cases(tmp_path):
    test = tmp_path / "test" / "test_network.py"
    test.parent.mkdir()
    test.write_text('@pytest.mark.network\n@pytest.mark.docs_case("gwaslab_agent.qc.fix")\ndef test_online(): pass\n')
    architecture = {"modules": [{"name": "gwaslab_agent.qc.fix", "package": "gwaslab_agent.qc"}]}
    with pytest.raises(ValueError, match="must run offline"):
        catalog_data(tmp_path, architecture)


@pytest.mark.parametrize(("kind", "error"), [
    ("duplicate", "duplicate workflow test branch"),
    ("broken", "invalid workflow test link"),
    ("orphan", "Workflow branches without a docs_case"),
    ("unknown", "unknown workflow test branch"),
])
def test_checks_workflow_branch_links(tmp_path, kind, error):
    docs = tmp_path / "docs"
    docs.mkdir()
    link = ('<a id="qc-coordinate" href="tests/index.md?branch=qc-coordinate" '
            'data-test-branch="Coordinate">Tests</a>')
    target = "qc-coordinate"
    if kind == "duplicate":
        link += link
    elif kind == "broken":
        link = link.replace("tests/index.md", "missing.md")
    elif kind == "unknown":
        target = "qc-unknown"
    (docs / "QCDecisionTree.md").write_text(link)
    cases = tmp_path / "test"
    cases.mkdir()
    if kind != "orphan":
        (cases / "test_coordinate.py").write_text(
            f'@pytest.mark.docs_case("gwaslab_agent.qc.fix", "{target}")\ndef test_coordinate(): pass\n'
        )
    architecture = {"modules": [{"name": "gwaslab_agent.qc.fix", "package": "gwaslab_agent.qc"}]}
    with pytest.raises(ValueError, match=error):
        catalog_data(tmp_path, architecture)


def test_evidence_keeps_failed_assertion_and_skipped_case(tmp_path):
    evidence = tmp_path / "evidence.json"
    test = tmp_path / "test_demo.py"
    test.write_text("""
import pytest

@pytest.mark.docs_case("gwaslab_agent.qc.fix", "qc-range")
@pytest.mark.parametrize("value", [1, 2], ids=["pass", "fail"])
def test_sample(value, docs_case):
    docs_case.describe_workflow({}, [("output", ["qc-range"], value, 1)])
    docs_case.verify({"output": value})

@pytest.mark.docs_case("gwaslab_agent.qc.fix")
@pytest.mark.skip(reason="fake missing dependency")
def test_missing(docs_case):
    pass

def test_unselected():
    pass
""", encoding="utf-8")
    run = subprocess.run(
        [sys.executable, "-m", "pytest", "-p", "_support.docs_evidence",
         "--confcutdir", str(tmp_path), "-o", "addopts=", "--docs-evidence", str(evidence), str(test)],
        cwd=ROOT, env={**os.environ, "PYTHONPATH": str(ROOT / "test")}, capture_output=True, text=True,
    )
    assert run.returncode == 1, run.stdout + run.stderr
    cases = json.loads(evidence.read_text())["cases"]
    by_name = {nodeid.rsplit("::", 1)[1]: result for nodeid, result in cases.items()}
    assert by_name["test_sample[pass]"]["status"] == "passed"
    failed = by_name["test_sample[fail]"]
    assert failed["status"] == "failed" and failed["checks"] == {"output": False}
    assert failed["actual"] == {"output": 2}
    assert failed["workflow_rows"] == {"output": {"branches": ["qc-range"], "input": 2}}
    assert by_name["test_missing"]["status"] == "skipped"
    assert "fake missing dependency" not in evidence.read_text()
    assert "test_unselected" not in by_name
