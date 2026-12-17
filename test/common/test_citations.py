"""Every op that implements or calls a published method, tool or resource cites it.

Citations live in ``gwaslab_agent/data/citations.yaml`` and are attached with
``@op(cite=...)``; those that apply only with some options are declared in
``@op(cite_when={key: condition})`` and recorded by ``record_citation(key)`` when the option
is in effect. An op logs the citations of the call; the CLI and pipeline results return
them; the manifest, ``describe``, the op reference pages and ``docs/PaperReference.md`` list
them all.
"""

import ast
import re
from pathlib import Path

import pytest

from gwaslab_agent.common.citations import citation_entries, load_citations
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.registry import MANIFEST_PATH, last_citations, load_manifest, op, record_citation

ROOT = Path(__file__).resolve().parents[2]
DOI = re.compile(r"^10\.\d{4,9}/\S+$")

# Analysis ops that run no published method of their own, with the reason.
NOT_A_METHOD = {
    "analysis.extract_ld_matrix": "reshapes LD matrices the user supplies",
    "analysis.get_cs_lead": "selects the top-PIP variant of credible sets from an earlier run",
    "analysis.get_novel": "distance to known loci; the GWAS Catalog query is cited by its own op",
    "analysis.get_proxy": "looks up LD proxies in the user's reference panel",
}


@pytest.fixture(scope="module")
def ops():
    return load_manifest(MANIFEST_PATH)["ops"]


def test_registry_entries_are_complete():
    registry = load_citations()
    assert registry
    for key, entry in registry.items():
        assert re.fullmatch(r"[a-z][a-z0-9_]*", key), key
        assert DOI.match(entry["doi"]), f"{key}: bad DOI {entry['doi']!r}"
        assert re.search(r"\(\d{4}\)\.", entry["text"]), f"{key}: text needs 'Authors (year).'"


def _all_keys(o):
    return [c["key"] for c in o["citations"]] + [c["key"] for c in o["citations_when"]]


def test_every_registry_entry_is_cited_by_an_op(ops):
    used = {k for o in ops for k in _all_keys(o)}
    assert set(load_citations()) - used == set()


def test_analysis_and_external_tool_ops_cite_their_method(ops):
    missing = [o["id"] for o in ops
               if not _all_keys(o) and o["id"] not in NOT_A_METHOD
               and (o["group"] == "analysis" or any(r.startswith("tool:") for r in o["requires"]))]
    assert missing == [], "add @op(cite=...) for these ops or list them in NOT_A_METHOD with a reason"
    stale = [oid for oid in NOT_A_METHOD if any(o["id"] == oid and _all_keys(o) for o in ops)]
    assert stale == []


def test_manifest_citations_match_the_registry(ops):
    for o in ops:
        keys = [c["key"] for c in o["citations"]]
        assert len(keys) == len(set(keys)), o["id"]
        assert o["citations"] == citation_entries(keys), o["id"]
        when = [c["key"] for c in o["citations_when"]]
        assert len(when) == len(set(when)) and not set(when) & set(keys), o["id"]
        assert [{k: v for k, v in c.items() if k != "when"} for c in o["citations_when"]] == citation_entries(when)
        assert all(c["when"] for c in o["citations_when"]), o["id"]


def _recorded_keys():
    """Literal keys of every ``record_citation(...)`` call in the package, by file."""
    found = {}
    for path in (ROOT / "src" / "gwaslab_agent").rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Call) and getattr(node.func, "id", None) == "record_citation":
                for arg in node.args:
                    selectors = {id(k) for d in ast.walk(arg) if isinstance(d, ast.Dict) for k in d.keys}
                    selectors |= {id(c) for c in ast.walk(arg) if isinstance(c, ast.Compare) for c in ast.walk(c)}
                    for sub in ast.walk(arg):  # string constants, except dict keys and comparisons
                        if isinstance(sub, ast.Constant) and isinstance(sub.value, str) and id(sub) not in selectors:
                            found.setdefault(sub.value, []).append(path.name)
    return found


def test_recorded_citations_are_declared(ops):
    """A key recorded at run time is declared in some op's ``cite_when`` (so the manifest and
    the docs list it with its condition)."""
    declared = {c["key"] for o in ops for c in o["citations_when"]}
    recorded = _recorded_keys()
    assert recorded, "no record_citation calls found"
    assert {k: v for k, v in recorded.items() if k not in declared} == {}
    assert set(recorded) <= set(load_citations())


def test_paper_reference_lists_every_cited_doi():
    text = (ROOT / "docs" / "PaperReference.md").read_text(encoding="utf-8").lower()
    missing = [key for key, entry in load_citations().items() if entry["doi"].lower() not in text]
    assert missing == []


def test_unknown_key_is_rejected():
    with pytest.raises(KeyError, match="unknown citation key"):
        citation_entries(["not_a_key"])


class _Holder:
    def __init__(self):
        self.log = Log()
        self.meta = {"gwaslab": {"steps": []}}


@op(group="ops", input="sumstats", output="value", topic="stats", cite=("genomic_control",))
def _cited_op(self):
    """Return one (test op)."""
    return 1


def test_op_logs_its_citations():
    holder = _Holder()
    _cited_op(holder)
    text = holder.log.log_text
    entry = load_citations()["genomic_control"]
    assert "Please cite" in text
    assert entry["text"] in text and f"https://doi.org/{entry['doi']}" in text


@op(group="ops", input="sumstats", output="value", topic="stats", cite=("genomic_control",),
    cite_when={"higgins_i2": "flag=True"})
def _conditional_op(self, *, flag: bool = False):
    """Return one (test op)."""
    if flag:
        record_citation("higgins_i2")
    return 1


@op(group="ops", input="sumstats", output="value", topic="stats")
def _outer_op(self):
    """Call the conditional op (test op)."""
    return _conditional_op(self, flag=True)


def test_conditional_citation_is_logged_only_when_recorded():
    holder = _Holder()
    _conditional_op(holder)
    assert last_citations() == ("genomic_control",)
    assert load_citations()["higgins_i2"]["text"] not in holder.log.log_text
    holder = _Holder()
    _conditional_op(holder, flag=True)
    assert last_citations() == ("genomic_control", "higgins_i2")
    assert load_citations()["higgins_i2"]["text"] in holder.log.log_text


def test_nested_op_citations_belong_to_the_outer_call():
    _outer_op(_Holder())
    assert last_citations() == ("genomic_control", "higgins_i2")


def test_record_citation_rejects_unknown_keys():
    with pytest.raises(KeyError, match="unknown citation key"):
        record_citation("not_a_key")
