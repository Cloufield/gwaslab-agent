"""Plot op docstrings (§8 step 8b.3): every plot op documents its own semantic parameters
and the theme parameters; no v4 keyword list (``Other Parameters``) is left.
"""

import inspect
import re

import pytest

import gwaslab_agent as gl
from gwaslab_agent.sumstats.multi import SumstatsMulti
from gwaslab_agent.sumstats.sumstats import Sumstats

_PARAM_LINE = re.compile(r"^(\w+) : .+$", re.MULTILINE)
_SECTION_END = r"(?=^\s*(?:Returns|Yields|Raises|Notes|Examples|References|Attributes|Other Parameters)\n\s*-+\n|\Z)"
_PARAM_SECTION = re.compile(r"^\s*Parameters\n\s*-+\n(.*?)" + _SECTION_END, re.MULTILINE | re.DOTALL)
_OTHER_SECTION = re.compile(r"^\s*Other Parameters\n\s*-+\n", re.MULTILINE)


def _doc_param_names(doc: str) -> set:
    return {name for m in _PARAM_SECTION.finditer(doc or "") for name in _PARAM_LINE.findall(m.group(1))}


def _plot_ops(cls):
    return [getattr(cls, n) for n in dir(cls) if n.startswith("plot_") and callable(getattr(cls, n))]


@pytest.mark.parametrize("method", _plot_ops(Sumstats) + _plot_ops(SumstatsMulti),
                         ids=lambda m: m.__qualname__)
def test_plot_op_docs_are_v5(method):
    doc = method.__doc__ or ""
    own = set(inspect.signature(inspect.unwrap(method)).parameters) - {"self"}
    assert {"style", "style_overrides", "out"} <= own, method.__qualname__
    names = _doc_param_names(doc)
    assert own <= names, f"undocumented: {own - names}"
    assert not _OTHER_SECTION.search(doc), f"{method.__qualname__} still lists v4 keywords"
    assert not any(p.endswith("_kwargs") for p in own)
    assert "mode" not in own


def test_plot_stacked_signature_semantic_only():
    own = set(inspect.signature(SumstatsMulti.plot_stacked).parameters) - {"self"}
    assert own == {"region", "sig_level", "anno", "anno_set", "anno_alias", "highlight", "per_study", "lead", "ld_vcf", "ld_vcfs", "gtf",
                   "build", "show_genes", "show_recombination", "pipcs", "pip_title", "qq", "title", "xlabel", "ylabel",
                   "style", "style_overrides", "out", "verbose"}


def test_v4_viz_wrappers_are_gone():
    for name in ("plot_stacked_mqq", "plot_lead_overlap", "scatter", "VizParamsManager", "load_viz_config"):
        assert not hasattr(gl, name), name
