"""Add public query and invocation metadata to the generated op manifest."""

from __future__ import annotations

import importlib
import inspect
from pathlib import Path
from typing import Any

from _gwaslab_agent_catalog import normalize_query

TASK_GROUPS = {
    "load_save": "io",
    "select": "loci",
    "h2_rg": "heritability",
    "cross_trait": "cross-trait",
}
COMMAND_NAMES = {
    "qc.basic_check": "check",
    "harmonize.harmonize": "apply",
    "ops.get_lead": "lead",
    "ops.get_lead_multi": "lead-multi",
    "viz.view_sumstats": "view",
    "analysis.run_susie_rss": "susie",
    "analysis.run_multisusie_rss": "multisusie",
}
METHOD_NAMES = {
    "qc.basic_check": "qc",
    "ops.get_lead": "lead_variants",
    "ops.get_lead_multi": "lead_variants",
    "ops.run_meta_analysis": "meta_analysis",
    "analysis.run_two_sample_mr": "two_sample_mr",
}
# The object-free op wrappers for these readers call the public typed I/O interface.
TYPED_IO = {
    "io.read_bed": ("read_intervals", "bed"),
    "io.read_bedpe": ("read_intervals", "bedpe"),
    "io.read_gtf": ("read_annotation", "gtf"),
    "io.read_greml": ("read_table", "greml"),
    "io.read_ldsc": ("read_table", "ldsc"),
    "io.read_popcorn": ("read_table", "popcorn"),
}
SEARCH_TERMS = {"phenotype.assemble": "phenotype assembly", "viz.plot_region": "regional plot locus"}
EXAMPLE_ANCHORS = {"phenotype.assemble": "recipes"}

INPUT_OPTIONS = {
    "fmt": {"flag": "--input-format", "default": "auto", "choices": None,
                     "description": "Formatbook format for a raw table, auto, or gsf."},
    "build": {"flag": "--input-build", "default": "99", "choices": None,
                    "description": "Genome build for a raw table. The default 99 means unknown."},
    "tab_fmt": {"flag": "--input-table-format", "default": "tsv", "choices": ["tsv", "csv", "parquet"],
                           "description": "Table layout for a raw input."},
}


def _task_group(op: dict[str, Any]) -> str:
    topic = op["topic"]
    if not topic:
        raise ValueError(f"{op['id']} needs a topic to generate its command")
    return "plot" if topic.startswith("plot_") else TASK_GROUPS.get(topic, topic)


def _command(op: dict[str, Any], group: str | None = None) -> str:
    """Task command of an op; ``config`` and ``io`` ops keep their op group.

    File readers such as ``io.read_ldsc`` are found by topic but run as ``gwaslab-agent io <name>``,
    so the op id, the command and the Python ``gl.io`` route agree.
    """
    if group is None:
        group = op["group"] if op["group"] in ("config", "io") else _task_group(op)
    name = op["name"].replace("_", "-")
    if group == "plot":
        name = name.removeprefix("plot-")
    elif group == "cross-trait":
        name = name.removeprefix("run-")
    return f"gwaslab-agent {group} {COMMAND_NAMES.get(op['id'], name)}"


def _python_details(op: dict[str, Any]) -> dict[str, Any]:
    import gwaslab_agent as gl
    from gwaslab_agent.common.registry import _numpy_param_docs, _param_schema

    module, attr = op["qualname"].split(":")
    owner, _, name = attr.rpartition(".")
    fn = getattr(getattr(gl, owner) if owner else importlib.import_module(module), name)
    fixed = {}
    prelude = "import gwaslab_agent as gl"
    if owner:
        module = "gwaslab_agent"
        name = METHOD_NAMES.get(op["id"], name)
        target = getattr(getattr(gl, owner), name)
        if target is not fn:
            raise ValueError(f"{owner}.{name} does not call {op['id']}")
        receiver = "ms" if op["input"] == "multi" else "ss"
        call = f"{receiver}.{name}"
    elif op["id"] in TYPED_IO:
        module = "gwaslab_agent.io"
        name, fmt = TYPED_IO[op["id"]]
        fixed = {"format": fmt}
        target = getattr(gl.io, name)
        prelude = "from gwaslab_agent import io"
        call = f"io.{name}"
    else:
        target = fn
        if getattr(gl, name, None) is fn:
            module = "gwaslab_agent"
            call = f"gl.{name}"
        else:
            prelude = f"from {module} import {name}"
            call = name

    signature = inspect.signature(target)
    docs = _numpy_param_docs(target.__doc__)
    params = []
    args = []
    for param in signature.parameters.values():
        if param.name == "self":
            continue
        record = _param_schema(param.name, param, docs)
        record.pop("flag")
        record["kind"] = param.kind.name.lower()
        if param.kind in (param.VAR_KEYWORD, param.VAR_POSITIONAL):
            record["required"] = False
        params.append(record)
        if record["required"]:
            placeholder = param.name.upper()
            args.append(placeholder if param.kind == param.POSITIONAL_ONLY else f"{param.name}={placeholder}")
    args.extend(f"{key}={value!r}" for key, value in fixed.items())
    if fixed:
        source_params = op["params"]
        if source_params:
            params[0]["description"] = source_params[0]["description"]
        for source in source_params[1:]:
            option = {key: value for key, value in source.items() if key != "flag"}
            if op["id"] == "io.read_gtf" and option["name"] == "chromosome":
                option["name"] = "chrom"
            option["kind"] = "keyword_only"
            params.append(option)
    return {
        "name": ".".join(part for part in (module, owner, name) if part),
        "owner": owner or None,
        "call": call,
        "import": prelude,
        "params": params,
        "fixed": fixed,
        "example": f"{call}({', '.join(args)})",
    }


def _aliases(op: dict[str, Any], legacy: str) -> list[str]:
    """Other accepted spellings: ``<group> <name>`` and the task-group command an io op had."""
    spellings = [legacy]
    if op["group"] == "io":
        spellings.append(_command(op, _task_group(op)))
    return list(dict.fromkeys(s for s in spellings if s != op["command"]))


def _cli_details(op: dict[str, Any], legacy: str) -> dict[str, Any]:
    kind = op["input"]
    parts = [op["command"]]
    if kind == "sumstats":
        parts.append("--in s.gsf")
    elif kind == "multi":
        parts.append("--in a.gsf --in b.gsf")
    for param in op["params"]:
        if not param["required"] or param["name"] == "out":
            continue
        parts.append(param["flag"])
        if param["type"] != "bool":
            placeholders = {"float": "0.1", "int": "1", "list[int]": "1 1", "dict": """'{"NAME":"COLUMN"}'"""}
            value = param["choices"][0] if param["choices"] else placeholders.get(param["type"], param["name"].upper())
            parts.append(str(value))
    output = {"sumstats": "result.gsf", "multi": "result.gsf", "figure": "result.png",
              "table": "result.tsv", "files": "result"}.get(op["output"])
    if output:
        parts.append(f"--out {output}")
    return {
        "aliases": _aliases(op, legacy),
        "input_formats": {"none": [], "sumstats": ["gsf", "raw"], "multi": ["gsf"]}[kind],
        "input_options": [{"loader_param": key, **option} for key, option in INPUT_OPTIONS.items()]
        if kind == "sumstats" else [],
        "example": " ".join(parts),
    }


def add_catalog(manifest: dict[str, Any], topics: list[dict[str, Any]], root: Path) -> dict[str, Any]:
    from gwaslab_agent_cli.guides import op_owners
    from gwaslab_agent_cli.manifest import command_index

    guides, _ = op_owners(root / "docs")
    titles = {}
    for topic in topics:
        titles[topic["id"]] = topic["title"]
        for child in topic.get("children", []):
            titles[child["id"]] = f"{topic['title']} {child['title']}"
    manifest["topics"] = topics
    ops = manifest["ops"]
    for op in ops:
        oid = op["id"]
        legacy = op["command"]
        op["command"] = _command(op)
        op["cli"] = _cli_details(op, legacy)
        op["python"] = _python_details(op)
        reference = f"reference/{op['group']}/#{oid.replace('.', '').lower()}"
        links = {"reference": reference, "example": reference}
        for page in guides.get(oid, ()):
            if (root / "docs" / page).is_file():
                links["guide"] = Path(page).with_suffix("").as_posix() + "/"
                links["example"] = links["guide"] + "#" + EXAMPLE_ANCHORS.get(oid, "quick-start")
                break
        op["links"] = links
        retired = [alias for alias in op["cli"]["aliases"] if alias != legacy]
        names = [oid, op["command"], legacy, *retired, op["python"]["name"], SEARCH_TERMS.get(oid, "")]
        op["search_names"] = normalize_query(" ".join(names))
        op["search_text"] = normalize_query(" ".join([
            *names, op["summary"], op["topic"],
            titles.get(op["topic"], ""), op["see_also"] or "", titles.get(op["see_also"], ""),
        ]))
    command_index(ops)
    return manifest
