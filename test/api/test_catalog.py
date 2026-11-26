"""One catalog serves Python, CLI, and the website."""

import ast
import importlib
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from _support.cli import checkout_cli_env

import gwaslab_agent as gl
from gwaslab_agent_cli import v5
from gwaslab_agent_cli.build_parser import build_op_parser

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "test" / "raw" / "realistic_sumstats.tsv"


def _cli(capsys, *args, code=0):
    assert v5.main(list(map(str, args))) == code
    output = capsys.readouterr().out.splitlines()
    assert len(output) == 1
    return json.loads(output[0])


@pytest.mark.parametrize(
    "query, filters, first",
    [
        ("lead variants", {"input": "sumstats", "topic": "select"}, "ops.get_lead"),
        ("regional plot", {"input": "sumstats", "topic": "plot"}, "viz.plot_region"),
        ("phenotype assembly", {"input": "none"}, "phenotype.assemble"),
        ("zzzyyxx", {}, None),
    ],
)
def test_search_on_all_surfaces(query, filters, first, capsys):
    result = gl.catalog.search(query, **filters)
    flags = [arg for key, value in filters.items() for arg in (f"--{key}", value)]
    assert _cli(capsys, "search", query, *flags)["value"] == result
    assert (result[0]["id"] if result else None) == first
    web = ROOT / "docs" / "reference" / "explorer.json"
    records = json.loads(web.read_text(encoding="utf-8"))["ops"]
    if first:
        detail = gl.catalog.describe(first)
        assert _cli(capsys, "describe", first)["value"] == detail
        assert next(op for op in records if op["id"] == first) == detail
        assert detail["links"]["example"]

    if node := shutil.which("node"):
        script = """
const search = require(process.argv[1]).searchOps;
const catalog = require(process.argv[2]);
const filters = JSON.parse(process.argv[4]);
process.stdout.write(JSON.stringify(
  search(catalog, process.argv[3], filters.topic, filters.input).map(op => op.id)
));
"""
        js = ROOT / "docs" / "javascripts" / "op_explorer.js"
        output = subprocess.check_output([node, "-e", script, str(js), str(web), query, json.dumps(filters)])
        assert json.loads(output) == [op["id"] for op in result]


def test_list_query_and_errors(capsys):
    for kind in ("topics", "ops", "pipelines"):
        assert _cli(capsys, "list", kind)["value"] == getattr(gl.catalog, f"list_{kind}")()
    assert _cli(capsys, "describe", "qc-standard")["value"] == gl.catalog.describe("qc-standard")
    assert _cli(capsys, "describe", "loci", "lead")["value"] == gl.catalog.describe("ops.get_lead")
    assert _cli(capsys, "describe", "unknown.op", code=2)["error"]["type"] == "UsageError"
    assert _cli(capsys, "search", "--topic", "unknown", code=2)["error"]["type"] == "UsageError"
    from gwaslab_agent.io.formatbook import get_formats_list

    assert _cli(capsys, "list", "formats")["value"] == sorted(get_formats_list())
    with pytest.raises(ValueError, match="unknown op"):
        gl.catalog.describe("unknown.op")
    with pytest.raises(ValueError, match="unknown input kind"):
        gl.catalog.search(input="invalid")


def test_query_cli_does_not_import_execution_package():
    script = """
import sys
from gwaslab_agent_cli.v5 import main
for argv in (['list', 'topics'], ['list', 'formats'], ['search', 'regional plot'], ['describe', 'viz.plot_region']):
    assert main(argv) == 0
assert not any(name == 'gwaslab_agent' or name.startswith('gwaslab_agent.') for name in sys.modules)
assert not {'pandas', 'numpy', 'polars', 'matplotlib'}.intersection(sys.modules)
"""
    output = subprocess.check_output([sys.executable, "-c", script], env=checkout_cli_env(), timeout=30)
    assert len(output.splitlines()) == 4


def test_registered_calls_resolve_and_cli_examples_parse():
    for summary in gl.catalog.list_ops():
        op = gl.catalog.describe(summary["id"])
        python = op["python"]
        module, name = python["name"].rsplit(".", 1)
        if python["owner"]:
            module = getattr(gl, python["owner"])
        else:
            module = importlib.import_module(module)
        assert callable(getattr(module, name)), op["id"]
        ast.parse(python["example"])
        build_op_parser(op).parse_args(shlex.split(op["cli"]["example"])[3:])

    assembly = gl.catalog.describe("phenotype.assemble")
    assert assembly["python"]["name"] == "gwaslab_agent.assemble_phenotype"
    assert {param["name"] for param in assembly["python"]["params"]} == {"config", "out"}
    gtf = gl.catalog.describe("io.read_gtf")
    assert gtf["python"]["name"] == "gwaslab_agent.io.read_annotation"
    assert gtf["python"]["fixed"] == {"format": "gtf"}
    assert "chrom" in {param["name"] for param in gtf["python"]["params"]}
    assert "--chromosome" in {param["flag"] for param in gtf["params"]}


def test_raw_lead_matches_gsf_and_python(tmp_path, capsys):
    ss = gl.load(RAW, fmt="auto", build="19", verbose=False)
    gsf = tmp_path / "study.gsf"
    ss.save(fmt="gsf", out=gsf, verbose=False)
    from_raw, from_gsf = tmp_path / "raw.tsv", tmp_path / "gsf.tsv"
    assert _cli(capsys, "loci", "lead", "--in", RAW, "--input-build", "19", "--out", from_raw,
                "--quiet")["op"] == "ops.get_lead"
    _cli(capsys, "ops", "get-lead", "--in", gsf, "--out", from_gsf, "--quiet")
    assert from_raw.read_bytes() == from_gsf.read_bytes()
    expected = ss.lead_variants(verbose=False)
    actual = pd.read_csv(from_raw, sep="\t")
    assert len(actual) == len(expected) > 0
    assert actual["SNPID"].tolist() == expected["SNPID"].tolist()

    error = _cli(capsys, "loci", "lead", "--in", gsf, "--input-build", "19", code=2)
    assert error["op"] == "ops.get_lead"
    assert "raw input options" in error["error"]["message"]
    result = _cli(capsys, "loci", "lead", "--in", RAW, "--input-build", "19", "--dry-run")
    assert result["call"]["load"] == {"fmt": "auto", "build": "19", "tab_fmt": "tsv"}


def test_direct_raw_csv_supports_plotting(tmp_path, capsys):
    raw_csv = tmp_path / "study.csv"
    pd.read_csv(RAW, sep="\t").to_csv(raw_csv, index=False)
    out = tmp_path / "plot.png"
    value = _cli(capsys, "plot", "manhattan", "--in", raw_csv, "--input-table-format", "csv",
                 "--input-build", "19", "--out", out, "--quiet")
    assert value["op"] == "viz.plot_manhattan"
    assert out.read_bytes().startswith(b"\x89PNG")

    regional = tmp_path / "regional.png"
    value = _cli(capsys, "plot", "region", "--in", raw_csv, "--input-table-format", "csv",
                 "--input-build", "19", "--region", "1:10000000-20000000", "--no-show-genes",
                 "--no-show-recombination", "--out", regional, "--quiet")
    assert value["op"] == "viz.plot_region"
    assert regional.read_bytes().startswith(b"\x89PNG")


def test_typed_gtf_lookup_matches_cli(tmp_path, capsys):
    fixture = ROOT / "test" / "fixtures" / "data" / "demo_panel.gtf"
    out = tmp_path / "annotations.tsv"
    result = _cli(capsys, "io", "read-gtf", "--filepath-or-buffer", fixture, "--chromosome", "7",
                  "--out", out, "--quiet")
    assert result["op"] == "io.read_gtf"
    result = pd.read_csv(out, sep="\t")
    expected = gl.io.read_annotation(fixture, format="gtf", chrom="7")
    assert len(result) == len(expected) > 0
    assert result["feature"].tolist() == expected["feature"].tolist()


def test_io_readers_keep_the_io_group_and_python_parameter_names():
    from gwaslab_agent_cli.catalog_build import _aliases, _command

    op = {"id": "io.read_ldsc", "group": "io", "name": "read_ldsc", "topic": "h2_rg"}
    op["command"] = _command(op)
    assert op["command"] == "gwaslab-agent io read-ldsc"
    assert _aliases(op, "gwaslab-agent io read-ldsc") == ["gwaslab-agent heritability read-ldsc"]
    # a task op keeps its task group; its <group> <name> spelling is the only alias
    task = {"id": "ops.get_lead", "group": "ops", "name": "get_lead", "topic": "select"}
    task["command"] = _command(task)
    assert (task["command"], _aliases(task, "gwaslab-agent ops get-lead")) == ("gwaslab-agent loci lead",
                                                                         ["gwaslab-agent ops get-lead"])
    for oid, fmt in (("io.read_ldsc", "ldsc"), ("io.read_popcorn", "popcorn"), ("io.read_greml", "greml")):
        record = gl.catalog.describe(oid)
        assert record["command"] == f"gwaslab-agent io read-{fmt}"
        assert f"gwaslab-agent heritability read-{fmt}" in record["cli"]["aliases"]
        assert record["params"][0]["name"] == record["python"]["params"][0]["name"] == "path"
        assert record["python"]["fixed"] == {"format": fmt}


def test_read_ldsc_cli_matches_python_under_both_spellings(tmp_path, capsys):
    log = ROOT / "test" / "ref" / "ldsc_logs" / "simulated_h2_1.log"
    outs = []
    for i, group in enumerate(("io", "heritability")):
        out = tmp_path / f"{group}.tsv"
        assert _cli(capsys, group, "read-ldsc", "--path", log, "--out", out, "--quiet")["op"] == "io.read_ldsc"
        outs.append(out)
    assert outs[0].read_bytes() == outs[1].read_bytes()
    table = pd.read_csv(outs[0], sep="\t")
    # "Total Observed scale h2: 0.1583 (0.0281)" in the log
    assert table["h2_obs"].tolist() == [pytest.approx(0.1583)]
    assert table["h2_se"].tolist() == [pytest.approx(0.0281)]
    python = gl.io.read_table([str(log)], format="ldsc", mode="h2")
    assert table["h2_obs"].tolist() == pytest.approx(python["h2_obs"].astype(float).tolist())
