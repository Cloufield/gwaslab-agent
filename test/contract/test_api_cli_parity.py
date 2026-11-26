"""Every op gives the same table through the Python API and the CLI (ARCHITECTURE.md §5.7, L4–L5).

Both sides start from the same GSF. The Python side calls the method on ``load_gsf``; the CLI
side runs ``gwaslab-agent <group> <op> --in X --out Y`` in-process (``gwaslab_agent_cli.v5.main``), which
parses the flags from the manifest and writes a GSF. The two tables must have the same
content checksum (``pipeline.outputs.table_checksum``, stable across the GSF round trip).

Every sumstats → sumstats op in the manifest is either in ``CASES`` or in ``EXCLUDED`` with
the reason; a new op fails ``test_every_sumstats_op_is_covered`` until it is placed.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from _support.op_cases import CASES, EXCLUDED, RAW, build_inputs
from gwaslab_agent.common.registry import MANIFEST_PATH, load_manifest
from gwaslab_agent.pipeline.outputs import table_checksum

MANIFEST = {o["id"]: o for o in load_manifest(MANIFEST_PATH)["ops"]}

def _cli_args(entry: dict[str, Any], kwargs: dict[str, Any]) -> list[str]:
    """Render keyword arguments as the op's CLI flags (from the manifest)."""
    by_name = {p["name"]: p for p in entry["params"]}
    args: list[str] = []
    for name, value in kwargs.items():
        p = by_name[name]
        flag = p["flag"]
        if p["type"] == "bool":
            args.append(flag if value else "--no-" + flag[2:])
        elif isinstance(value, (list, tuple)):
            args += [flag, *map(str, value)]
        elif isinstance(value, dict):
            args += [flag, json.dumps(value)]
        else:
            args += [flag, str(value)]
    return args


@pytest.fixture(scope="module")
def gsfs(tmp_path_factory):
    from gwaslab_agent.sumstats.sumstats import load_gsf

    paths = build_inputs(tmp_path_factory.mktemp("parity"))
    return {key: (path, load_gsf(path, verbose=False)) for key, path in paths.items()}


def _python(entry: dict[str, Any], baseline, kwargs: dict[str, Any]):
    obj = baseline.copy()
    method = entry["qualname"].split(".")[-1]
    result = getattr(obj, method)(**kwargs)
    if isinstance(result, tuple) and result and hasattr(result[0], "data"):
        result = result[0]
    return result if result is not None and hasattr(result, "data") else obj


def _main(argv: list[str], capsys) -> dict[str, Any]:
    from gwaslab_agent_cli import v5

    capsys.readouterr()
    code = v5.main(argv)
    printed = capsys.readouterr().out.strip().splitlines()
    assert len(printed) == 1, printed
    result = json.loads(printed[0])
    assert code == 0 and result["status"] == "ok", result
    return result


def _cli(entry: dict[str, Any], gsf: Path, kwargs: dict[str, Any], out: Path, capsys):
    from gwaslab_agent.sumstats.sumstats import load_gsf

    group, name = entry["id"].split(".", 1)
    result = _main([group, name.replace("_", "-"), "--in", str(gsf), "--out", str(out), "--quiet",
                    *_cli_args(entry, kwargs)], capsys)
    assert Path(result["outputs"]["out"]).is_file()
    return load_gsf(result["outputs"]["out"], verbose=False)


def _last_step(obj) -> dict[str, Any]:
    """The op's step record with run-specific fields dropped and values as JSON would hold them."""
    from gwaslab_agent.common.history import steps_of

    record = steps_of(obj.meta)[-1]
    params = {k: v for k, v in record["params"].items() if k != "verbose"}
    return json.loads(json.dumps({"op": record["op"], "params": params, "rows_in": record["rows_in"],
                                  "rows_out": record["rows_out"]}, default=str))


def _state(obj) -> dict[str, Any]:
    return {"checksum": table_checksum(obj), "columns": list(obj.data.columns), "build": obj.build,
            "species": obj.species, "step": _last_step(obj)}


@pytest.mark.parametrize("case", sorted(CASES))
def test_api_and_cli_give_the_same_table(case, gsfs, tmp_path, capsys):
    op_id = case.split("[")[0]
    which, kwargs = CASES[case]
    entry = MANIFEST[op_id]
    path, baseline = gsfs[which]
    api = _state(_python(entry, baseline, kwargs))
    cli = _state(_cli(entry, path, kwargs, tmp_path / "out.gsf", capsys))
    assert api == cli


def test_table_output_matches(gsfs, tmp_path, capsys):
    import pandas as pd

    path, baseline = gsfs["checked"]
    expected = baseline.copy().get_lead(sig_level=1e-5, window_kb=250, verbose=False)
    out = tmp_path / "leads.tsv"
    result = _main(["loci", "lead", "--in", str(path), "--sig-level", "1e-5", "--window-kb", "250",
                    "--out", str(out), "--quiet"], capsys)
    assert result["outputs"] == {"out": str(out)}
    written = pd.read_csv(out, sep="\t")
    assert len(expected) > 0 and list(written.columns) == list(map(str, expected.columns))
    for col in ("SNPID", "CHR", "POS"):
        assert written[col].astype(str).tolist() == expected[col].astype(str).tolist()
    pd.testing.assert_series_equal(written["P"], expected["P"].reset_index(drop=True).astype(float),
                                   check_names=False, rtol=1e-12)


@pytest.mark.parametrize("args, kwargs", [([], {}), (["--mode", "z", "--level", "0.5"], {"mode": "Z", "level": 0.5})])
def test_value_output_matches(gsfs, capsys, args, kwargs):
    path, baseline = gsfs["checked"]
    expected = baseline.copy().get_gc(verbose=False, **kwargs)
    value = _main(["stats", "get-gc", "--in", str(path), "--quiet", *args], capsys)["value"]
    assert value == pytest.approx(float(expected), rel=1e-12)


@pytest.mark.parametrize("args, kwargs", [
    ([], {}),
    (["--genotype-or", "1.2", "--or-to-rr"], {"genotype_or": 1.2, "or_to_rr": True}),
    (["--mode", "q", "--effect-size", "0.05", "--n-samples", "50000", "--sig-level", "5e-8"],
     {"mode": "q", "effect_size": 0.05, "n_samples": 50000, "sig_level": 5e-8}),
])
def test_input_none_op_matches(capsys, args, kwargs):
    from gwaslab_agent.api.ops import get_power

    value = _main(["stats", "get-power", "--quiet", *args], capsys)["value"]
    assert value == pytest.approx(get_power(verbose=False, **kwargs), rel=1e-12)


def test_figure_matches(gsfs, tmp_path, capsys):
    import matplotlib

    matplotlib.use("Agg")
    path, baseline = gsfs["checked"]
    api_png, cli_png = tmp_path / "api.png", tmp_path / "cli.png"
    baseline.copy().plot_qq(out=str(api_png), verbose=False)
    result = _main(["plot", "qq", "--in", str(path), "--out", str(cli_png), "--quiet"], capsys)
    assert result["outputs"]["out"] == str(cli_png)
    from PIL import Image

    with Image.open(api_png) as a, Image.open(cli_png) as b:
        assert a.size == b.size
        assert a.tobytes() == b.tobytes()  # same pixels (PNG metadata may carry a timestamp)


@pytest.mark.parametrize("load_args, load_kwargs", [
    (["--input-format", "gwaslab", "--input-build", "19"], {"fmt": "gwaslab", "build": "19"}),
    ([], {}),
])
def test_raw_input_route_matches(tmp_path, capsys, load_args, load_kwargs):
    import gwaslab_agent as gl
    from gwaslab_agent.sumstats.sumstats import load_gsf

    raw = RAW / "dirty_sumstats.tsv"
    api = gl.load(str(raw), verbose=False, **load_kwargs)
    api.basic_check(verbose=False)
    result = _main(["qc", "check", "--in", str(raw), "--out", str(tmp_path / "o.gsf"), "--quiet", *load_args],
                   capsys)
    cli = load_gsf(result["outputs"]["out"], verbose=False)
    assert _state(api) == _state(cli)


def test_threads_flag_matches_the_threads_argument(gsfs, tmp_path, capsys):
    path, baseline = gsfs["raw"]
    api = baseline.copy()
    api.basic_check(threads=2, verbose=False)
    result = _main(["qc", "check", "--in", str(path), "--out", str(tmp_path / "o.gsf"), "--threads", "2",
                    "--quiet"], capsys)
    from gwaslab_agent.sumstats.sumstats import load_gsf

    cli = load_gsf(result["outputs"]["out"], verbose=False)
    assert _state(api) == _state(cli)
    assert _state(cli)["step"]["params"] == {"threads": 2}


def test_every_sumstats_op_is_covered():
    ops = {i for i, o in MANIFEST.items() if o["input"] == "sumstats" and o["output"] == "sumstats"}
    covered = {c.split("[")[0] for c in CASES} | set(EXCLUDED)
    assert ops - covered == set(), "add these ops to CASES or EXCLUDED"
    assert covered - ops == set(), "these ops are gone or changed kind"
    assert not ({c.split("[")[0] for c in CASES} & set(EXCLUDED))
