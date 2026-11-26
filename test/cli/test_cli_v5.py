"""v5 CLI: manifest-only commands, op execution, pipelines, JSON result and exit codes."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RAW = REPO / "test" / "raw" / "realistic_sumstats.tsv"


def run(*args: str, cwd: Path = REPO, env: dict | None = None) -> tuple[int, dict, str]:
    """Run ``gwaslab ARGS``; stdout must be exactly one JSON object."""
    base = {"PYTHONPATH": str(REPO / "src"), "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
            "MPLBACKEND": "Agg", "HOME": os.environ.get("HOME", "/tmp")}
    proc = subprocess.run(
        [sys.executable, "-m", "gwaslab_cli.main", *args],
        cwd=cwd, capture_output=True, text=True, timeout=60, env={**base, **(env or {})},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    assert len(lines) == 1, proc.stdout + proc.stderr
    return proc.returncode, json.loads(lines[0]), proc.stderr


def ok(*args: str, **kwargs) -> dict:
    code, result, err = run(*args, **kwargs)
    assert code == 0, (result, err[-3000:])
    assert result["status"] == "ok"
    return result


@pytest.fixture(scope="module")
def gsf(tmp_path_factory) -> Path:
    """realistic_sumstats.tsv loaded as GSF with build 19."""
    path = tmp_path_factory.mktemp("cli") / "s.gsf"
    ok("io", "load", "--path", str(RAW), "--fmt", "auto", "--build", "19", "--out", str(path), "--quiet")
    return path


def rows(result: dict) -> int:
    return result["summary"]["rows_out"]


# --- manifest-only commands -----------------------------------------------------------

def test_list_and_describe_do_not_import_gwaslab():
    code = (
        "import sys; from gwaslab_cli import v5; "
        "v5.main(['list','ops']); v5.main(['describe','qc.fix_chr']); v5.main(['version']); "
        "print(sorted(m for m in sys.modules if m == 'gwaslab' or m.startswith('gwaslab.')), file=sys.stderr)"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"})
    assert proc.returncode == 0, proc.stderr
    assert proc.stderr.strip().splitlines()[-1] == "[]"


def test_describe_schema():
    entry = ok("describe", "qc.fix_chr")["value"]
    assert entry["command"] == "gwaslab qc fix-chr"
    assert entry["input"] == "sumstats" and entry["output"] == "sumstats"
    assert "remove" in {p["name"] for p in entry["params"]}


def test_version_is_json():
    from importlib.metadata import version

    result = ok("version")
    assert result["op"] == "version" and result["value"] == version("gwaslab")


def test_list_pipelines_and_formats():
    names = {p["pipeline"] for p in ok("list", "pipelines")["value"]}
    assert {"qc-standard", "harmonize-standard", "liftover", "format-convert", "ldsc-munge",
            "plot-standard", "lead-and-novel", "report"} <= names
    assert "ldsc" in ok("list", "formats")["value"]
    assert ok("describe", "liftover")["value"]["pipeline"] == "liftover"


def test_list_styles_matches_themes():
    from gwaslab.viz.themes import list_themes

    styles = ok("list", "styles")["value"]
    assert [s["style"] for s in styles] == ["gwaslab"]
    assert [s["style"] for s in styles] == [t["name"] for t in list_themes()]


def test_validate_ssf_has_a_standalone_cli(tmp_path):
    path = tmp_path / "study.tsv"
    path.write_text(
        "chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\t"
        "standard_error\teffect_allele_frequency\tp_value\n"
        "23\t100\tA\tG\t0.1\t0.02\t0.2\t0\n",
        encoding="utf-8",
    )
    args = ("io", "validate-ssf", "--path", str(path), "--minimum-rows", "1")
    status, result, _ = run(*args)
    assert status == 3
    assert result["error"]["type"] == "InputError"
    assert "Line 2: invalid p_value" in result["error"]["message"]
    assert ok(*args, "--pval-zero")["value"]["valid"] is True


# --- usage and exit codes (§4.5, §9) --------------------------------------------------

@pytest.mark.parametrize("argv", [[], ["--help"], ["-h"], ["qc", "basic-check", "--help"]])
def test_help_goes_to_stderr(argv):
    proc = subprocess.run([sys.executable, "-m", "gwaslab_cli.main", *argv], capture_output=True, text=True,
                          env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"})
    assert proc.returncode == 0 and proc.stdout == ""
    assert "usage" in proc.stderr


@pytest.mark.parametrize("argv", [
    ["--input", "x.tsv", "--qc", "--out", "o.tsv"],
    ["--input", "x.tsv", "--help"],
    ["-i", "x.tsv"],
])
def test_v4_flags_exit_2_with_hint(argv):
    code, result, _ = run(*argv)
    assert code == 2
    assert result["error"]["type"] == "UsageError"
    assert "gwaslab list pipelines" in result["error"]["message"]
    assert "gwaslab list ops" in result["error"]["message"]
    assert result["error"]["hint"]["command"] == "gwaslab list pipelines"


@pytest.mark.parametrize("argv", [
    ["qc", "no-such-op"], ["no-such-group", "x"], ["list", "bogus"], ["qc"],
    ["formatbook", "list"], ["download-sumstats", "GCST1"],
])
def test_usage_errors_exit_2(argv):
    code, result, _ = run(*argv)
    assert code == 2
    assert result["status"] == "error" and result["error"]["type"] == "UsageError"


def test_bad_flag_is_usage_error():
    code, _, _ = run("qc", "fix-chr", "--in", "x.gsf", "--bogus", "1")
    assert code == 2


def test_missing_input_is_input_error(tmp_path):
    code, result, _ = run("qc", "fix-chr", "--in", str(tmp_path / "missing.gsf"), "--out", str(tmp_path / "o.gsf"))
    assert code == 3
    assert result["error"]["type"] == "InputError"


def test_input_error_has_hint(tmp_path):
    loaded = tmp_path / "nobuild.gsf"
    ok("io", "load", "--path", str(RAW), "--out", str(loaded), "--quiet")
    code, result, _ = run("io", "save", "--in", str(loaded), "--fmt", "ldsc", "--hapmap3",
                          "--out", str(tmp_path / "hm3"), "--quiet")
    assert code == 3
    assert result["error"]["hint"]["op"] == "qc.set_build"


def test_dry_run_runs_nothing(tmp_path):
    out = tmp_path / "o.gsf"
    result = ok("io", "load", "--path", str(RAW), "--out", str(out), "--dry-run")
    assert result["dry_run"] is True
    assert not out.exists()


# --- config and references ------------------------------------------------------------

def test_config_group_is_routed(tmp_path):
    env = {"HOME": str(tmp_path)}
    data = tmp_path / "refdata"
    ok("config", "set-default-directory", "--dir-path", str(data), env=env)
    value = ok("config", "get-default-directory", env=env)["value"]
    assert Path(value).resolve() == data.resolve()


def test_reference_registry(tmp_path):
    env = {"HOME": str(tmp_path)}
    panel = tmp_path / "panel.vcf.gz"
    panel.write_bytes(b"vcf")
    ok("reference", "add-local-data", "--keyword", "test_panel", "--local-path", str(panel), env=env)
    assert "test_panel" in ok("list", "refs", env=env)["value"]
    assert ok("reference", "get-path", "--name", "test_panel", env=env)["value"] == str(panel.resolve())
    ok("reference", "remove-local-record", "--keyword", "test_panel", env=env)
    assert "test_panel" not in ok("list", "refs", env=env)["value"]
    assert panel.exists()


def test_reference_check_format():
    value = ok("reference", "check-format", "--path", "ldsc")["value"]
    assert value["meta_data"]["format_name"] == "ldsc"


# --- ops on a GSF ---------------------------------------------------------------------

def test_chain_fix_lead_plot(gsf, tmp_path):
    out = tmp_path / "s.gsf"
    result = ok("qc", "fix-chr", "--in", str(gsf), "--out", str(out), "--quiet")
    assert result["summary"]["rows_in"] == result["summary"]["rows_out"]
    leads = tmp_path / "leads.tsv"
    ok("ops", "get-lead", "--in", str(out), "--sig-level", "1e-5", "--window-kb", "250", "--out", str(leads), "--quiet")
    assert leads.exists()
    for op in ("plot-mqq", "plot-qq", "plot-manhattan"):
        png = tmp_path / f"{op}.png"
        ok("viz", op, "--in", str(out), "--out", str(png), "--quiet")
        assert png.stat().st_size > 0


@pytest.mark.parametrize("args, expected", [
    (["ops", "filter-value", "--expr", "CHR IN (1, 2)"], 3),
    (["ops", "filter-value", "--expr", "SNPID NOT IN ('6:3265891_A_G')"], 11),
    (["ops", "filter-region", "--region", "1:10949460-10949464"], 1),
    (["ops", "filter-region", "--region", "1:10949460-10949464", "--no-keep"], 11),
    (["ops", "filter-variants", "--kind", "snp"], 12),
    (["ops", "search", "--variant-ids", "6:3265891_A_G", "1:10949462_C_T"], 2),
    (["ops", "filter-flanking", "--variant-ids", "1:10949462_C_T", "--window-kb", "500"], 1),
])
def test_filters(gsf, tmp_path, args, expected):
    assert rows(ok(*args, "--in", str(gsf), "--out", str(tmp_path / "f.gsf"), "--quiet")) == expected


def test_filter_region_bed(gsf, tmp_path):
    bed = tmp_path / "k.bed"
    bed.write_text("1\t10949460\t10949464\n")
    assert rows(ok("ops", "filter-region", "--in", str(gsf), "--bed", str(bed),
                   "--out", str(tmp_path / "f.gsf"), "--quiet")) == 1


def test_fill_data(tmp_path):
    raw = tmp_path / "ml.tsv"
    raw.write_text("SNPID\tCHR\tPOS\tEA\tNEA\tMLOG10P\nrs1\t1\t100\tA\tG\t8.0\nrs2\t1\t200\tG\tA\t10.0\n")
    g = tmp_path / "ml.gsf"
    ok("io", "load", "--path", str(raw), "--fmt", "gwaslab", "--out", str(g), "--quiet")
    ok("qc", "fill-data", "--in", str(g), "--cols", "P", "P_MANTISSA", "P_EXPONENT", "--out", str(g), "--quiet")
    out = ok("io", "save", "--in", str(g), "--fmt", "gwaslab", "--no-gzip", "--out", str(tmp_path / "o"),
             "--quiet")["outputs"]["sumstats"]
    import pandas as pd

    df = pd.read_csv(out, sep="\t")
    assert {"P", "P_MANTISSA", "P_EXPONENT"} <= set(df.columns)
    assert df["P"].iloc[0] == pytest.approx(1e-8)


def test_liftover_and_vcf(gsf, tmp_path):
    lifted = tmp_path / "hg38.gsf"
    ok("harmonize", "liftover", "--in", str(gsf), "--to-build", "38", "--out", str(lifted), "--quiet")
    outputs = ok("io", "save", "--in", str(lifted), "--fmt", "vcf", "--bgzip", "--tabix",
                 "--out", str(tmp_path / "hg38"), "--quiet")["outputs"]
    vcf = Path(outputs["sumstats"])
    index = Path(outputs["tbi"])
    assert vcf == tmp_path / "hg38.vcf.gz" and vcf.is_file()
    assert index == tmp_path / "hg38.vcf.gz.tbi" and index.is_file()


@pytest.mark.parametrize("fmt", ["ldsc", "ssf", "gwaslab"])
def test_format_conversion(gsf, tmp_path, fmt):
    out = ok("io", "save", "--in", str(gsf), "--fmt", fmt, "--out", str(tmp_path / "c"), "--quiet")["outputs"]
    assert Path(out["sumstats"]).stat().st_size > 0


def test_extract_novel_with_known_table(gsf, tmp_path):
    known = tmp_path / "known.tsv"
    known.write_text("CHR\tPOS\tSNPID\n1\t10949000\tk1\n")
    novel = tmp_path / "novel.tsv"
    ok("analysis", "get-novel", "--in", str(gsf), "--known-path", str(known), "--sig-level", "1e-5",
       "--out", str(novel), "--quiet")
    assert novel.exists()


def test_report_html(gsf, tmp_path):
    out = ok("viz", "report", "--in", str(gsf), "--out", str(tmp_path / "r.html"), "--quiet")["outputs"]
    assert Path(out["report"]).read_text(encoding="utf-8").lstrip().lower().startswith("<!doctype html")


# --- pipelines ------------------------------------------------------------------------

def test_run_builtin_pipeline(tmp_path):
    result = ok("run", "format-convert", "--in", str(RAW), "--set", "to_fmt=ldsc", "--out-dir", str(tmp_path), "--quiet")
    assert [s["op"] for s in result["steps"]] == ["qc.basic_check", "io.save"]
    assert (tmp_path / "run.json").exists()
    assert any(path.endswith(".ldsc.tsv.gz") and Path(path).is_file() for path in result["outputs"].values())


def test_history_replay(tmp_path):
    chain = tmp_path / "chain.gsf"
    ok("io", "load", "--path", str(RAW), "--out", str(chain), "--quiet")
    ok("qc", "set-build", "--in", str(chain), "--build", "19", "--out", str(chain), "--quiet")
    ok("ops", "filter-value", "--in", str(chain), "--expr", "EAF >= 0.2", "--out", str(chain), "--quiet")
    steps = tmp_path / "steps.yaml"
    records = ok("io", "history", "--in", str(chain), "--as-pipeline", str(steps), "--quiet")["value"]
    assert [r["op"] for r in records][:3] == ["io.load", "qc.set_build", "ops.filter_value"]
    result = ok("run", str(steps), "--in", str(RAW), "--out-dir", str(tmp_path / "replay"), "--quiet")
    assert [s["op"] for s in result["steps"]] == ["qc.set_build", "ops.filter_value"]
    assert result["steps"][-1]["rows_out"] == 11


def test_run_unknown_pipeline_is_usage_error(tmp_path):
    code, result, _ = run("run", "no-such-pipeline", "--in", str(RAW), "--out-dir", str(tmp_path))
    assert code == 2 and result["error"]["type"] == "UsageError"


def test_missing_external_tool_is_dependency_error():
    import subprocess

    from gwaslab_cli.result import error_result

    try:
        subprocess.run(["gwaslab-no-such-tool-xyz"], check=True)
    except FileNotFoundError as exc:
        result, code = error_result("harmonize.harmonize", exc)
    assert code == 4 and result["error"]["type"] == "DependencyError"
    try:
        subprocess.run("gwaslab-no-such-tool-xyz", shell=True, check=True, capture_output=True)
    except subprocess.CalledProcessError as exc:
        result, code = error_result("harmonize.harmonize", exc)
    assert code == 4
    result, code = error_result("io.load", FileNotFoundError(2, "No such file", "data.tsv"))
    assert code == 1


@pytest.mark.parametrize(("flag", "expected"), [
    ([], 0.151970), (["--no-or-to-rr"], 0.8655), (["--or-to-rr"], 0.1152),
])
def test_cli_get_power_binary_models_are_quiet(flag, expected):
    code, result, stderr = run(
        "ops", "get-power", "--genotype-or", "1.5", "--daf", "0.1", "--n-case", "1000",
        "--n-control", "2000", "--prevalence", "0.3", "--quiet", *flag,
    )
    assert code == 0, result
    assert result["value"] == pytest.approx(expected, abs=0.0001)
    assert not stderr


def test_cli_get_beta_writes_table(tmp_path):
    target = tmp_path / "beta.tsv"
    result = ok("ops", "get-beta", "--n-samples", "10000", "--n-matrix", "10",
                "--out", str(target), "--quiet")
    assert result["outputs"]["out"] == str(target)
    rows = target.read_text().splitlines()
    assert rows[0] == "0\t1"
    assert len(rows) == 11


# --- global flags, none values and reported outputs -----------------------------------

def test_threads_flag_reaches_ops_and_pipelines(gsf, tmp_path):
    call = ok("qc", "basic-check", "--in", str(gsf), "--out", str(tmp_path / "o.gsf"), "--threads", "4",
              "--dry-run")["call"]
    assert call["params"] == {"threads": 4}
    call = ok("qc", "fix-chr", "--in", str(gsf), "--out", str(tmp_path / "o.gsf"), "--threads", "4",
              "--dry-run")["call"]
    assert call["params"] == {}  # fix_chr takes no threads: the flag only limits polars
    steps = ok("run", "qc-standard", "--in", str(RAW), "--out-dir", str(tmp_path), "--threads", "3",
               "--dry-run")["value"]["steps"]
    assert steps[0]["op"] == "qc.basic_check" and steps[0]["params"]["threads"] == 3
    steps = ok("run", "qc-standard", "--in", str(RAW), "--out-dir", str(tmp_path), "--threads", "3",
               "--set", "threads=2", "--dry-run")["value"]["steps"]
    assert steps[0]["params"]["threads"] == 2  # an explicit --set wins
    code, result, _ = run("qc", "basic-check", "--in", str(gsf), "--out", str(tmp_path / "o.gsf"),
                          "--threads", "0", "--dry-run")
    assert (code, result["error"]["type"]) == (2, "UsageError")


@pytest.mark.parametrize("args, expected", [
    (["qc", "remove-dup", "--keep-col", "none"], {"keep_col": None}),
    (["qc", "remove-dup", "--keep-col", "NULL"], {"keep_col": None}),
    (["qc", "remove-dup", "--keep", "NONE"], {"keep": "none"}),  # a choice, not None
    (["qc", "remove-dup", "--keep", "Last"], {"keep": "last"}),
    (["ops", "get-gc", "--mode", "z"], {"mode": "Z"}),
    (["ops", "get-gc", "--mode", "none"], {"mode": None}),
    (["ops", "filter-value", "--expr", "none"], {"expr": "none"}),  # text where None is not accepted
])
def test_none_values_and_case_insensitive_choices(gsf, tmp_path, args, expected):
    assert ok(*args, "--in", str(gsf), "--out", str(tmp_path / "o.gsf"), "--dry-run")["call"]["params"] == expected


def test_none_for_a_parameter_that_needs_a_value_is_usage_error(gsf):
    code, result, _ = run("ops", "get-lead", "--in", str(gsf), "--sig-level", "none", "--dry-run")
    assert (code, result["error"]["type"]) == (2, "UsageError")
    assert "--sig-level" in result["error"]["message"]


def test_reported_outputs_are_the_files_written(gsf, tmp_path):
    result = ok("qc", "fix-chr", "--in", str(gsf), "--out", str(tmp_path / "fixed.tsv"), "--quiet")
    written = Path(result["outputs"]["out"])
    assert written.suffix == ".gsf" and written.is_file()  # GSF output is named .gsf, the path says which
    assert not (tmp_path / "fixed.tsv").exists()
    pipeline = tmp_path / "p.yaml"
    pipeline.write_text("pipeline: p\nversion: 1\ninputs:\n  sumstats: {kind: sumstats, fmt: auto}\nsteps:\n"
                        "  - op: qc.fix_chr\n    out: ${out_dir}/fixed.tsv\n"
                        "  - op: io.save\n    fmt: ldsc\n    out: ${out_dir}/s\n", encoding="utf-8")
    run_result = ok("run", str(pipeline), "--in", str(RAW), "--out-dir", str(tmp_path / "run"), "--quiet")
    assert Path(run_result["outputs"]["step1.out"]).suffix == ".gsf"
    assert run_result["outputs"]["step2.sumstats"] == str(tmp_path / "run" / "s.ldsc.tsv.gz")
    for path in run_result["outputs"].values():
        assert Path(path).is_file(), path
