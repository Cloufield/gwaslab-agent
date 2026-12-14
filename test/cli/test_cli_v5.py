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
        [sys.executable, "-m", "gwaslab_agent_cli.main", *args],
        cwd=cwd, capture_output=True, text=True, timeout=60, env={**base, **(env or {})},
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    assert len(lines) == 1, proc.stdout + proc.stderr
    return proc.returncode, strict_json(lines[0]), proc.stderr


def _no_constant(token: str):
    raise ValueError(f"non-standard JSON token {token}")


def strict_json(text: str) -> dict:
    """Parse ``text`` as strict JSON: ``NaN``/``Infinity`` are errors (§4.5)."""
    return json.loads(text, parse_constant=_no_constant)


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
        "import sys; from gwaslab_agent_cli import v5; "
        "v5.main(['list','ops']); v5.main(['describe','qc.fix_chr']); v5.main(['version']); "
        "print(sorted(m for m in sys.modules if m == 'gwaslab_agent' or m.startswith('gwaslab_agent.')), file=sys.stderr)"
    )
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                          env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"})
    assert proc.returncode == 0, proc.stderr
    assert proc.stderr.strip().splitlines()[-1] == "[]"


def test_describe_schema():
    entry = ok("describe", "qc.fix_chr")["value"]
    assert entry["command"] == "gwaslab-agent qc fix-chr"
    assert entry["input"] == "sumstats" and entry["output"] == "sumstats"
    assert "remove" in {p["name"] for p in entry["params"]}


def test_version_agrees_across_sources():
    import tomllib

    import gwaslab_agent as gl

    pyproject = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    manifest = json.loads((REPO / "src/gwaslab_agent/data/ops_manifest.json").read_text(encoding="utf-8"))
    result = ok("version")
    assert result["op"] == "version"
    assert result["value"] == gl.__version__ == manifest["gwaslab_version"] == pyproject


def test_version_without_distribution_metadata_reads_the_manifest(monkeypatch, capsys):
    import importlib.metadata

    from gwaslab_agent_cli import v5

    def missing(name):
        raise importlib.metadata.PackageNotFoundError(name)

    monkeypatch.setattr(importlib.metadata, "version", missing)
    assert v5.main(["version"]) == 0
    manifest = json.loads((REPO / "src/gwaslab_agent/data/ops_manifest.json").read_text(encoding="utf-8"))
    assert strict_json(capsys.readouterr().out)["value"] == manifest["gwaslab_version"]


@pytest.mark.parametrize("argv", [["version", "extra"], ["describe", "qc.basic_check", "--quiet"],
                                  ["describe", "qc", "basic-check", "--quiet"]])
def test_metadata_commands_reject_extra_arguments(argv):
    code, result, _ = run(*argv)
    assert (code, result["error"]["type"]) == (2, "UsageError")


def test_list_pipelines_and_formats():
    names = {p["pipeline"] for p in ok("list", "pipelines")["value"]}
    assert {"qc-standard", "harmonize-standard", "liftover", "format-convert", "ldsc-munge",
            "plot-standard", "lead-and-novel", "report"} <= names
    book = json.loads((REPO / "src/gwaslab_agent/data/formatbook.json").read_text(encoding="utf-8"))
    assert ok("list", "formats")["value"] == sorted(book)
    assert "ldsc" in book
    assert ok("describe", "liftover")["value"]["pipeline"] == "liftover"


def test_list_styles_matches_themes():
    from gwaslab_agent.viz.themes import list_themes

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
    proc = subprocess.run([sys.executable, "-m", "gwaslab_agent_cli.main", *argv], capture_output=True, text=True,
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
    assert "gwaslab-agent list pipelines" in result["error"]["message"]
    assert "gwaslab-agent list ops" in result["error"]["message"]
    assert result["error"]["hint"]["command"] == "gwaslab-agent list pipelines"


@pytest.mark.parametrize("argv", [
    ["qc", "no-such-op"], ["no-such-group", "x"], ["list", "bogus"], ["qc"],
    ["formatbook", "list"], ["download-sumstats", "GCST1"],
])
def test_usage_errors_exit_2(argv):
    code, result, _ = run(*argv)
    assert code == 2
    assert result["status"] == "error" and result["error"]["type"] == "UsageError"


def test_bad_flag_is_usage_error():
    code, result, _ = run("qc", "fix-chr", "--in", "x.gsf", "--bogus", "1")
    assert (code, result["error"]["type"]) == (2, "UsageError")
    assert "--bogus" in result["error"]["message"]


def test_group_help_marks_aliases():
    proc = subprocess.run([sys.executable, "-m", "gwaslab_agent_cli.main", "qc", "--help"], capture_output=True,
                          text=True, check=False, env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"})
    assert proc.returncode == 0 and proc.stdout == ""
    lines = proc.stderr.splitlines()
    assert "  basic-check (alias of check)" in lines and "  check" in lines


def test_threads_metavar_is_n():
    from gwaslab_agent_cli.build_parser import build_op_parser
    from gwaslab_agent_cli.manifest import read_manifest

    entry = next(o for o in read_manifest()["ops"] if o["id"] == "qc.fix_chr")
    assert "--threads N" in build_op_parser(entry).format_help()


@pytest.mark.parametrize("argv", [
    ["dev", "manifest", "--chek"], ["dev", "manifest", "--root"], ["dev"], ["dev", "nosuch"],
    ["dev", "audit"], ["dev", "check", "--check"], ["dev", "docs", "--write-baseline"],
])
def test_dev_flags_are_parsed(argv):
    code, result, _ = run(*argv)
    assert (code, result["error"]["type"]) == (2, "UsageError"), result


@pytest.mark.parametrize("argv", [["dev", "manifest"], ["dev", "structure", "--write-baseline"],
                                  ["dev", "audit", "qc.fix_chr"]])
def test_dev_refuses_to_write_outside_a_repository(argv, tmp_path):
    code, result, _ = run(*argv, "--root", str(tmp_path))
    assert (code, result["error"]["type"]) == (2, "UsageError")
    assert "no docs/ folder" in result["error"]["message"]
    assert list(tmp_path.iterdir()) == []


def test_usage_text_lists_dev_flags():
    proc = subprocess.run([sys.executable, "-m", "gwaslab_agent_cli.main"], capture_output=True, text=True,
                          check=False, env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"})
    for text in ("--check", "--write-baseline", "--root", "dev check", "audit OP_ID", "structure"):
        assert text in proc.stderr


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


def test_repeated_list_flags_extend(gsf, tmp_path):
    call = ok("qc", "fill-data", "--in", str(gsf), "--cols", "P", "--cols", "MAF", "MLOG10P",
              "--out", str(tmp_path / "o.gsf"), "--dry-run")["call"]
    assert call["params"]["cols"] == ["P", "MAF", "MLOG10P"]


# --- strict JSON, interrupts and bad paths ---------------------------------------------

def test_value_with_zero_se_is_null_not_nan():
    result = ok("heritability", "h2-se-to-p", "--h2", "0.1", "--h2-se", "0", "--quiet")
    assert result["value"] is None  # z = h2 / 0 has no P value


def test_infinite_se_converts_to_null():
    from scipy.stats import norm

    k, p = 0.1, 0.5
    z = norm.pdf(norm.ppf(1 - k))
    expected = 0.1 * k ** 2 * (1 - k) ** 2 / (p * (1 - p) * z ** 2)
    value = ok("heritability", "h2-obs-to-liab", "--h2-obs", "0.1", "--p-sample", str(p), "--k-pop", str(k),
               "--se-obs", "inf", "--quiet")["value"]
    assert value[0] == pytest.approx(expected, rel=1e-12)
    assert value[1] is None


def _patch_op(monkeypatch, fn):
    import gwaslab_agent.api.ops as api_ops

    monkeypatch.setattr(api_ops, "h2_se_to_p", fn)
    return ["heritability", "h2-se-to-p", "--h2", "1", "--h2-se", "1", "--quiet"]


def _main(argv, capsys) -> tuple[int, dict]:
    from gwaslab_agent_cli import v5

    capsys.readouterr()
    code = v5.main(argv)
    lines = [ln for ln in capsys.readouterr().out.splitlines() if ln.strip()]
    assert len(lines) == 1, lines
    return code, strict_json(lines[0])


def test_array_value_with_nan_is_strict_json(monkeypatch, capsys):
    import numpy as np

    argv = _patch_op(monkeypatch, lambda **_: np.array([[1.5, np.nan], [np.inf, 2.0]]))
    code, result = _main(argv, capsys)
    assert code == 0 and result["value"] == [[1.5, None], [None, 2.0]]


@pytest.mark.parametrize("exc, code, kind", [
    (KeyboardInterrupt(), 130, "Interrupted"),
    (SystemExit(7), 1, "SystemExit"),
    (SystemExit("message"), 1, "SystemExit"),
])
def test_interrupt_and_exit_inside_an_op_give_one_json_error(monkeypatch, capsys, exc, code, kind):
    def raise_it(**_):
        raise exc

    got, result = _main(_patch_op(monkeypatch, raise_it), capsys)
    assert (got, result["status"], result["error"]["type"]) == (code, "error", kind)


def test_exit_zero_inside_an_op_is_success(monkeypatch, capsys):
    def leave(**_):
        raise SystemExit(0)

    code, result = _main(_patch_op(monkeypatch, leave), capsys)
    assert (code, result["status"], result["value"]) == (0, "ok", None)


def test_op_error_exits_5(monkeypatch, capsys):
    from gwaslab_agent.common.errors import OpError

    def fail(**_):
        raise OpError("the op failed on valid input")

    code, result = _main(_patch_op(monkeypatch, fail), capsys)
    assert (code, result["error"]["type"], result["error"]["message"]) == (
        5, "OpError", "the op failed on valid input")


def test_missing_required_tool_exits_4(tmp_path):
    empty = tmp_path / "bin"
    empty.mkdir()
    vcf = tmp_path / "x.vcf.gz"
    vcf.write_bytes(b"")
    code, result, _ = run("harmonize", "process-vcf-to-hfd5", "--vcf", str(vcf), "--directory", str(tmp_path),
                          "--quiet", env={"PATH": str(empty)})
    assert (code, result["error"]["type"]) == (4, "DependencyError")
    assert "bcftools" in result["error"]["message"]


@pytest.mark.parametrize("out", ["{file}/o.gsf", "/proc/nonexistent/o.gsf", "{ro}/o.gsf"],
                         ids=["parent-is-file", "unwritable-root", "read-only-dir"])
def test_bad_out_is_usage_error(gsf, tmp_path, out):
    afile = tmp_path / "afile"
    afile.write_text("x")
    ro = tmp_path / "ro"
    ro.mkdir()
    ro.chmod(0o500)
    if os.access(ro, os.W_OK):
        pytest.skip("running as a user that ignores permissions")
    try:
        code, result, _ = run("qc", "fix-chr", "--in", str(gsf), "--out", out.format(file=afile, ro=ro), "--quiet")
    finally:
        ro.chmod(0o700)
    assert (code, result["error"]["type"]) == (2, "UsageError"), result


def test_out_into_a_new_folder_still_works(gsf, tmp_path):
    result = ok("qc", "fix-chr", "--in", str(gsf), "--out", str(tmp_path / "new" / "o.gsf"), "--quiet")
    assert Path(result["outputs"]["out"]).is_file()


def test_unreadable_input_is_input_error(gsf, tmp_path):
    corrupt = tmp_path / "corrupt.gsf"
    corrupt.write_bytes(b"not a parquet file")
    folder = tmp_path / "folder.gsf"
    folder.mkdir()
    locked = tmp_path / "locked.gsf"
    locked.write_bytes(gsf.read_bytes())
    locked.chmod(0)
    cases = [corrupt, folder] + ([] if os.access(locked, os.R_OK) else [locked])
    try:
        for path in cases:
            code, result, _ = run("qc", "fix-chr", "--in", str(path), "--out", str(tmp_path / "o.gsf"), "--quiet")
            assert (code, result["error"]["type"]) == (3, "InputError"), (path, result)
    finally:
        locked.chmod(0o600)


def test_log_folder_is_checked_before_running(gsf, tmp_path):
    out = tmp_path / "o.gsf"
    code, result, _ = run("qc", "fix-chr", "--in", str(gsf), "--out", str(out),
                          "--log", str(tmp_path / "missing" / "x.log"))
    assert (code, result["error"]["type"]) == (2, "UsageError")
    assert not out.exists()
    code, result, _ = run("run", "qc-standard", "--in", str(RAW), "--out-dir", str(tmp_path / "r"),
                          "--log", str(tmp_path / "missing" / "x.log"))
    assert (code, result["error"]["type"]) == (2, "UsageError")


def test_log_equals_stderr_and_quiet_still_logs(gsf, tmp_path):
    log = tmp_path / "x.log"
    _, _, stderr = run("qc", "fix-chr", "--in", str(gsf), "--out", str(tmp_path / "o.gsf"), "--log", str(log))
    assert stderr and log.read_text(encoding="utf-8") == stderr
    quiet = tmp_path / "q.log"
    _, _, stderr = run("qc", "fix-chr", "--in", str(gsf), "--out", str(tmp_path / "o.gsf"), "--log", str(quiet),
                       "--quiet")
    assert stderr == ""
    assert len(quiet.read_text(encoding="utf-8").splitlines()) == len(log.read_text(encoding="utf-8").splitlines())


def test_log_is_written_when_the_op_fails(gsf, tmp_path):
    log = tmp_path / "x.log"
    code, result, stderr = run("ops", "filter-value", "--in", str(gsf), "--expr", "NO_SUCH_COLUMN > 1",
                               "--out", str(tmp_path / "o.gsf"), "--log", str(log))
    assert (code, result["error"]["type"]) == (3, "InputError")
    assert log.read_text(encoding="utf-8") == stderr and "filter" in stderr.lower()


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
    # Offline: a small GTF and no recombination track, so the report downloads no reference.
    regional = json.dumps({"gtf": str(REPO / "test/fixtures/data/demo_panel.gtf"), "show_recombination": False})
    out = ok("viz", "report", "--in", str(gsf), "--out", str(tmp_path / "r.html"),
             "--regional-plot-kwargs", regional, "--quiet")["outputs"]
    assert Path(out["report"]).read_text(encoding="utf-8").lstrip().lower().startswith("<!doctype html")
    record = json.loads(Path(out["report_json"]).read_text(encoding="utf-8"))
    assert record["verdict"] in ("pass", "warn", "fail") and record["checks"]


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


def test_history_reports_the_pipeline_file(gsf, tmp_path):
    fixed = tmp_path / "fixed.gsf"
    ok("qc", "fix-chr", "--in", str(gsf), "--out", str(fixed), "--quiet")
    steps = tmp_path / "steps.yaml"
    result = ok("io", "history", "--in", str(fixed), "--as-pipeline", str(steps), "--quiet")
    assert result["outputs"] == {"as_pipeline": str(steps)} and steps.is_file()


def test_history_with_nothing_to_replay_writes_nothing(tmp_path):
    import pandas as pd

    from gwaslab_agent.sumstats.sumstats import Sumstats

    s = Sumstats(pd.DataFrame({"SNPID": ["1:1_A_G"], "CHR": [1], "POS": [1], "EA": ["A"], "NEA": ["G"]}),
                 fmt="gwaslab", verbose=False)
    gsf = tmp_path / "bare.gsf"
    s.save(fmt="gsf", out=str(gsf), verbose=False)
    steps = tmp_path / "steps.yaml"
    code, result, _ = run("io", "history", "--in", str(gsf), "--as-pipeline", str(steps), "--quiet")
    assert (code, result["error"]["type"]) == (2, "UsageError")
    assert "nothing to replay" in result["error"]["message"]
    assert not steps.exists()


def test_failed_run_reports_pipeline_and_steps(tmp_path):
    pipeline = tmp_path / "fail.yaml"
    pipeline.write_text("pipeline: failing\nversion: 1\ninputs:\n  sumstats: {kind: sumstats, fmt: auto}\n"
                        "steps:\n  - op: qc.fix_chr\n  - op: ops.filter_value\n    expr: NO_SUCH_COLUMN > 1\n",
                        encoding="utf-8")
    code, result, _ = run("run", str(pipeline), "--in", str(RAW), "--out-dir", str(tmp_path / "o"), "--quiet")
    assert (code, result["status"], result["error"]["type"]) == (3, "error", "InputError")
    assert result["pipeline"] == "failing" and result["failed_step"] == 2
    assert [(s["index"], s["op"], s["status"]) for s in result["steps"]] == [
        (1, "qc.fix_chr", "ok"), (2, "ops.filter_value", "error")]
    assert result["steps"][1]["error"]["type"] == "InputError"


def test_run_step_returning_nan_is_strict_json(tmp_path):
    pipeline = tmp_path / "nan.yaml"
    pipeline.write_text("pipeline: nan\nversion: 1\nsteps:\n  - op: ops.h2_se_to_p\n    h2: 0.1\n    h2_se: 0\n",
                        encoding="utf-8")
    result = ok("run", str(pipeline), "--out-dir", str(tmp_path / "o"), "--quiet")
    assert result["steps"][0]["value"] is None


def test_out_dir_with_trailing_slash_gives_clean_paths(tmp_path):
    pipeline = tmp_path / "p.yaml"
    pipeline.write_text("pipeline: p\nversion: 1\ninputs:\n  sumstats: {kind: sumstats, fmt: auto}\nsteps:\n"
                        "  - op: io.save\n    fmt: ldsc\n    out: ${out_dir}/s\n", encoding="utf-8")
    out_dir = str(tmp_path / "run") + "/"
    steps = ok("run", str(pipeline), "--in", str(RAW), "--out-dir", out_dir, "--dry-run")["value"]["steps"]
    assert steps[0]["params"]["out"] == str(tmp_path / "run" / "s")
    result = ok("run", str(pipeline), "--in", str(RAW), "--out-dir", out_dir, "--quiet")
    assert result["outputs"]["step1.sumstats"] == str(tmp_path / "run" / "s.ldsc.tsv.gz")


def test_table_output_reports_its_row_count(gsf, tmp_path):
    import pandas as pd

    leads = tmp_path / "leads.tsv"
    result = ok("ops", "get-lead", "--in", str(gsf), "--sig-level", "1e-5", "--window-kb", "250",
                "--out", str(leads), "--quiet")
    assert result["summary"]["rows_out"] == len(pd.read_csv(leads, sep="\t"))
    assert result["summary"]["rows_in"] == 12  # the 12 variants of realistic_sumstats.tsv


def test_run_unknown_pipeline_is_usage_error(tmp_path):
    code, result, _ = run("run", "no-such-pipeline", "--in", str(RAW), "--out-dir", str(tmp_path))
    assert code == 2 and result["error"]["type"] == "UsageError"


def test_missing_external_tool_is_dependency_error():
    import subprocess

    from gwaslab_agent_cli.result import error_result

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


def test_every_op_help_renders():
    """argparse formats help with %, so a literal % in a description ("95% bound") must not crash --help."""
    from gwaslab_agent_cli.build_parser import build_op_parser

    manifest = json.loads((Path(__file__).resolve().parents[2] / "src/gwaslab_agent/data/ops_manifest.json").read_text())
    failures = {}
    for entry in manifest["ops"]:
        try:
            build_op_parser(entry).format_help()
        except Exception as e:  # noqa: BLE001 - collect every failing op
            failures[entry["id"]] = repr(e)
    assert not failures, failures
    assert any("%" in (p["description"] or "") for e in manifest["ops"] for p in e["params"])
