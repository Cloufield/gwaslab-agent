"""QC report generation (``Sumstats.report`` and ``generate_qc_report``) on the small test/raw fixture.

The expected lead variants are read from the raw file: every variant has P < 5e-8 and no two
lie within 500 kb, so each one is a lead with its own regional plot.
"""

import contextlib
import io
import json
from pathlib import Path

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.sumstats.report import generate_qc_report

RAW = Path(__file__).resolve().parents[1] / "raw" / "realistic_sumstats.tsv"
LEADS = {"sig_level": 5e-8, "window_kb": 500, "anno": False}
# Offline: a small GTF and no recombination track, so no reference is downloaded. The full
# Ensembl GTF took a CI runner past its 8 GB on a clean machine.
GTF = Path(__file__).resolve().parents[1] / "fixtures" / "data" / "demo_panel.gtf"
REGIONAL = {"gtf": str(GTF), "show_recombination": False}


@pytest.fixture
def raw():
    return pd.read_csv(RAW, sep="\t")


@pytest.fixture
def sumstats():
    return gl.Sumstats(str(RAW), fmt="gwaslab", build="19", verbose=False)


def _expected_regional_plots(raw: pd.DataFrame) -> set:
    significant = raw[raw["P"] < 5e-8]
    return {f"regional_plot_chr{c}_{p}.png" for c, p in zip(significant["CHR"], significant["POS"])}


def test_report_html_writes_mqq_and_one_regional_plot_per_lead(tmp_path, sumstats, raw):
    out = sumstats.report(out=tmp_path / "r.html", get_lead_kwargs=LEADS,
                          report_title="Test QC Report (HTML)", verbose=False, regional_plot_kwargs=REGIONAL)
    report = Path(out["report"])
    assert report == tmp_path / "r.html" and report.exists()
    assert out["plots"] == tmp_path / "r_plots"
    plots = {p.name for p in out["plots"].iterdir()}
    assert plots == {"mqq_plot.png"} | _expected_regional_plots(raw)
    assert len(plots) == 13
    assert "regional_plot_errors" not in out
    html = report.read_text(encoding="utf-8")
    assert "Test QC Report (HTML)" in html
    assert "Basic QC" in html


def test_report_checks_json_and_html_formatting(tmp_path, sumstats, raw):
    """The fixture's P values are not those of BETA/SE for 11 of 12 variants (scipy: -log10 P of
    BETA/SE differs from -log10 P by more than 0.1% for all but one row); lambda GC from 12
    significant variants is shown but not judged."""
    out = sumstats.report(out=tmp_path / "r.html", get_lead_kwargs=LEADS, verbose=False, regional_plot_kwargs=REGIONAL)
    assert out["report_json"] == tmp_path / "r.json"
    record = json.loads(out["report_json"].read_text(encoding="utf-8"))
    assert record["verdict"] == "warn"
    assert (record["n_variants_before_qc"], record["n_variants"], record["n_leads"]) == (len(raw), len(raw), len(raw))
    assert record["min_p"] == pytest.approx(raw["P"].min())
    checks = {c["id"]: c for c in record["checks"]}
    assert checks["p_consistency"]["status"] == "warn"
    assert checks["p_consistency"]["value"] == pytest.approx(11 / 12)
    assert checks["lambda_gc"]["status"] == "info"
    assert record["steps"] == ["Basic QC"]
    assert record["files"]["report"] == str(out["report"])

    html = out["report"].read_text(encoding="utf-8")
    assert html.index('class="verdict verdict-warn"') < html.index('id="toc"') < html.index('id="checks"')
    assert "Low_frequency (0.01&lt;MAF&lt;=0.05)" in html  # was raw "<", which cut the label
    assert "QC and Harmonization" not in html  # the step record misses steps run inside report
    assert " percentage" not in html and "100.00%" in html
    assert "{'count'" not in html and "{'" not in html


def test_report_verbose_false_prints_nothing_and_keeps_logs(tmp_path, sumstats):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        generate_qc_report(sumstats, output_path=tmp_path / "q.html", get_lead_kwargs=LEADS, verbose=False, regional_plot_kwargs=REGIONAL)
    assert buf.getvalue() == ""
    ops = [step["op"] for step in sumstats.meta["gwaslab"]["steps"]]
    assert ops[:2] == ["qc.basic_check", "ops.get_lead"]
    assert "qc.basic_check" in sumstats.log.log_text
    assert "ops.get_lead" in sumstats.log.log_text


def test_report_step_verbose_given_in_kwargs_wins(tmp_path, sumstats):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        generate_qc_report(sumstats, output_path=tmp_path / "q.html", get_lead_kwargs=LEADS,
                           basic_check_kwargs={"verbose": True}, verbose=False, regional_plot_kwargs=REGIONAL)
    printed = buf.getvalue()
    assert "qc.basic_check" in printed
    assert "ops.get_lead" not in printed


def test_report_pdf_or_html_fallback(tmp_path, sumstats):
    out = sumstats.report(out=tmp_path / "r.pdf", get_lead_kwargs=LEADS, verbose=False, regional_plot_kwargs=REGIONAL)
    report = Path(out["report"])
    assert report.exists() and report.stat().st_size > 0
    assert report.suffix in (".pdf", ".html")


def test_report_custom_title(tmp_path, sumstats):
    out = sumstats.report(out=tmp_path / "t.html", report_title="Custom Test Report Title", verbose=False, regional_plot_kwargs=REGIONAL)
    assert "Custom Test Report Title" in Path(out["report"]).read_text(encoding="utf-8")


def test_report_method_chaining(tmp_path, sumstats, raw):
    out = sumstats.basic_check(verbose=False).report(out=tmp_path / "c.html", get_lead_kwargs=LEADS, verbose=False, regional_plot_kwargs=REGIONAL)
    assert Path(out["report"]).exists()
    assert {p.name for p in out["plots"].iterdir()} == {"mqq_plot.png"} | _expected_regional_plots(raw)


def test_report_with_no_lead_variants(tmp_path, sumstats):
    out = sumstats.report(out=tmp_path / "n.html", get_lead_kwargs={**LEADS, "sig_level": 1e-20}, verbose=False, regional_plot_kwargs=REGIONAL)
    assert Path(out["report"]).exists()
    assert {p.name for p in out["plots"].iterdir()} == {"mqq_plot.png"}


def test_report_with_output(tmp_path, sumstats, raw):
    stem = tmp_path / "out_sumstats"
    out = sumstats.report(out=tmp_path / "o.html", get_lead_kwargs=LEADS,
                          output_kwargs={"out": stem, "gzip": True}, verbose=False, regional_plot_kwargs=REGIONAL)
    written = Path(f"{stem}.gwaslab.tsv.gz")
    assert out["sumstats"] == written and written.exists()
    back = pd.read_csv(written, sep="\t")
    assert sorted(zip(back["CHR"], back["POS"])) == sorted(zip(raw["CHR"], raw["POS"]))
    assert str(written) in Path(out["report"]).read_text(encoding="utf-8")


def test_report_with_harmonization(tmp_path, sumstats):
    out = sumstats.report(out=tmp_path / "h.html", get_lead_kwargs=LEADS,
                          harmonize_kwargs={"basic_check": False}, verbose=False, regional_plot_kwargs=REGIONAL)
    assert "Harmonization" in Path(out["report"]).read_text(encoding="utf-8")


def test_report_with_regional_ld_from_vcf(tmp_path, sumstats):
    from gwaslab_agent.reference.download import get_default_directory

    vcf = Path(get_default_directory()) / "EAS.ALL.split_norm_af.1kgp3v5.hg19.vcf.gz"
    if not vcf.exists():
        pytest.skip(f"VCF file not found: {vcf}")
    out = sumstats.report(out=tmp_path / "v.html", get_lead_kwargs=LEADS,
                          regional_plot_kwargs={**REGIONAL, "ld_vcf": str(vcf), "build": "19"}, verbose=False)
    assert Path(out["report"]).exists()
