"""The tutorial chapters (docs/tutorial/, code in examples/tutorial/) run in order."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from csv import DictReader
from xml.etree import ElementTree

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "examples" / "tutorial" / "render_all.py"
BBJ_SAMPLE = ROOT / "examples" / "0_sample_data"
PAGES = ROOT / "docs" / "tutorial"
TUTORIAL_DATA = os.environ.get("GWASLAB_AGENT_TUTORIAL_DATA_DIR")
# Chapters 5-6 download the GRCh37 GTF and recombination maps unless the data folder has them.
DOWNLOADS_CACHED = bool(TUTORIAL_DATA) and all(
    (Path(TUTORIAL_DATA) / name).exists() for name in ("Homo_sapiens.GRCh37.87.chr.gtf.gz", "recombination/hg19"))
needs_downloads = (lambda test: test) if DOWNLOADS_CACHED else pytest.mark.network


def _normalize(line):
    """A log or table line without timestamp, timing, set order or column padding."""
    line = re.sub(r"^\d{4}/\d\d/\d\d \d\d:\d\d:\d\d", "", line)
    line = re.sub(r" in [0-9.]+s", "", line)
    line = re.sub(r"\{([^{}]*)\}", lambda m: "{" + ", ".join(sorted(m.group(1).split(", "))) + "}", line)
    return " ".join(line.split())


def _page_block(page, marker):
    """The text code block of a tutorial page that contains ``marker``."""
    text = (PAGES / page).read_text(encoding="utf-8")
    blocks = re.findall(r"```text\n(.*?)```", text, flags=re.S)
    found = [b for b in blocks if marker in b]
    assert len(found) == 1, (page, marker)
    return [line for line in found[0].splitlines() if line.strip()]


def _assert_page_shows_output(page, marker, output):
    """Every line of the page block appears in the captured output."""
    produced = {_normalize(line) for line in output.splitlines()}
    missing = [line for line in _page_block(page, marker) if _normalize(line) not in produced]
    assert not missing, (page, missing)



def _render(tmp_path, *chapters):
    env = {**os.environ,
           "GWASLAB_AGENT_DATA_DIR": os.environ.get("GWASLAB_AGENT_TUTORIAL_DATA_DIR", str(tmp_path / "gwaslab-data")),
           "GWASLAB_AGENT_TUTORIAL_WORK": str(tmp_path / "work"),
           "GWASLAB_AGENT_DOCS_FIG_DIR": str(tmp_path / "fig"),
           "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")]),
           # chapter 3 reads the VCF with bcftools, installed beside the interpreter in conda envs
           # chapter 7 compares SuSiE with susieR when Rscript is found; GWASLAB_AGENT_TUTORIAL_R_BIN names its bin folder
           "PATH": os.pathsep.join(filter(None, [str(Path(sys.executable).parent),
                                                  os.environ.get("GWASLAB_AGENT_TUTORIAL_R_BIN"),
                                                  os.environ.get("PATH")]))}
    timeout = 120 if chapters == ("ch09_mr",) else 900
    run = subprocess.run([sys.executable, str(SCRIPT), *chapters], env=env,
                         capture_output=True, text=True, timeout=timeout)
    assert run.returncode == 0, (chapters, run.stdout[-3000:], run.stderr[-3000:])
    return run


def test_tutorial_messy_file_matches_page(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    shutil.copy(ROOT / "test" / "raw" / "dirty_sumstats.tsv", tmp_path / "messy.tsv")
    import ch02_qc

    flagged, remaining = ch02_qc.messy()
    output = capsys.readouterr().out + "\n" + flagged.to_string()
    _assert_page_shows_output("02-qc.md", "invalid chromosome notations", output)
    _assert_page_shows_output("02-qc.md", "0x1000011011100000", output)
    assert int(flagged["Count"].sum()) == 33
    assert remaining == 16
    assert "16 rows remain." in (PAGES / "02-qc.md").read_text(encoding="utf-8")


def _assert_chapters_1_2(output):
    _assert_page_shows_output("01-load.md", "Top 3 inferred", output)
    _assert_page_shows_output("02-qc.md", "0x1100011111100000", output)
    _assert_page_shows_output("02-qc.md", "1.33320", output)
    _assert_page_shows_output("02-qc.md", "1,059,330", output)
    _assert_page_shows_output("02-qc.md", "invalid chromosome notations", output)
    _assert_page_shows_output("02-qc.md", "0x1000011011100000", output)
    assert "messy rows 19" in output


@pytest.mark.slow
@pytest.mark.extra("matplotlib")
def test_tutorial_chapters_1_2_match_pages(tmp_path):
    """Offline, bundled data only: about 25 s."""
    run = _render(tmp_path, "ch01_load", "ch02_qc")
    _assert_chapters_1_2(run.stdout)


@pytest.mark.tool("bcftools", "tabix")
@pytest.mark.extra("matplotlib", "allel", "pysam")
@needs_downloads
@pytest.mark.manual_io
def test_tutorial_chapters_run(tmp_path):
    run = _render(tmp_path, "ch01_load", "ch02_qc", "ch03_harmonize", "ch04_genome", "ch05_loci",
                  "ch06_locus", "ch07_finemap", "ch08_h2")
    assert (tmp_path / "work" / "t2d_qc.gsf").exists()
    _assert_chapters_1_2(run.stdout)
    _assert_page_shows_output("03-harmonize.md", "num_hg19", run.stdout)
    _assert_page_shows_output("03-harmonize.md", "Filled 7260 rsIDs", run.stdout)
    _assert_page_shows_output("08-heritability.md", "h2_liab_se", run.stdout)
    _assert_page_shows_output("08-heritability.md", "h2_obs", run.stdout)
    for name in ("qq_by_maf.png", "daf.png", "mqq.png", "mqq_tuned.png", "snp_density.png",
                 "mqq_anno.png", "phenogram.png", "sankey_loci.png", "region_ld.png", "ld_block.png",
                 "trumpet.png", "power_by_cases.png"):
        assert (tmp_path / "fig" / name).exists(), name
    if "SuSiE skipped" not in run.stdout:
        for name in ("susie_diagnostic.png", "finemap_panels.png"):
            assert (tmp_path / "fig" / name).exists(), name
    if "susieR comparison skipped" not in run.stdout and "SuSiE skipped" not in run.stdout:
        assert "same credible sets: True" in run.stdout


@pytest.mark.extra("matplotlib", "allel", "pysam")
@pytest.mark.manual_io
def test_tutorial_chapter_10_exports_vector_figure_and_replays(tmp_path):
    import gwaslab_agent as gl

    work = tmp_path / "work"
    work.mkdir()
    data = ROOT / "test" / "ref" / "bbj_t2d_hm3_chr7_variants.txt.gz"
    study = gl.load(data, fmt="gwaslab", build="19", chrom_pat="^7$", verbose=False)
    study.basic_check(remove=True, remove_dup=True, verbose=False)
    study.save(fmt="gsf", out=work / "t2d_hm.gsf", verbose=False)
    study.run_abf_finemapping(variant_ids=["7:127253550_C_T"], window_kb=500,
                              out=work / "abf_pax4.tsv", verbose=False)
    _render(tmp_path, "ch10_export")
    assert (tmp_path / "fig" / "pax4_figure.png").is_file()
    assert (tmp_path / "work" / "pax4.gsf").is_file()
    assert (tmp_path / "work" / "t2d_qc.ssf.tsv.gz").is_file()
    assert (tmp_path / "work" / "replay" / "run.json").is_file()
    svg = ElementTree.parse(tmp_path / "fig" / "pax4_figure.svg").getroot()
    ns = {"svg": "http://www.w3.org/2000/svg"}
    assert svg.tag == f"{{{ns['svg']}}}svg"
    assert svg.findall(".//svg:path", ns)
    assert not svg.findall(".//svg:image", ns)
    assert any("BBJ type 2 diabetes" in "".join(label.itertext()) for label in svg.findall(".//svg:text", ns))


@pytest.mark.slow
@pytest.mark.manual_io
@pytest.mark.extra("matplotlib")
@pytest.mark.skipif(not all((BBJ_SAMPLE / name).exists() for name in ("bbj_bmi.txt.gz", "bbj_height.txt.gz")),
                    reason="Chapter 9 needs the BBJ BMI and height example downloads")
def test_tutorial_chapter_9_compares_bbj_studies(tmp_path):
    _render(tmp_path, "ch09_multi")
    for name in ("miami", "stacked", "effects", "forest"):
        assert (tmp_path / "fig" / f"bmi_height_{name}.png").is_file()
    assert (tmp_path / "work" / "bmi_height_leads.tsv").is_file()
    with (tmp_path / "work" / "bmi_height_rg.tsv").open() as table:
        result, = DictReader(table, delimiter="\t")
    assert (result["p1"], result["p2"]) == ("BMI", "Height")
    assert float(result["rg"]) == pytest.approx(-0.0438, abs=0.001)
    assert float(result["se"]) == pytest.approx(0.0202, abs=0.001)


@pytest.mark.extra("matplotlib")
def test_tutorial_chapter_9_mr_renders_sensitivity_plots(tmp_path):
    _render(tmp_path, "ch09_mr")
    for name in ("mr_scatter_funnel.png", "mr_single_snp.png", "mr_leave_one_out.png"):
        assert (tmp_path / "fig" / name).stat().st_size > 0
    results = tmp_path / "work" / "two_sample_mr"
    mr_path, = results.glob("*.mr")
    with mr_path.open() as table:
        ivw, egger = DictReader(table)
    assert ivw["method"] == "Inverse variance weighted"
    assert float(ivw["b"]) == pytest.approx(0.3182, abs=0.00005)
    assert float(ivw["se"]) == pytest.approx(0.0429, abs=0.00005)
    assert egger["method"] == "MR Egger"
    # the page: 0.2952 (SE 0.1437, P = 0.109)
    assert float(egger["b"]) == pytest.approx(0.2952, abs=0.00005)
    assert float(egger["se"]) == pytest.approx(0.1437, abs=0.00005)
    assert float(egger["pval"]) == pytest.approx(0.109, abs=0.0005)
    assert ivw["nsnp"] == egger["nsnp"] == "6"
    checklist_path, = results.glob("*.strobe_mr.tsv")
    with checklist_path.open() as table:
        checklist = {row["item_id"]: row for row in DictReader(table, delimiter="\t")}
    assert "Prepared 6 SNPs" in checklist["4c"]["evidence"]
    assert checklist["10d.ii"]["status"] == "needs_input"
    instruments_path, = results.glob("*.strobe_mr_instruments.tsv")
    with instruments_path.open() as table:
        instruments = list(DictReader(table, delimiter="\t"))
    assert [row["SNPID"] for row in instruments] == [f"iv{i}" for i in range(1, 7)]
