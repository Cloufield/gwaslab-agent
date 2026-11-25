"""The tutorial chapters (docs/tutorial/, code in examples/tutorial/) run in order."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path
from csv import DictReader
from xml.etree import ElementTree

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "examples" / "tutorial" / "render_all.py"
BBJ_SAMPLE = ROOT / "examples" / "0_sample_data"



def _render(tmp_path, *chapters):
    env = {**os.environ,
           "GWASLAB_DATA_DIR": os.environ.get("GWASLAB_TUTORIAL_DATA_DIR", str(tmp_path / "gwaslab-data")),
           "GWASLAB_TUTORIAL_WORK": str(tmp_path / "work"),
           "GWASLAB_DOCS_FIG_DIR": str(tmp_path / "fig"),
           "PYTHONPATH": os.pathsep.join([str(ROOT / "src"), os.environ.get("PYTHONPATH", "")]),
           # chapter 3 reads the VCF with bcftools, installed beside the interpreter in conda envs
           # chapter 7 compares SuSiE with susieR when Rscript is found; GWASLAB_TUTORIAL_R_BIN names its bin folder
           "PATH": os.pathsep.join(filter(None, [str(Path(sys.executable).parent),
                                                  os.environ.get("GWASLAB_TUTORIAL_R_BIN"),
                                                  os.environ.get("PATH")]))}
    timeout = 120 if chapters == ("ch09_mr",) else 900
    run = subprocess.run([sys.executable, str(SCRIPT), *chapters], env=env,
                         capture_output=True, text=True, timeout=timeout)
    assert run.returncode == 0, (chapters, run.stdout[-3000:], run.stderr[-3000:])
    return run


@pytest.mark.tool("bcftools", "tabix")
@pytest.mark.extra("matplotlib", "allel", "pysam")
@pytest.mark.network
@pytest.mark.manual_io
def test_tutorial_chapters_run(tmp_path):
    run = _render(tmp_path, "ch01_load", "ch02_qc", "ch03_harmonize", "ch04_genome", "ch05_loci",
                  "ch06_locus", "ch07_finemap", "ch08_h2")
    assert (tmp_path / "work" / "t2d_qc.gsf").exists()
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
    import gwaslab as gl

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
    assert egger["method"] == "MR Egger"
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
