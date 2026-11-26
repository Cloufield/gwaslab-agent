"""Offline contracts for the cross-publisher source audit."""

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

import gwaslab_agent as gl

SCRIPT = Path(__file__).resolve().parents[2] / "examples" / "workflows" / "end_to_end.py"
GIANT = "GIANT_HEIGHT_Wood_et_al_2014_publicrelease_HapMapCeuFreq.txt.gz"
PAN = "continuous-21001-both_sexes-irnt.chr16.tsv"


@pytest.fixture
def run(tmp_path):
    (tmp_path / "sitecustomize.py").write_text(
        "import socket\n"
        "def offline(*args, **kwargs):\n"
        "    raise RuntimeError('unexpected network access')\n"
        "socket.socket.connect = offline\n",
        encoding="utf-8",
    )
    env = {**os.environ, "GWASLAB_AGENT_DATA_DIR": str(tmp_path / "gwaslab"),
           "PYTHONPATH": os.pathsep.join([str(tmp_path), str(SCRIPT.parents[2] / "src"),
                                         os.environ.get("PYTHONPATH", "")])}

    def invoke(*sources, code=0):
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "--out-dir", str(tmp_path), "--section", "sources", "--sources", *sources],
            env=env, text=True, capture_output=True, timeout=60, check=False,
        )
        assert result.returncode == code, result.stdout + result.stderr
        return json.loads((tmp_path / "sources" / "run.json").read_text())

    return invoke


def input_file(tmp_path, source, filename):
    path = tmp_path / "sources" / "inputs" / source / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def test_cached_pan_uses_eur_and_replays(tmp_path, run):
    path = input_file(tmp_path, "pan-ukb-bmi", PAN)
    path.write_text(
        "chr\tpos\tref\talt\taf_meta\taf_EUR\tbeta_meta\tbeta_EUR\tse_EUR\t"
        "neglog10_pval_EUR\tlow_confidence_EUR\n"
        "16\t53750013\tG\tT\t0.67\t0.09\t0.1\t-0.22\t0.05\t4.9\tfalse\n"
        "16\t53750014\tA\tC\t0.15\tNA\t0.8\t0.55\t0.1\t7.8\ttrue\n"
        "16\t53750015\tG\tA\t0.67\tNA\t0.1\tNA\tNA\tNA\tNA\n",
        encoding="utf-8",
    )
    first = run("pan-ukb-bmi")["sources"][0]
    assert (first["load_mode"], first["before_qc"], first["after_qc"]) == ("explicit", 3, 2)
    assert first["missing_eaf"] == 1
    assert first["quality_after_qc"] == {"false": 1, "true": 1}
    data = gl.load(tmp_path / "sources" / first["gsf"], verbose=False).data
    assert data[["EA", "NEA"]].iloc[0].tolist() == ["T", "G"]
    assert data[["EAF", "BETA", "SE", "MLOG10P"]].iloc[0].tolist() == pytest.approx([0.09, -0.22, 0.05, 4.9])
    assert "P" not in data
    report = tmp_path / "sources" / "compatibility.tsv"
    original = report.read_bytes()
    second = run("pan-ukb-bmi")["sources"][0]
    assert first["checksum"] == second["checksum"]
    assert original == report.read_bytes()
    path.write_text(path.read_text().replace("53750015", "53749999"), encoding="utf-8")
    failed = run("pan-ukb-bmi", code=5)["sources"][0]
    assert "outside 16:53750000-53850000" in failed["error"]


@pytest.mark.extra("pysam")
def test_gwas_vcf_uses_alt_format_and_preserves_published_sample_size(tmp_path, run):
    import pysam

    path = input_file(tmp_path, "opengwas-bmi", "ieu-a-2.vcf.gz")
    raw = tmp_path / "fixture.vcf"
    raw.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=1,length=249250621,assembly=HG19/GRCh37>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency in reference">\n'
        + "".join(f'##FORMAT=<ID={name},Number=A,Type=Float,Description="{name}">\n'
                  for name in ("ES", "SE", "LP", "AF", "SS"))
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tieu-a-2\n"
          "1\t721289\trs12565285\tG\tT\t.\tPASS\tAF=0.40\tES:SE:LP:SS\t0.12:0.02:5:99432\n"
          "1\t721290\trs12565286\tG\tC\t.\tPASS\tAF=0.02\tES:SE:LP:AF:SS\t-0.0067:0.0145:0.193006:0.9322:68458.9\n"
          "1\t721291\trs12565287\tC\tT\t.\tPASS\tAF=0.30\tES:SE:LP:SS\t0.33:0.05:2:82760\n",
        encoding="utf-8",
    )
    pysam.tabix_compress(str(raw), str(path))
    pysam.tabix_index(str(path), preset="vcf")
    first = run("opengwas-bmi")["sources"][0]
    assert (first["load_mode"], first["formatbook"], first["after_qc"]) == ("formatbook", "vcf", 3)
    assert first["missing_eaf"] == 2
    data = gl.load(tmp_path / "sources" / first["gsf"], verbose=False).data
    assert data["N"].tolist() == [99432, 68458.9, 82760]
    row = data.iloc[1]
    assert (row["EA"], row["NEA"]) == ("C", "G")
    assert [row[name] for name in ("BETA", "SE", "MLOG10P", "EAF", "N")] == pytest.approx(
        [-0.0067, 0.0145, 0.193006, 0.9322, 68458.9]
    )
    path.with_name(path.name + ".tbi").write_bytes(b"broken index")
    failed = run("opengwas-bmi", code=5)["sources"][0]
    assert "index" in failed["error"]


def test_missing_and_broken_inputs_keep_other_source_results(tmp_path, run):
    giant = input_file(tmp_path, "giant-height", GIANT)
    with gzip.open(giant, "wt") as stream:
        stream.write("MarkerName\tAllele1\tAllele2\tFreq.Allele1.HapMapCEU\tb\tSE\tp\tN\n"
                     "rs4747841\tA\tG\t0.551\t-0.0011\t0.0029\t0.70\t253213\n")
    koges = input_file(tmp_path, "koges-bmi", "KoGES_BMI.tsv.gz")
    compressed = gzip.compress(
        b"chrom\tpos\tref\talt\tpval\tbeta\tsebeta\taf\tac\n1\t714646\tA\tT\t0.5\t0.01\t0.02\t0.03\t3730.8\n"
    )
    koges.write_bytes(compressed[:-8])
    report = run("koges-bmi", "pan-ukb-bmi", "giant-height", code=5)
    assert report["status"] == "partial_failure"
    broken, missing, success = report["sources"]
    assert broken["status"] == missing["status"] == "error"
    assert "end-of-stream" in broken["error"]
    assert "Missing cached input" in missing["error"]
    assert success["status"] == "ok" and success["build"] == "unknown"
    data = gl.load(tmp_path / "sources" / success["gsf"], verbose=False).data
    assert data["rsID"].tolist() == ["rs4747841"]
    assert data["N"].tolist() == [253213]
    assert data["Freq.Allele1.HapMapCEU"].tolist() == [0.551]
    assert not {"EAF", "CHR", "POS"} & set(data)
