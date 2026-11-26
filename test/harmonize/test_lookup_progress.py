"""The reference lookup stages share a log across Python, CLI and pipelines."""

import json
import subprocess

import pandas as pd
import pytest

from gwaslab_agent import Sumstats
from gwaslab_agent.schema import status
from gwaslab_agent_cli.v5 import main


def _study(positions=(10,)):
    study = Sumstats(
        pd.DataFrame({"CHR": 1, "POS": positions, "EA": "T", "NEA": "A", "EAF": 0.2}),
        fmt="gwaslab", build="19", verbose=False,
    )
    study["STATUS"] = status.set(status.new(study.data.index), chr="valid", pos="valid",
                                 allele="snp", align="match", source="fasta")
    return study


def _ordered(log, *messages):
    offset = 0
    for message in messages:
        offset = log.index(message, offset) + len(message)


@pytest.fixture
def lookup(tmp_path):
    path = tmp_path / "lookup.tsv"
    path.write_text("CHR\tPOS\tREF\tALT\trsID\tAF\n1\t10\tA\tT\trs10\t0.2\n")
    return path


@pytest.mark.tool("bcftools", "bgzip", "tabix")
def test_vcf_extraction_and_cache(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr("gwaslab_agent.reference.download.get_default_directory", lambda: str(tmp_path))
    vcf = tmp_path / "reference.vcf.gz"
    source = (
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT frequency">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t10\trs10\tA\tT\t.\tPASS\tAF=0.2\n"
        "1\t20\trs20\tA\tT\t.\tPASS\tAF=0.3\n"
    )
    with vcf.open("wb") as destination:
        subprocess.run(["bgzip", "-c"], input=source.encode(), stdout=destination, check=True)
    subprocess.run(["tabix", "-p", "vcf", str(vcf)], check=True)

    study = _study()
    capsys.readouterr()
    study.assign_rsid(ref_path=vcf, threads=1)
    assert study.data["rsID"].tolist() == ["rs10"]
    _ordered(capsys.readouterr().out, f"[Extract reference] Reading {vcf}",
             "[Extract reference] Progress: 1/1 chromosomes",
             "[Match and fill] Starting", "Matching batch 1",
             "Batch 1 finished (filled this batch: 1")

    _study().assign_rsid(ref_path=vcf, threads=1)
    reused = capsys.readouterr().out
    _ordered(reused, "Reusing complete lookup cache", "[Match and fill] Starting")
    assert f"Reading {vcf}" not in reused

    extended = _study((10, 20)).assign_rsid(ref_path=vcf, threads=1)
    assert extended.data["rsID"].tolist() == ["rs10", "rs20"]
    _ordered(capsys.readouterr().out, "Extending lookup cache", "(new positions: 1, chromosomes: 1)",
             f"Reading {vcf}", "Updated lookup cache", "[Match and fill] Starting", "Matching batch 1",
             "Batch 1 finished (filled this batch: 1, unique variants filled so far: 1",
             "Matching batch 2", "Batch 2 finished (filled this batch: 1, unique variants filled so far: 2")

    study = _study().infer_strand(ref_path=vcf, threads=1)
    assert status.get(study.data["STATUS"], "strand").tolist() == ["forward"]
    _ordered(capsys.readouterr().out, f"Reading {vcf}", "Matching batch 1",
             "Batch 1 finished (filled this batch: 1", "Inferring strand")


def test_lookup_and_explicit_save(lookup, tmp_path, capsys):
    study = _study()
    capsys.readouterr()
    study.assign_rsid(lookup_path=lookup).assign_rsid(lookup_path=lookup)
    log = capsys.readouterr().out
    _ordered(log, f"Reusing lookup table {lookup}", "Matching batch 1",
             "unique variants filled so far: 1", "no eligible variants need an rsID")
    assert "[Save results]" not in log

    out = tmp_path / "nested" / "result"
    written = study.save(fmt="gsf", out=out)["sumstats"]
    assert written == out.with_suffix(".gsf") and written.is_file()
    _ordered(capsys.readouterr().out, f"[Save results] Writing {written}", f"[Save results] Saved {written}")

    table = study.save(fmt="gwaslab", out=tmp_path / "table")["sumstats"]
    assert table.is_file()
    _ordered(capsys.readouterr().out, f"[Save results] Publishing {table}", f"[Save results] Saved {table}")

    missing = _study((100,))
    missing.assign_rsid(lookup_path=lookup)
    assert missing.data["rsID"].isna().all()
    _ordered(capsys.readouterr().out, "Matching batch 1", "Batch 1 finished (filled this batch: 0",
             "No matching variants with annotations to fill")

    _study().assign_rsid(lookup_path=lookup, verbose=False).save(fmt="gsf", out=out, verbose=False)
    assert capsys.readouterr().out == ""


def test_failed_write(lookup, tmp_path, monkeypatch, capsys):
    def fail(*args, **kwargs):
        raise OSError("simulated failure")

    study = _study().assign_rsid(lookup_path=lookup, verbose=False)
    monkeypatch.setattr("gwaslab_agent.io.sumstats.gsf.write_parquet", fail)
    out = tmp_path / "result.gsf"
    with pytest.raises(OSError, match="simulated failure"):
        study.save(fmt="gsf", out=out)
    log = capsys.readouterr().out
    _ordered(log, f"[Save results] Writing {out}", "Failed io.save")
    assert "[Save results] Saved" not in log
    assert not out.exists()


@pytest.mark.parametrize("pipeline", [False, True], ids=["op", "pipeline"])
def test_cli_output(lookup, tmp_path, capsys, pipeline):
    input_path = tmp_path / "input.gsf"
    _study().save(fmt="gsf", out=input_path, verbose=False)
    capsys.readouterr()
    out = tmp_path / "nested" / "output.gsf"
    if pipeline:
        config = tmp_path / "test.yaml"
        config.write_text(
            "pipeline: test\ninputs:\n  study: {kind: sumstats, fmt: gsf}\nsteps:\n"
            f"  - op: harmonize.assign_rsid\n    lookup_path: {lookup}\n    out: {out}\n"
        )
        args = ["run", str(config), "--in", str(input_path), "--out-dir", str(tmp_path)]
    else:
        args = ["harmonize", "assign-rsid", "--in", str(input_path), "--lookup-path", str(lookup),
                "--out", str(out)]
    assert main(args) == 0
    stdout, stderr = capsys.readouterr()
    output_key = "step1.out" if pipeline else "out"
    assert json.loads(stdout)["outputs"][output_key] == str(out)
    assert out.is_file()
    _ordered(stderr, "[Extract reference]", "[Match and fill]", "[Save results] Writing", "[Save results] Saved")

    log = tmp_path / "quiet.log"
    assert main([*args, "--quiet", "--log", str(log)]) == 0
    stdout, stderr = capsys.readouterr()
    assert json.loads(stdout)["outputs"][output_key] == str(out)
    assert stderr == ""
    _ordered(log.read_text(), "[Extract reference]", "[Match and fill]", "[Save results] Saved")
