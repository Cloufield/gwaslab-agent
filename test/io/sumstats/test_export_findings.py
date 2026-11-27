"""Regressions for the L1 export review (io.save / io.write_sumstats).

Each expected value is stated from the format definition, not from a previous run.
"""
import contextlib
import copy
import gzip
import io as _io

import numpy as np
import pandas as pd
import pytest
import yaml

import gwaslab_agent as gl
from gwaslab_agent.sumstats.sumstats import Sumstats


def _sumstats(**changes):
    data = pd.DataFrame({
        "SNPID": ["1:100:G:A", "1:200:C:T", "2:300:GCC:AT"], "CHR": [1, 1, 2], "POS": [100, 200, 300],
        "EA": ["A", "T", "AT"], "NEA": ["G", "C", "GCC"], "EAF": [0.2, 0.5, 0.95],
        "BETA": [0.1, -0.05, 0.3], "SE": [0.02, 0.01, 0.1], "P": [1e-3, 5.7e-7, 0.01], "N": [1000, 2000, 1500],
    })
    return Sumstats(data.assign(**changes), build="19", verbose=False)


def _lines(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        return [line.rstrip("\n") for line in stream]


def test_save_verbose_false_prints_nothing(tmp_path):
    s = _sumstats()
    quiet = _io.StringIO()
    with contextlib.redirect_stdout(quiet):
        s.save(out=str(tmp_path / "q"), fmt="gwaslab", verbose=False)
    assert quiet.getvalue() == ""
    loud = _io.StringIO()
    with contextlib.redirect_stdout(loud):
        s.save(out=str(tmp_path / "l"), fmt="gwaslab", verbose=True)
    assert "-Converting the output sumstats in" in loud.getvalue()


def test_unrecovered_zero_p_keeps_its_value_when_others_are_recovered(tmp_path):
    # Row 1: P=0 and no MLOG10P -> stays 0; row 2: P=0, MLOG10P=10 -> 10^-10; row 3 unchanged.
    s = _sumstats(P=[0.0, 0.0, 1e-5], MLOG10P=[np.nan, 10.0, 5.0])
    path = s.save(out=str(tmp_path / "p"), fmt="gwaslab", gzip=False, verbose=False)["sumstats"]
    table = pd.read_csv(path, sep="\t", dtype=str)
    assert table["P"].tolist() == ["0.0000e+00", "1.0000e-10", "1.0000e-05"]


def test_ssf_meta_leaves_object_meta_and_reports_statistics(tmp_path):
    s = _sumstats()
    before = copy.deepcopy(s.meta)
    files = s.save(out=str(tmp_path / "ssf"), fmt="ssf", ssf_meta=True, verbose=False,
                   extract=["1:100:G:A", "1:200:C:T"], id_use="SNPID")
    # save() only adds its step to the history; the study fields stay as they were
    assert {k: v for k, v in s.meta.items() if k != "gwaslab"} == {k: v for k, v in before.items() if k != "gwaslab"}
    assert {k: s.meta["gwaslab"][k] for k in before["gwaslab"]} == before["gwaslab"]
    meta = yaml.safe_load(files["meta"].read_text())
    assert meta["gwaslab"]["variants"]["variant_number"] == 2
    # MAF = min(EAF, 1 - EAF) over the exported rows: min(0.2, 0.5) = 0.2; N of those rows: 1000, 2000.
    assert meta["minor_allele_freq_lower_limit"] == pytest.approx(0.2)
    assert meta["samples"]["sample_size"] == 2000
    assert meta["gwaslab"]["samples"]["sample_size_min"] == 1000
    assert meta["gwaslab"]["samples"]["sample_size_median"] == 1500


def test_ssf_meta_uses_minor_allele_frequency(tmp_path):
    files = _sumstats().save(out=str(tmp_path / "ssf"), fmt="ssf", ssf_meta=True, verbose=False)
    meta = yaml.safe_load(files["meta"].read_text())
    assert meta["minor_allele_freq_lower_limit"] == pytest.approx(0.05)  # EAF 0.95 -> MAF 0.05


def test_gwas_vcf_writes_missing_as_dot_and_reads_af_back(tmp_path):
    s = _sumstats(EAF=[0.2, np.nan, 0.95], BETA=[0.1, np.nan, 0.3])
    path = s.save(out=str(tmp_path / "v"), fmt="vcf", verbose=False)["sumstats"]
    records = [line.split("\t") for line in _lines(path) if not line.startswith("#")]
    assert all("nan" not in field for record in records for field in record)
    second = dict(zip(records[1][8].split(":"), records[1][9].split(":")))
    assert records[1][7] == "."
    assert second["ES"] == "." and second["AF"] == "."
    assert records[0][7] == "AF=0.2"
    back = gl.io.read_sumstats(path).data
    assert back["EAF"].tolist()[0] == pytest.approx(0.2)
    assert pd.isna(back["EAF"].iloc[1]) and pd.isna(back["BETA"].iloc[1])


@pytest.mark.parametrize(("fmt", "expected"), [
    # GCC>AT at POS 300 (1-based) replaces bases 300-302: 0-based half-open [299, 302).
    ("bed", ["2", "299", "302", "GCC/AT", "+", "2:300:GCC:AT"]),
    ("vep", ["2", "300", "302", "GCC/AT", "+", "2:300:GCC:AT"]),
    ("annovar", ["2", "300", "302", "GCC", "AT", "2:300:GCC:AT"]),
])
def test_bed_like_complex_variant_spans_nea(tmp_path, fmt, expected):
    path = _sumstats().save(out=str(tmp_path / "b"), fmt=fmt, verbose=False)["sumstats"]
    assert _lines(path)[2].split("\t") == expected


def test_vep_mnp_spans_both_bases(tmp_path):
    s = _sumstats(EA=["TA", "T", "AT"], NEA=["GC", "C", "GCC"])
    path = s.save(out=str(tmp_path / "m"), fmt="vep", verbose=False)["sumstats"]
    assert _lines(path)[0].split("\t")[:4] == ["1", "100", "101", "GC/TA"]


@pytest.mark.parametrize("fmt", ["gwaslab", "ssf", "plink"])
def test_at_sign_writes_one_file_per_chromosome(tmp_path, fmt):
    files = _sumstats().save(out=str(tmp_path / "chr@"), fmt=fmt, verbose=False)
    assert "@" in files["sumstats"].name
    counts = {}
    for chromosome in ("1", "2"):
        path = files[f"sumstats:{chromosome}"]
        assert path.name.startswith(f"chr{chromosome}.{fmt}.")
        back = gl.load(str(path), fmt=fmt, verbose=False).data
        counts[chromosome] = (len(back), set(back["CHR"].astype(int)))
    assert counts == {"1": (2, {1}), "2": (1, {2})}
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".")]  # no staging directories left


def test_at_sign_in_parent_directory_is_not_a_split(tmp_path):
    folder = tmp_path / "user@host"
    path = _sumstats().save(out=str(folder / "study"), fmt="gwaslab", verbose=False)["sumstats"]
    assert path.parent == folder
    assert len(pd.read_csv(path, sep="\t")) == 3


def test_plink2_export_header_and_alleles(tmp_path):
    path = _sumstats().save(out=str(tmp_path / "p2"), fmt="plink2", verbose=False)["sumstats"]
    header = _lines(path)[0].split("\t")
    assert header[:5] == ["#CHROM", "POS", "ID", "A1", "OMITTED"]
    back = gl.load(str(path), fmt="plink2", verbose=False).data
    assert back["EA"].astype(str).tolist() == ["A", "T", "AT"]
    assert back["NEA"].astype(str).tolist() == ["G", "C", "GCC"]


def test_gsf_save_writes_no_log_sidecar(tmp_path):
    files = _sumstats().save(out=str(tmp_path / "s"), fmt="gsf", write_log=True, verbose=False)
    assert set(files) == {"sumstats"}
    assert [p.name for p in tmp_path.iterdir()] == [files["sumstats"].name]


def test_ssf_writes_non_rs_identifiers_as_na(tmp_path, capsys):
    frame = pd.DataFrame({"rsID": ["rs1", "TMP_ESP_1_100_100"], "CHR": [1, 1], "POS": [100, 200],
                          "EA": ["A", "C"], "NEA": ["G", "T"], "BETA": [0.1, 0.2], "SE": [0.01, 0.02],
                          "P": [1e-5, 0.1], "EAF": [0.2, 0.3], "N": [1000, 1000]})
    s = gl.Sumstats(frame, fmt="gwaslab", build="19", verbose=False)
    path = s.save(fmt="ssf", out=str(tmp_path / "t"), verbose=False)["sumstats"]
    with gzip.open(path, "rt") as handle:
        table = pd.read_csv(handle, sep="\t", dtype=str, keep_default_na=False)
    assert table["rsid"].tolist() == ["rs1", "#NA"]
    assert "1 rsIDs are not rs<number>" in capsys.readouterr().out
