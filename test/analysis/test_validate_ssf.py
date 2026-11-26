"""GWAS-SSF validation for plain and compressed summary statistics."""

import gzip
import os
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from gwaslab_agent.analysis import validate_ssf as export_validation
from gwaslab_agent.common.log import Log
from gwaslab_agent.common.process import ProcessResult
from gwaslab_agent.extension.gwas_sumstats_tools.validate_ssf import validate_ssf_file

@pytest.mark.docs_case("gwaslab_agent.extension.gwas_sumstats_tools.validate_ssf", "qc-stat-ssf")
def test_ssf_rejects_out_of_range_p_values_and_frequencies(tmp_path, docs_case):
    """The built-in GWAS-SSF file validator rejects out-of-range P and EAF."""
    columns = ["p_value", "effect_allele_frequency"]
    scenarios = [
        ("Valid file", ["qc-stat-ssf"], dict(zip(columns, (.1, .2))), {"Valid": True, "Invalid fields": []}),
        ("Out-of-range P", ["qc-stat-ssf"], dict(zip(columns, (1.5, .2))),
         {"Valid": False, "Invalid fields": ["p_value"]}),
        ("Out-of-range EAF", ["qc-stat-ssf"], dict(zip(columns, (.1, -.1))),
         {"Valid": False, "Invalid fields": ["effect_allele_frequency"]}),
    ]
    docs_case.describe_workflow({"Built-in validator": "GWAS-SSF", "Synthetic control rows": "One per autosome",
                                 "Minimum rows for this test": 22}, scenarios)
    table = pd.DataFrame({
        "chromosome": range(1, 23), "base_pair_location": 100, "effect_allele": "A", "other_allele": "G",
        "beta": .1, "standard_error": .02, "effect_allele_frequency": .2, "p_value": .1,
    })
    path = tmp_path / "example.tsv"
    observed = {}
    for label, _, change, _ in scenarios:
        data = table.copy()
        data.loc[0, columns] = [change[col] for col in columns]
        data.to_csv(path, sep="\t", index=False)
        valid, _, errors = validate_ssf_file(path, minimum_rows=22, sample_size=22)
        observed[label] = {"Valid": valid, "Invalid fields": [col for col in columns
                           if any(col in error for error in errors or [])]}
    docs_case.verify(observed)


_HEADER = "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value".split()
_ROW = "1 100 A G 0.1 0.02 0.2 0.1".split()


def _make_ssf(tmp_path, *, headers=None, values=None, extra=(), chromosomes=range(1, 23), suffix=".tsv"):
    header = _HEADER.copy()
    row = _ROW.copy()
    for index, value in (headers or {}).items():
        header[index] = value
    for index, value in (values or {}).items():
        row[index] = value
    for name, value in extra:
        header.append(name)
        row.append(value)
    path = tmp_path / f"validate{suffix}"
    lines = ["\t".join(header)]
    lines.extend("\t".join([str(chromosome), *row[1:]]) for chromosome in chromosomes)
    open_file = gzip.open if suffix.endswith(".gz") else open
    with open_file(path, "wt", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")
    return path


@pytest.mark.parametrize(("effect", "value", "suffix"), [
    pytest.param("beta", "0.1", ".tsv.gz", id="gzip"),
    pytest.param("odds_ratio", "1.25", ".tsv", id="odds-ratio"),
])
def test_validate_ssf_valid_files(tmp_path, effect, value, suffix):
    path = _make_ssf(tmp_path, headers={4: effect}, values={4: value}, suffix=suffix)
    assert validate_ssf_file(path, minimum_rows=22, sample_size=3, chunksize=5) == (
        True, "22 rows validated", None,
    )


@pytest.mark.parametrize(("minimum_rows", "expected"), [
    pytest.param(22, (True, "22 rows validated", None), id="at-minimum"),
    pytest.param(23, (False, "The file has fewer than the minimum rows required: 22 < 23",
                     ["The file has fewer than the minimum rows required: 22 < 23"]), id="below-minimum"),
])
def test_validate_ssf_minimum_rows(tmp_path, minimum_rows, expected):
    assert validate_ssf_file(_make_ssf(tmp_path), minimum_rows=minimum_rows) == expected


@pytest.mark.parametrize(("chromosomes", "valid", "message"), [
    pytest.param(range(1, 22), False, "Chromosome column missing autosomes: [22]", id="missing-autosome"),
    pytest.param([23] * 22, True, "22 rows validated", id="x-only"),
])
def test_validate_ssf_chromosome_coverage(tmp_path, chromosomes, valid, message):
    path = _make_ssf(tmp_path, chromosomes=chromosomes)
    assert validate_ssf_file(path, minimum_rows=len(chromosomes)) == (
        valid, message, None if valid else [message],
    )


@pytest.mark.parametrize(("header", "diagnostic"), [
    pytest.param([_HEADER[1], _HEADER[0], *_HEADER[2:]],
                 "Invalid column order: expected " + ", ".join(_HEADER), id="wrong-order"),
    pytest.param(_HEADER[:-1], "Missing required columns: expected at least eight columns", id="missing"),
])
def test_validate_ssf_rejects_invalid_header(tmp_path, header, diagnostic):
    path = tmp_path / "header.tsv"
    path.write_text("\t".join(header) + "\n", encoding="utf-8")
    assert validate_ssf_file(path, minimum_rows=0) == (False, diagnostic, [f"Line 1: {diagnostic}"])


@pytest.mark.parametrize(("fields", "diagnostic"), [
    pytest.param({"chromosomes": [26, *range(2, 23)]}, "chromosome", id="chromosome"),
    pytest.param({"values": {2: "X"}}, "effect_allele", id="allele"),
    pytest.param({"headers": {4: "odds_ratio"}, "values": {4: "-0.5"}}, "odds_ratio", id="odds-ratio"),
    pytest.param({"values": {6: "1.5"}}, "effect_allele_frequency", id="eaf"),
    pytest.param({"extra": [("rsid", "invalid_rsid")]}, "rsid", id="rsid"),
])
def test_validate_ssf_rejects_invalid_fields(tmp_path, fields, diagnostic):
    path = _make_ssf(tmp_path, **fields)
    valid, _, errors = validate_ssf_file(path, minimum_rows=22)
    assert not valid
    assert errors[0] == f"Line 2: invalid {diagnostic}"


def test_validate_ssf_rejects_unknown_extension(tmp_path):
    path = _make_ssf(tmp_path, suffix=".csv")
    diagnostic = "Invalid file extension: expected .tsv or .tsv.gz"
    assert validate_ssf_file(path, minimum_rows=22) == (False, diagnostic, [diagnostic])


@pytest.mark.parametrize(("token", "allowed", "valid"), [
    ("1e-400", False, True),
    ("-1e-400", True, False),
    ("1.00000000000000000001", False, False),
    ("0e-400", False, False),
    ("0e-400", True, True),
    ("1e", False, False),
    ("NaN", False, False),
])
def test_validate_ssf_raw_p_value(tmp_path, token, allowed, valid):
    path = _make_ssf(tmp_path, values={7: token})
    assert validate_ssf_file(path, minimum_rows=22, pval_zero=allowed)[0] is valid


def test_validate_ssf_published_boundaries(tmp_path):
    path = _make_ssf(tmp_path, headers={7: "neg_log_10_p_value"}, values={7: "0"})
    assert validate_ssf_file(path, minimum_rows=22)[0]

    path = _make_ssf(tmp_path, values={1: "0"})
    assert "Line 2: invalid base_pair_location" in validate_ssf_file(path, minimum_rows=22)[2]


def test_validate_ssf_reports_late_fields_and_malformed_rows(tmp_path):
    path = _make_ssf(tmp_path, extra=[("ref_allele", "#NA"), ("rsid", "#NA"), ("info", "#NA")])
    with path.open("a", encoding="utf-8") as stream:
        stream.write("1\t100\tA\tG\tbad\t#NA\t0.2\t0.1\tALT\t#NA\t#NA\n")
        stream.write("1\t100\tA\tG\t0.1\t0.02\t0.2\t0.1\tEA\trs1\n")
    valid, _, errors = validate_ssf_file(path, minimum_rows=22, sample_size=3, chunksize=5)
    assert not valid
    assert errors == [
        "Line 24: invalid beta", "Line 24: invalid ref_allele", "Line 24: invalid standard_error",
        "Line 25: expected 11 fields, found 10",
    ]


@pytest.mark.parametrize(("returncode", "output", "timed_out", "expected"), [
    (0, "Validation status: True", False, "validation passed"),
    (1, "Validation status: False", False, "validation rejected"),
    (1, "", False, "validator failed to run"),
    (-1, "", True, "validation timed out"),
])
def test_explicit_official_validator_is_authoritative(monkeypatch, tmp_path, returncode, output, timed_out, expected):
    path = _make_ssf(tmp_path)
    calls = []

    def run(args, **kwargs):
        calls.append(args)
        return ProcessResult("gwas-ssf validate", returncode, output, 0, timed_out=timed_out)

    def unexpected(*args, **kwargs):
        pytest.fail("A result from the explicit CLI must never trigger the built-in validator")

    monkeypatch.setattr(export_validation, "run_process", run)
    monkeypatch.setattr(export_validation, "validate_ssf_file", unexpected)
    log = Log(verbose=False)
    export_validation.validate_ssf_output(path, gwas_ssf_path=Path("/fake/gwas-ssf"), log=log)
    assert calls == [["/fake/gwas-ssf", "validate", str(path)]]
    messages = [record["message"] for record in log.records]
    assert any(expected in message for message in messages)
    assert any("validation passed" in message for message in messages) is (returncode == 0)


@pytest.mark.parametrize(("headers", "values", "extra", "valid"), [
    ({}, {}, (), True),
    ({7: "neg_log_10_p_value"}, {7: "2"}, (), True),
    ({4: "z-score"}, {5: "#NA"}, (), True),
    ({}, {7: "1e-400"}, (), True),
    ({}, {4: "bad"}, (), False),
    ({}, {}, (("ref_allele", "ALT"),), False),
    ({}, {}, (("rsid", "#NA"), ("info", "#NA")), True),
])
def test_compare_official_ssf_validator(tmp_path, headers, values, extra, valid):
    executable = os.getenv("GWAS_SSF_TEST_CLI")
    if not executable:
        pytest.skip("Set GWAS_SSF_TEST_CLI to the official gwas-ssf 2.0.2 executable")
    path = _make_ssf(tmp_path, headers=headers, values=values, extra=extra)
    result = subprocess.run([executable, "validate", str(path), "--min-rows", "22"],
                            capture_output=True, text=True, timeout=30, check=False)
    assert f"Validation status: {valid}" in result.stdout, result.stdout + result.stderr
    assert result.returncode == (0 if valid else 1)
    assert validate_ssf_file(path, minimum_rows=22)[0] is valid
