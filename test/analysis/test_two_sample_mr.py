"""Native two-sample MR against a TwoSampleMR 0.7.14 reference."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from _support.cli import checkout_cli_env
from _support.two_sample_mr_case import mr_reference, multi  # noqa: F401 — pytest fixture

from gwaslab_agent.analysis.two_sample_mr import MR_TABLE_COLUMNS, MRTrait, _steiger_r2
from gwaslab_agent.common.errors import DependencyError, InputError, UsageError
from gwaslab_agent.common.log import Log

STOCHASTIC_METHODS = ["Simple mode", "Weighted median", "Weighted mode"]


def _read_results(paths):
    return {name: pd.read_csv(path) for name, path in paths.items()}


def test_default_backend_matches_r_tables(multi, mr_reference, tmp_path):
    original = multi.data.copy(deep=True)
    paths = multi.run_two_sample_mr(out=tmp_path, r="/missing/Rscript", verbose=False)
    tables = _read_results(paths)
    assert {path.suffix[1:] for path in paths.values()} == set(MR_TABLE_COLUMNS)
    for key, actual in tables.items():
        expected = pd.DataFrame(mr_reference["tables"][key])
        if key == "mr":
            stochastic = actual["method"].isin(STOCHASTIC_METHODS)
            assert np.isfinite(actual.loc[stochastic, ["se", "pval"]]).all().all()
            actual.loc[stochastic, ["se", "pval"]] = np.nan
            expected.loc[stochastic, ["se", "pval"]] = np.nan
        pd.testing.assert_frame_equal(actual, expected, atol=1e-12, rtol=1e-9, check_dtype=False)
    assert tables["directionality"].loc[0, "steiger_pval"] == pytest.approx(
        mr_reference["tables"]["directionality"][0]["steiger_pval"], rel=1e-9, abs=0)
    pd.testing.assert_frame_equal(multi.data, original)


def test_binary_directionality_and_exposure_controls(multi, mr_reference, tmp_path):
    options = {"binary_outcome": True, "ncase_outcome": 7000, "ncontrol_outcome": 12000,
               "prevalence_outcome": 0.12}
    paths = multi.run_two_sample_mr(**options, out=tmp_path, methods=["mr_ivw"], verbose=False)
    actual = pd.read_csv(paths["directionality"])
    pd.testing.assert_frame_equal(actual, pd.DataFrame(mr_reference["binary_directionality"]),
                                  atol=1e-12, rtol=1e-9, check_dtype=False)
    assert actual.loc[0, "steiger_pval"] == pytest.approx(
        mr_reference["binary_directionality"][0]["steiger_pval"], rel=1e-9, abs=0)
    paths = multi.run_two_sample_mr(binary_exposure=True, ncase_exposure=10000, ncontrol_exposure=16000,
                                   prevalence_exposure=0.15, out=tmp_path, methods=["mr_ivw"], verbose=False)
    assert pd.read_csv(paths["mr"]).iloc[0]["nsnp"] >= 2


def test_seeded_python_bootstrap_is_reproducible(multi, tmp_path):  # noqa: F811
    options = {"out": tmp_path, "methods": ["mr_weighted_median"], "strobe_mr": True, "verbose": False}
    first = multi.run_two_sample_mr(seed=42, **options)
    repeated = multi.run_two_sample_mr(seed=42, **options)
    different = multi.run_two_sample_mr(seed=43, **options)
    for key in ("mr", "strobe_mr"):
        assert first[key].read_bytes() == repeated[key].read_bytes()
    assert first["mr"].read_bytes() != different["mr"].read_bytes()
    assert "Bootstrap seed=42." in first["strobe_mr"].read_text()


def test_directionality_is_optional_when_metadata_are_missing(multi, tmp_path):
    multi.data = multi.data.drop(columns=["N_2"])
    paths = multi.run_two_sample_mr(binary_outcome=True, out=tmp_path, methods=["mr_ivw"], verbose=False)
    tables = _read_results(paths)
    assert len(tables["mr"]) == 1
    result = tables["directionality"].iloc[0]
    assert np.isfinite(result["snp_r2.exposure"])
    assert pd.isna(result["snp_r2.outcome"]) and pd.isna(result["steiger_pval"])


def test_binary_per_snp_steiger_r2_matches_r(multi, mr_reference):
    binary = MRTrait("Outcome", None, True, 7000, 12000, 0.12)
    result = _steiger_r2(multi.data, study=2, trait=binary, log=Log(verbose=False))
    np.testing.assert_allclose(result, mr_reference["snp_r2"]["binary_outcome"], rtol=1e-10, atol=0)


def test_steiger_uses_quantitative_pn_fallback_only(mr_reference):
    expected_r2 = next(row["r2"] for row in mr_reference["pn"] if row["p"] == 0.05)
    pair = pd.DataFrame({"BETA_2": [0.1, 0.02, 0.03, 0.01, 0.04], "SE_2": [np.nan, 0.01, np.nan, np.nan, np.nan],
                         "N_2": [5000, 5000, 5000, 5000, np.nan], "EAF_2": np.nan,
                         "P_2": [0.05, 1e-300, 0, np.nan, 0.05]})
    log = Log(verbose=False)
    quantitative = MRTrait("Outcome", None, False, None, None, None)
    result = _steiger_r2(pair, study=2, trait=quantitative, log=log)
    np.testing.assert_allclose(result, [expected_r2, 4 / 5002, np.nan, np.nan, np.nan])
    assert "from P and N for 1 of 5 SNPs" in log.log_text
    binary = MRTrait("Outcome", None, True, 1000, 4000, 0.12)
    assert np.isnan(_steiger_r2(pair, study=2, trait=binary, log=log)).all()


@pytest.mark.parametrize("at_fisher_limit", [False, True])
def test_backends_share_steiger_boundary_output(multi, tmp_path, monkeypatch, at_fisher_limit):
    from gwaslab_agent.analysis.r import twosample_mr

    def execute(_runner, script, *, expected_outputs, **kwargs):
        assert len(expected_outputs) == 5
        assert "directionality" not in script
        for file in expected_outputs:
            Path(file).touch()
        return SimpleNamespace(success=True)

    monkeypatch.setattr(twosample_mr, "require_r_package", lambda *a, **kw: None)
    monkeypatch.setattr(twosample_mr.RScriptRunner, "execute", execute)
    if at_fisher_limit:
        multi.data["BETA_1"] = 0.5
        multi.data["SE_1"] = 0.125
        # Four exposure R² values of 1/8 and two of 1/4 sum to exactly one.
        multi.data["N_1"] = [114, 114, 114, 114, 50, 50]
        settings = {"f_check": 0}
    else:
        multi.data["N_2"] = multi.data["N_2"].mask(multi.data.index == 0, 1)
        settings = {"binary_outcome": True, "ncase_outcome": 7000, "ncontrol_outcome": 12000,
                    "prevalence_outcome": 0.12}
    outcomes = []
    for backend in ("python", "R"):
        paths = multi.run_two_sample_mr(
            backend=backend, out=tmp_path, methods=["mr_ivw"], verbose=False, **settings,
        )
        outcomes.append(pd.read_csv(paths["directionality"]))
    pd.testing.assert_frame_equal(*outcomes)
    result = outcomes[0].iloc[0]
    assert np.isfinite(result["snp_r2.outcome"])
    assert result["correct_causal_direction"]
    if at_fisher_limit:
        assert result["snp_r2.exposure"] == 1
        assert result["steiger_pval"] == 0
        assert "Fisher z limit" in multi.log.log_text
    else:
        assert pd.isna(result["steiger_pval"])


@pytest.mark.parametrize("kept", [0, 1, 2])
def test_instrument_file_and_small_samples(multi, kept, tmp_path):
    # Exactly F=10, an invalid SE and a missing SE in the first three candidates.
    multi.data = multi.data.copy()
    multi.data.loc[0, ["BETA_1", "EAF_1", "N_1"]] = [0.5, 0.5, 72]
    multi.data.loc[1, "SE_2"] = 0.0
    multi.data.loc[2, "SE_2"] = np.nan
    ids = tmp_path / "instruments.tsv"
    multi.data.iloc[:kept + 3][["SNPID"]].to_csv(ids, sep="\t", index=False)
    out = tmp_path / "out"
    paths = multi.run_two_sample_mr(instruments=ids, out=out, methods=["mr_wald_ratio", "mr_ivw"],
                                    strobe_mr=kept == 0, verbose=False)
    if kept == 0:
        assert paths == {}
        assert not out.exists()
        return
    tables = _read_results(paths)
    assert tables["mr"]["method"].tolist() == ["Wald ratio" if kept == 1 else "Inverse variance weighted"]
    assert tables["mr"]["nsnp"].tolist() == [kept]
    assert tables["singlesnp"]["SNP"].iloc[:kept].tolist() == [f"rs{idx}" for idx in range(104, 104 + kept)]
    assert tables["leaveoneout"]["SNP"].tolist() == ["All"]
    assert list(tables["heterogeneity"].columns) == list(MR_TABLE_COLUMNS["heterogeneity"])


@pytest.mark.parametrize("format", ["frame", "tsv.gz", "parquet"])
def test_instrument_ids_survive_handoff(multi, tmp_path, format):
    from gwaslab_agent import io

    multi.data.loc[3:5, "SNPID"] = ["001", "1", "NA"]
    table = pd.DataFrame({"SNPID": ["001", "NA", "001", None], "BETA_1": 0.0})
    original = table.copy()
    instruments = table
    if format != "frame":
        instruments = tmp_path / f"clump.{format}"
        io.write_table(table, instruments)
    paths = multi.run_two_sample_mr(instruments=instruments, out=tmp_path / "mr",
                                    methods=["mr_ivw"], strobe_mr=True, verbose=False)
    assert pd.read_csv(paths["mr"])["nsnp"].tolist() == [2]
    evidence = pd.read_csv(paths["strobe_mr_instruments"], sep="\t", dtype={"SNPID": str})
    assert evidence["SNPID"].tolist() == ["001", "na"]
    checklist = pd.read_csv(paths["strobe_mr"], sep="\t").set_index("item_id")
    source = "the supplied DataFrame" if format == "frame" else instruments.name
    assert f"2 candidate rows (IDs in {source})" in checklist.loc["4c", "evidence"]
    pd.testing.assert_frame_equal(table, original)


def test_backend_method_and_input_validation(multi, tmp_path):
    with pytest.raises(UsageError, match="backend='R'"):
        multi.run_two_sample_mr(out=tmp_path, methods=["mr_ivw_fe"], verbose=False)
    with pytest.raises(DependencyError, match="TwoSampleMR"):
        multi.run_two_sample_mr(backend="R", r=tmp_path / "missing-Rscript", methods=["mr_ivw_fe"],
                                out=tmp_path, verbose=False)
    assert list(tmp_path.iterdir()) == []
    multi.data = multi.data.drop(columns=["SE_2"])
    with pytest.raises(InputError, match="SE_2"):
        multi.run_two_sample_mr(out=tmp_path, verbose=False)


@pytest.mark.parametrize("suffix", [".heterogeneity", ".strobe_mr_instruments.tsv"])
def test_failed_write_publishes_no_results(multi, tmp_path, monkeypatch, suffix):
    from gwaslab_agent.analysis import two_sample_mr

    write = two_sample_mr.write_delimited

    def fail_on_output(table, path, **kwargs):
        if path.name.endswith(suffix):
            raise OSError("write failed")
        return write(table, path, **kwargs)

    monkeypatch.setattr(two_sample_mr, "write_delimited", fail_on_output)
    with pytest.raises(OSError, match="write failed"):
        multi.run_two_sample_mr(out=tmp_path, methods=["mr_ivw"], strobe_mr=True, verbose=False)
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("strobe_mr", [False, True])
def test_cli_matches_python_without_r(multi, tmp_path, strobe_mr):
    multi.studies[0].meta.update(trait_description="LDL cholesterol", gwas_id="GCST-example")
    multi.studies[0].meta["samples"].update(sample_size=50000, sample_ancestry="European")
    source = tmp_path / "pair.gsf"
    multi.to_gsf(source, verbose=False)
    command = [sys.executable, "-m", "gwaslab_agent_cli.main", "analysis", "run-two-sample-mr",
               "--in", str(source), "--out", str(tmp_path / "results"), "--r", "/missing/Rscript",
               "--methods", "mr_ivw", "--quiet"]
    if strobe_mr:
        command.append("--strobe-mr")
    process = subprocess.run(command, check=False, capture_output=True, text=True,
                             env=checkout_cli_env(), timeout=120)
    assert process.returncode == 0, process.stdout + process.stderr
    outputs = json.loads(process.stdout)["outputs"]
    expected_keys = set(MR_TABLE_COLUMNS)
    if strobe_mr:
        expected_keys.update(("strobe_mr", "strobe_mr_instruments"))
    assert set(outputs) == expected_keys
    expected = multi.run_two_sample_mr(out=tmp_path / "python_results", methods=["mr_ivw"],
                                       strobe_mr=strobe_mr, verbose=False)
    for key, path in outputs.items():
        sep = "\t" if key.startswith("strobe_mr") else ","
        pd.testing.assert_frame_equal(pd.read_csv(path, sep=sep), pd.read_csv(expected[key], sep=sep),
                                      check_dtype=False, rtol=1e-10)
    if strobe_mr:
        checklist = pd.read_csv(outputs["strobe_mr"], sep="\t", keep_default_na=False).set_index("item_id")
        assert checklist["evidence"]["4a"].endswith("Outcome study label=Outcome")
        assert "GCST-example" in checklist["evidence"]["4a"]
        assert "reported ancestry=European" in checklist["evidence"]["4a"]
        assert "metadata GWAS N=50000" in checklist["evidence"]["4b"]
        assert "LDL cholesterol" in checklist["evidence"]["4d"]


def test_single_instrument_default_methods_run_wald_ratio(multi, tmp_path):
    # TwoSampleMR's default method list gives the Wald ratio for one instrument
    row = multi.data.iloc[5]
    ids = tmp_path / "one.tsv"
    pd.DataFrame({"SNPID": [row["SNPID"]]}).to_csv(ids, sep="\t", index=False)
    paths = multi.run_two_sample_mr(instruments=ids, out=tmp_path / "out", verbose=False)
    mr = pd.read_csv(paths["mr"])
    b = row["BETA_2"] / row["BETA_1"]
    se = row["SE_2"] / abs(row["BETA_1"])
    from scipy import stats
    assert mr["method"].tolist() == ["Wald ratio"]
    assert mr["nsnp"].tolist() == [1]
    assert mr.loc[0, "b"] == pytest.approx(b, rel=1e-12)
    assert mr.loc[0, "se"] == pytest.approx(se, rel=1e-12)
    assert mr.loc[0, "pval"] == pytest.approx(2 * stats.norm.sf(abs(b / se)), rel=1e-9)
