"""GWAS-SSF layout and save-to-validation integration."""

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.ssf import ssf_field_order


@pytest.mark.parametrize(("extra", "effect", "significance"), [
    ({"BETA": 0.1, "OR": 1.2, "SE": 0.02, "P": 0.01}, "beta", "p_value"),
    ({"OR": 1.2, "SE": 0.02, "MLOG10P": 0.0, "P": float("nan")}, "odds_ratio", "neg_log_10_p_value"),
    ({"Z": 2.2, "P": 0.01}, "z-score", "p_value"),
    ({"BETA": 0.1, "SE": 0.02, "P": 0.0, "MLOG10P": 400.0}, "beta", "p_value"),
])
def test_ssf_export_layout(tmp_path, extra, effect, significance):
    frame = pd.DataFrame({
        "CHR": range(1, 23), "POS": 100, "EA": "A", "NEA": "G", "EAF": 0.2, "INFO": float("nan"),
        **extra,
    })
    frame.loc[:2, "REF"] = ["A", "G", "C"]
    frame["SNPID"] = [f"{chrom}:100_G_A" for chrom in frame["CHR"]]
    frame.loc[1, "SNPID"] = "legacy-id"
    study = gl.Sumstats(frame, fmt="gwaslab", build="19", verbose=False)
    files = study.save(fmt="ssf", out=tmp_path / "study", write_log=False, verbose=False)
    output = pd.read_csv(files["sumstats"], sep="\t", dtype=str, keep_default_na=False)

    assert tuple(output.columns[:8]) == ssf_field_order(effect, significance)
    assert gl.validate_ssf(files["sumstats"], minimum_rows=22)["valid"]
    assert output["ref_allele"].head(3).tolist() == ["EA", "OA", "#NA"]
    assert output["variant_id"].head(3).tolist() == ["1_100_G_A", "#NA", "3_100_G_A"]
    assert study.data["SNPID"].head(3).tolist() == ["1:100_G_A", "legacy-id", "3:100_G_A"]
    assert output["info"].eq("#NA").all()
    if "BETA" in extra and "OR" in extra:
        assert output.columns.get_loc("odds_ratio") >= 8
    if significance == "neg_log_10_p_value":
        assert "p_value" not in output
    if effect == "z-score":
        assert output["standard_error"].eq("#NA").all()
    if extra.get("MLOG10P") == 400.0:
        assert output["p_value"].str.endswith("e-400").all()
    assert study.data["REF"].head(3).tolist() == ["A", "G", "C"]


def test_ssf_save_runs_the_builtin_validator_by_default(monkeypatch, tmp_path):
    from gwaslab_agent.analysis import validate_ssf as export_validation

    validate = export_validation.validate_ssf_file

    def validate_small_file(path, *, log):
        return validate(path, log=log, minimum_rows=22)

    def no_external_process(*args, **kwargs):
        pytest.fail("Default GWAS-SSF validation must run in process")

    monkeypatch.setattr(export_validation, "run_process", no_external_process)
    monkeypatch.setattr(export_validation, "validate_ssf_file", validate_small_file)
    data = pd.DataFrame({
        "CHR": range(1, 23), "POS": 100, "EA": "A", "NEA": "G",
        "EAF": 0.2, "BETA": 0.1, "SE": 0.02, "P": 0.01,
    })
    study = gl.Sumstats(data, fmt="gwaslab", build="19", verbose=False)
    files = study.save(fmt="ssf", out=tmp_path / "study", write_log=False, verbose=False)
    assert files["sumstats"].is_file()
    assert any("GWAS-SSF validation passed" in record["message"] for record in study.log.records)


def test_validate_ssf_python_reports_invalid_file(tmp_path):
    path = tmp_path / "invalid.tsv"
    path.write_text("chromosome\tinvalid\n", encoding="utf-8")
    with pytest.raises(InputError, match="Missing required columns"):
        gl.validate_ssf(path)
