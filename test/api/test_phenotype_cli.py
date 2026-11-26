"""Check the file workflow against the object API on the same keyed samples."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent_cli.v5 import main

EXAMPLE = Path(__file__).resolve().parents[2] / "docs/phenotype/prepare-gwas.yaml"


def _cli(args, capsys):
    capsys.readouterr()
    code = main(args)
    reply = json.loads(capsys.readouterr().out)
    assert code == 0, reply
    return reply


@pytest.fixture
def cohort(tmp_path):
    rng = np.random.default_rng(14)
    frame = pd.DataFrame(
        {
            "IID": [f"{n:03d}" for n in range(25)],
            "SBP": rng.normal(135, 16, 25),
            "age": rng.normal(55, 10, 25),
            "site": ["A", "B"] * 12 + ["A"],
            "bp_drug": ["no", "yes"] * 12 + ["unknown"],
        }
    )
    frame.loc[3, "age"] = np.nan
    path = tmp_path / "cohort.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return path


def test_three_entry_points_agree(cohort, tmp_path, capsys):
    fields = {"age": "quantitative", "site": "categorical", "bp_drug": "categorical"}
    missing = {"bp_drug": ["unknown"]}
    ph = gl.Phenotype(cohort, traits={"SBP": "quantitative"}, covariates=fields, missing=missing)
    adjust = ["age", "site"]
    bp = ph.adjust_medication(
        "SBP", medication="bp_drug", labels=["no", "yes"], method="add", value=15, out="SBP_adj"
    )
    selected = bp.select_samples(trait="SBP_adj", covariates=adjust)
    fit = selected.residualize("SBP_adj", covariates=adjust, out="SBP_adj_resid")
    output = fit.transform("SBP_adj_resid", method="int", out="SBP_adj_resid_int")
    expected = output.export_gwas(
        tmp_path / "python", trait="SBP_adj_resid_int", covariates=adjust, include_history=True
    )
    medication = {"field": "bp_drug", "labels": ["no", "yes"], "method": "add", "value": 15}
    cli = _cli(
        [
            "phenotype",
            "prepare-gwas",
            "--data",
            str(cohort),
            "--trait",
            "SBP",
            "--covariates",
            json.dumps(fields),
            "--adjust",
            *adjust,
            "--medication",
            json.dumps(medication),
            "--missing",
            json.dumps(missing),
            "--residualize",
            "--transform",
            "int",
            "--out",
            str(tmp_path / "cli"),
        ],
        capsys,
    )
    pipeline = _cli(
        ["run", str(EXAMPLE), "--set", f"cohort={cohort}", "--out-dir", str(tmp_path / "pipeline")], capsys
    )
    for key, path in expected.items():
        assert Path(cli["outputs"][key]).read_bytes() == path.read_bytes()
        assert Path(pipeline["outputs"]["step2." + key]).read_bytes() == path.read_bytes()
    report = pd.read_csv(expected["report"], sep="\t").iloc[0]
    assert report.N == 23 and json.loads(report.HISTORY)[-2]["df_resid"] == 20
    observed = pd.read_csv(pipeline["outputs"]["step1.out"], sep="\t")
    pd.testing.assert_frame_equal(ph.qc(), observed, check_dtype=False)


def test_external_pcs_group_and_binary_files(cohort, tmp_path, capsys):
    frame = pd.read_csv(cohort, sep="\t", dtype={"IID": str})
    pcs = tmp_path / "geno.eigenvec"
    rng = np.random.default_rng(21)
    pd.DataFrame(
        {"#IID": frame.IID, "PC1": rng.normal(size=len(frame)), "PC2": rng.normal(size=len(frame))}
    ).iloc[::-1].to_csv(pcs, sep="\t", index=False)
    keep = tmp_path / "genotyped.tsv"
    frame[["IID"]].iloc[:21].to_csv(keep, sep="\t", index=False)
    paths = gl.prepare_gwas(
        cohort,
        trait="SBP",
        out=tmp_path / "z",
        samples=keep,
        covariates={"site": "categorical"},
        adjust=["site", "PC1"],
        pcs=pcs,
        pc_fields=["PC1"],
        group="site",
        residualize=True,
        transform="zscore",
    )
    cov = pd.read_csv(paths["covariates"], sep="\t")
    assert len(cov) == 21 and list(cov) == ["#IID", "site_B", "PC1"]
    assert cov.site_B.tolist() == (pd.read_csv(keep, sep="\t").IID.astype(int) % 2).tolist()
    records = json.loads(pd.read_csv(paths["report"], sep="\t").HISTORY.iloc[0])
    assert records[-2]["covariates"] == ["PC1"] and records[-2]["n"] == 21
    case = gl.prepare_gwas(
        cohort,
        trait="bp_drug",
        kind="binary",
        binary_labels={"bp_drug": ["no", "yes"]},
        missing={"bp_drug": "unknown"},
        out=tmp_path / "binary",
    )
    assert pd.read_csv(case["phenotype"], sep="\t").bp_drug.tolist() == [1, 2] * 12
    figure = tmp_path / "ancestry.png"
    _cli(
        [
            "phenotype",
            "plot-ancestry-pcs",
            "--data",
            str(cohort),
            "--pcs",
            str(pcs),
            "--group",
            "site",
            "--samples",
            str(paths["keep"]),
            "--out",
            str(figure),
        ],
        capsys,
    )
    assert figure.read_bytes().startswith(b"\x89PNG")
    image = tmp_path / "figures" / "covariates.svg"
    _cli(
        [
            "phenotype",
            "plot-covariates",
            "--data",
            str(paths["covariates"]),
            "--covariates",
            '{"site_B":"categorical","PC1":"quantitative"}',
            "--fields",
            "PC1",
            "--group",
            "site_B",
            "--out",
            str(image),
            "--title", "Covariate QC",
            "--style-overrides", '{"palette":["#227766","#993355"]}',
        ],
        capsys,
    )
    svg = image.read_text()
    assert "Covariate QC" in svg and "#227766" in svg
    reply = _cli(
        ["phenotype", "pca", "--data", str(cohort), "--fields", "SBP", "age", "--out", str(tmp_path / "pca")],
        capsys,
    )
    result = gl.Phenotype(cohort, traits={"SBP": "quantitative", "age": "quantitative"}).pca(["SBP", "age"])
    scores = pd.read_csv(reply["outputs"]["scores"], sep="\t", dtype={"IID": "string"})
    pd.testing.assert_frame_equal(scores, result.scores)
    loads = pd.read_csv(reply["outputs"]["loadings"], sep="\t").set_index("TRAIT")
    pd.testing.assert_frame_equal(loads, result.loadings)
    trait_image = tmp_path / "trait_pcs.png"
    _cli(
        [
            "phenotype",
            "plot-pcs",
            "--data",
            str(cohort),
            "--pca",
            str(tmp_path / "pca"),
            "--group",
            "site",
            "--out",
            str(trait_image),
        ],
        capsys,
    )
    assert trait_image.read_bytes().startswith(b"\x89PNG")


def test_invalid_prepare_does_not_publish(cohort, tmp_path):
    out = tmp_path / "invalid"
    for kwargs in [
        {"group": "site"},
        {"adjust": ["age", "age"]},
        {"medication": {"method": "add"}},
        {"pc_fields": ["PC1"]},
    ]:
        with pytest.raises(UsageError):
            gl.prepare_gwas(cohort, trait="SBP", out=out, **kwargs)
    assert not out.exists()
