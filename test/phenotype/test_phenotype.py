"""Integration checks for the public individual-level workflow."""

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError


def test_gwas_sample_transform_export_and_pc_plot(tmp_path):
    table = tmp_path / "cohort.tsv"
    table.write_text("IID\tBMI\tCASE\tSITE\n001\t21\t1\ta\nNA\t24\t2\tb\n003\t-9\t2\ta\n004\t30\t1\ta\n")
    ph = gl.Phenotype(
        table,
        traits={"BMI": "quantitative", "CASE": "binary"},
        covariates={"SITE": "categorical"},
        missing={"BMI": [-9]},
        binary_labels={"CASE": (1, 2)},
    )
    pc_path = tmp_path / "external.eigenvec"
    pc_path.write_text("0 NA 0.1 0.2\n0 003 0.3 0.4\n0 001 0.5 0.6\n")
    ph = ph.add_covariates(pc_path, fields={"PC1": "quantitative", "PC2": "quantitative"})
    analysis = ph.select_samples(
        trait="BMI", covariates=["PC1"], samples=pd.DataFrame({"IID": ["003", "NA", "001"]})
    )
    z = analysis.transform("BMI", out="BMI_Z")
    assert z.data.IID.tolist() == ["001", "NA"]
    assert z.data.BMI_Z.tolist() == [-1, 1]
    assert "BMI_Z" not in ph.data
    paths = z.export_gwas(tmp_path / "bmi", trait="BMI_Z", covariates=["PC1"])
    for key in ("phenotype", "keep", "covariates"):
        assert pd.read_csv(paths[key], sep="\t", dtype=str, keep_default_na=False)["#IID"].tolist() == [
            "001",
            "NA",
        ]
    report = pd.read_csv(paths["report"], sep="\t").iloc[0]
    assert (report.N_INPUT, report.N_MATCHED, report.N_COMPLETE) == (4, 3, 2)
    assert ph.qc().set_index("FIELD").loc["CASE", "N_CASE"] == 2
    fig = ph.plot_ancestry_pcs(group="SITE", analysis=z)
    assert [sum(len(c.get_offsets()) for c in ax.collections) for ax in fig.axes] == [3, 2]
    assert fig.axes[0].get_xlim() == fig.axes[1].get_xlim()
    assert fig.axes[0].get_ylim() == fig.axes[1].get_ylim()
    assert "Missing PCs=1" in fig.axes[0].get_title()
    assert len(ph.plot_covariates(["PC1", "SITE"], group="CASE").axes) == 2
    out = ph.export_gwas(tmp_path / "case", trait="CASE")
    assert pd.read_csv(out["phenotype"], sep="\t").CASE.tolist() == [1, 2, 2, 1]
    with pytest.raises(InputError, match="complete sample"):
        ph.export_gwas(tmp_path / "invalid", trait="BMI")


@pytest.mark.extra("statsmodels")
def test_prs_accepts_declared_fields():
    import numpy as np

    rng = np.random.default_rng(42)
    frame = pd.DataFrame(
        {
            "IID": list(map(str, range(80))),
            "x": rng.normal(size=80),
            "age": rng.uniform(20, 70, 80),
            "trait": rng.normal(size=80),
        }
    )
    ph = gl.Phenotype(
        frame.drop(columns="x"), traits={"trait": "quantitative"}, covariates={"age": "quantitative"}
    )
    args = dict(scores=["x"], traits=ph.traits, covars=["age"])
    scores = frame[["IID", "x"]].iloc[::-1]
    a = gl.evaluate_prs(scores, phenotypes=ph, **args)
    b = gl.evaluate_prs(scores, phenotypes=ph.data, covariates=ph.data, **args)
    pd.testing.assert_frame_equal(a.metrics, b.metrics)


def test_export_writes_reference_coded_category_indicators(tmp_path):
    frame = pd.DataFrame(
        {
            "IID": [f"s{i}" for i in range(6)],
            "y": [0.5, 1.5, 2.0, 3.5, 1.0, 2.5],
            "age": [40.0, 51.0, 62.0, 45.0, 58.0, 49.0],
            "site": [1, 2, 10, 10, 1, 2],
        }
    )
    ph = gl.Phenotype(frame, traits={"y": "quantitative"}, covariates={"age": "quantitative", "site": "categorical"})
    fit = ph.residualize("y", covariates=["age", "site"], out="r")
    assert fit.history[-1]["reference_levels"] == {"site": "1"}
    paths = fit.export_gwas(tmp_path, trait="r", covariates=["age", "site"])
    cov = pd.read_csv(paths["covariates"], sep="\t")
    # Levels sort as labels (1 < 10 < 2); site 1 is the reference.
    assert list(cov) == ["#IID", "age", "site_10", "site_2"]
    assert cov.site_10.tolist() == [0, 0, 1, 1, 0, 0]
    assert cov.site_2.tolist() == [0, 1, 0, 0, 0, 1]
    assert cov.age.tolist() == frame.age.tolist()
    phen = pd.read_csv(paths["phenotype"], sep="\t")
    assert list(phen) == ["#IID", "r"]
    patsy = pytest.importorskip("patsy")
    design = patsy.dmatrix("C(site)", frame.assign(site=frame.site.astype(str)), return_type="dataframe")
    assert list(design.columns[1:]) == ["C(site)[T.10]", "C(site)[T.2]"]
    assert design.iloc[:, 1:].to_numpy().tolist() == cov[["site_10", "site_2"]].to_numpy().tolist()
