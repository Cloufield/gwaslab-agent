"""Longitudinal table assembly, visit selection and file entry points."""

import json
from pathlib import Path

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError
from gwaslab_agent_cli.v5 import main

EXAMPLE = Path(__file__).resolve().parents[2] / "docs/phenotype/example/longitudinal"


def sources():
    return {
        "roster": {"source": pd.DataFrame({"FID": ["a", "b", "c"], "IID": ["001", "002", "NA"]})},
        "measurements": {
            "source": pd.DataFrame(
                {
                    "IID": ["001", "001", "001", "002", "009"],
                    "VISIT": ["01", "02", "03", "02", "01"],
                    "date": ["2020-01-01", "2021-01-01", "2021-01-01", "2021-02-02", "2020-01-01"],
                    "BP": [100, 120, 130, 80, 10],
                    "rank": [0, 1, 2, 1, 0],
                }
            ),
            "dates": ["date"],
            "traits": {"BP": "quantitative"},
            "covariates": {"rank": "quantitative"},
        },
        "visit_tables": {
            "rx": {
                "source": pd.DataFrame(
                    {
                        "IID": ["001", "001", "001", "002", "009"],
                        "VISIT": ["01", "02", "03", "04", "01"],
                        "drug": ["?", "no", "yes", "yes", "no"],
                    }
                ),
                "covariates": {"drug": "categorical"},
                "missing": {"drug": ["?"]},
            }
        },
        "adjustments": {
            "adj": {
                "field": "BP",
                "medication": "drug",
                "method": "add",
                "value": 15,
                "labels": ["no", "yes"],
            }
        },
        "date": "date",
    }


def test_keyed_visits_and_audit():
    spec = sources()
    a = gl.PhenotypeStudy.from_tables(**spec)
    for s in [spec["roster"], spec["measurements"], spec["visit_tables"]["rx"]]:
        s["source"] = s["source"].sample(frac=1, random_state=42)
    b = gl.PhenotypeStudy.from_tables(**spec)
    pd.testing.assert_frame_equal(a.visits, b.visits)
    for study in [a, b]:
        audit = study.report.set_index("SOURCE")
        assert list(
            audit.loc["rx", ["N_SOURCE", "N_MATCHED", "N_UNMATCHED", "N_OUTSIDE_ROSTER", "N_WITHOUT_SOURCE"]]
        ) == [5, 3, 2, 1, 1]
        assert len(study.visits) == 4
        assert study.visits.adj.isna().sum() == 2
        base = study.to_phenotype(rule="baseline", baseline="01", fields=["adj", "drug"])
        assert base.data.IID.tolist() == ["001", "002", "NA"]
        assert base.data["VISIT"].fillna("-").tolist() == ["01", "-", "-"]
        assert base.data.adj.isna().all()
        latest = {"rule": "latest_complete", "fields": ["adj", "drug"], "complete": ["adj"]}
        with pytest.raises(InputError, match="tie_break"):
            study.to_phenotype(**latest)
        picked = study.to_phenotype(**latest, tie_break="rank")
        assert picked.data.iloc[0][["VISIT", "drug", "adj"]].tolist() == ["03", "yes", 145]
        assert picked.data.adj.count() == 1
        mean = study.to_phenotype(rule="mean", fields=["adj", "BP"])
        assert mean.data.adj_N.tolist() == [2, 0, 0] and mean.data.BP_N.tolist() == [3, 1, 0]
        assert mean.data.adj.iloc[0] == 132.5 and mean.data.adj.iloc[1:].isna().all()
        assert (
            mean.data.adj_FIRST_DATE.iloc[0] == mean.data.adj_LAST_DATE.iloc[0] == pd.Timestamp("2021-01-01")
        )
        assert pd.isna(mean.data.adj_FIRST_DATE.iloc[2])


def test_duplicate_collision_and_ambiguous_keys():
    spec = sources()
    raw = spec["visit_tables"]["rx"]["source"]
    spec["visit_tables"]["rx"]["source"] = pd.concat([raw, raw.iloc[:1]])
    with pytest.raises(InputError, match="rx: Duplicate.*001.*01"):
        gl.PhenotypeStudy.from_tables(**spec)
    spec = sources()
    spec["participant_tables"] = {
        "first": {"source": pd.DataFrame({"IID": ["001"], "x": [1]}), "traits": {"x": "quantitative"}}
    }
    spec["participant_tables"]["second"] = spec["participant_tables"]["first"]
    with pytest.raises(InputError, match="second: fields already present.*x"):
        gl.PhenotypeStudy.from_tables(**spec)
    spec = sources()
    spec["roster"]["source"].loc[1, "IID"] = "001"
    with pytest.raises(InputError, match="measurements: Duplicate.*001"):
        gl.PhenotypeStudy.from_tables(**spec)
    spec["measurements"]["source"]["FID"] = ["a", "b", "b", "b", "z"]
    spec.pop("visit_tables")
    spec.pop("adjustments")
    keyed = gl.PhenotypeStudy.from_tables(**spec)
    vals = keyed.to_phenotype(rule="mean", fields=["BP"]).data
    assert vals.BP.iloc[:2].tolist() == [100, 125]


def test_tutorial_cli_and_python_agree(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    config = EXAMPLE / "study.yaml"
    assert main(["phenotype", "assemble", "--config", str(config), "--out", "assembled"]) == 0
    paths = json.loads(capsys.readouterr().out)["outputs"]
    study = gl.PhenotypeStudy.from_config(config)
    assert len(study.participants) == 504 and len(study.participants.dropna(subset=["PC1", "PC2"])) == 500
    assert len(study.visits) == 1229
    for name, definition in study.derivations.items():
        derived = study.to_phenotype(**definition)
        assert Path(paths[name]).read_text() == derived.data.to_csv(sep="\t", index=False)
    mean = study.to_phenotype(**study.derivations["mean"])
    assert len(mean.select_samples(trait="SBP_adj", covariates=["age", "PC1", "PC2"]).data) == 480
    fit = mean.pca(["SBP_adj", "DBP_adj"])
    assert len(fit.scores) == 476 and fit.variance.FRACTION.iloc[0] == pytest.approx(0.826317, abs=1e-6)


def test_static_tables_and_empty_visit_data(tmp_path):
    roster = tmp_path / "roster.tsv"
    roster.write_text("subject\n001\nNA\n")
    spec = {
        "roster": {"source": roster, "rename": {"subject": "IID"}},
        "participant_tables": {
            "survey": {
                "source": pd.DataFrame({"IID": ["NA", "001"], "case": [2, 1]}),
                "traits": {"case": "binary"},
                "binary_labels": {"case": [1, 2]},
            }
        },
    }
    study = gl.PhenotypeStudy.from_tables(**spec)
    assert study.visits.empty
    ph = study.to_phenotype()
    assert ph.data.IID.tolist() == ["001", "NA"] and ph.data.case.tolist() == [0, 1]
    assert ph.traits == {"case": "binary"}

    visits = tmp_path / "visits.tsv"
    visits.write_text("subject\tvisit\tdate\tbp\n001\t001\t2020-01-01\t.\n")
    spec["measurements"] = {
        "source": visits,
        "rename": {"subject": "IID", "visit": "VISIT"},
        "dates": ["date"],
        "traits": {"bp": "quantitative"},
    }
    study = gl.PhenotypeStudy.from_tables(**spec, date="date")
    assert study.visits.VISIT.tolist() == ["001"]
    mean = study.to_phenotype(rule="mean", fields=["bp"])
    assert mean.data.bp_N.tolist() == [0, 0] and mean.data.bp.isna().all()
