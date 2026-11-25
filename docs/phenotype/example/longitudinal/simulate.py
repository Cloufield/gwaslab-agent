"""Regenerate the example TSVs from a Cloufield/GWASTutorial checkout."""

import argparse
import base64
import json
from datetime import date, timedelta
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


def tutorial_tables(root):
    folder = root / "01_Dataset"
    with ZipFile(next(folder.glob("1KG.EAS.*.missing.zip"))) as archive:
        fam = next(name for name in archive.namelist() if name.endswith(".fam"))
        with archive.open(fam) as stream:
            roster = pd.read_csv(
                stream, sep=r"\s+", header=None, usecols=[0, 1], names=["FID", "IID"], dtype=str
            )
    panel = pd.read_csv(folder / "integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
    enrollment = roster.merge(panel, left_on="IID", right_on="sample", validate="one_to_one")
    enrollment = enrollment[["sample", "pop"]].rename(columns={"pop": "population"}).sort_values("sample")

    # The tutorial publishes its PLINK projected scores in this Plotly figure.
    html = (root / "docs/assets/plots/05_pca/pc1_pc2_eas.html").read_text()
    start = html.index("[", html.rindex("Plotly.newPlot("))
    traces, _ = json.JSONDecoder().raw_decode(html[start:])
    scores = []
    for trace in traces:
        axes = []
        for axis in ("x", "y"):
            values = trace[axis]
            if isinstance(values, dict):
                values = np.frombuffer(base64.b64decode(values["bdata"]), dtype=values["dtype"])
            axes.append(values)
        for (iid, fid, population, _), x, y in zip(trace["customdata"], *axes, strict=True):
            scores.append((fid, iid, population, x, y))
    pcs = pd.DataFrame(scores, columns=["FID", "IID", "population", "PC1", "PC2"])
    matched = roster.merge(pcs, on=["FID", "IID"], validate="one_to_one").merge(
        enrollment, left_on="IID", right_on="sample", validate="one_to_one"
    )
    assert len(roster) == len(enrollment) == 504 and len(matched) == len(pcs) == 500
    assert matched.population_x.eq(matched.population_y).all()
    return roster, enrollment, pcs.drop(columns="population")


def simulate(root, out):
    roster, enrollment, pcs = tutorial_tables(root)
    rng = np.random.default_rng(20261124)
    visits, drugs = [], []
    for idx, iid in zip(enrollment.index, enrollment["sample"]):
        age = rng.integers(30, 76)
        start = date(2014, 1, 1) + timedelta(days=int(rng.integers(730)))
        censor = start + timedelta(days=1600)
        enrollment.loc[idx, ["age", "enrolled", "censor_date"]] = [age, start, censor]
        if rng.random() < 0.18:
            enrollment.loc[idx, "event_date"] = start + timedelta(days=int(rng.integers(1, 1600)))
        underlying = 119 + 0.38 * (age - 45) + rng.normal(0, 12)
        diastolic = 76 + 0.38 * (underlying - 119) + rng.normal(0, 5)
        treated = rng.random() < 0.25
        # A small number of participants enter the measurement table after baseline.
        first = int(rng.random() < 0.06)
        for visit in range(first, first + rng.integers(1, 5)):
            visit_date = start + timedelta(days=int(visit * 300 + rng.integers(0, 28)))
            treated = treated or rng.random() < 0.13
            sbp = round(underlying + visit * 0.7 + rng.normal(0, 5) - 15 * treated, 1)
            dbp = round(diastolic + visit * 0.3 + rng.normal(0, 3) - 10 * treated, 1)
            visits.append(
                (
                    iid,
                    f"V{visit}",
                    visit_date,
                    sbp if rng.random() > 0.04 else None,
                    dbp if rng.random() > 0.06 else None,
                )
            )
            if rng.random() > 0.06:
                status = "yes" if treated else "no"
                drugs.append((iid, f"V{visit}", status if rng.random() > 0.03 else "unknown"))
    measurements = pd.DataFrame(visits, columns=["IID", "visit_id", "visit_date", "SBP", "DBP"])
    medication = pd.DataFrame(drugs, columns=["IID", "visit_id", "bp_drug"])
    tables = {
        "roster": roster,
        "enrollment": enrollment,
        "ancestry": pcs,
        "measurements": measurements,
        "medication": medication,
    }
    out.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.sample(frac=1, random_state=103).to_csv(out / f"{name}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tutorial", type=Path)
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    simulate(args.tutorial, args.out)
