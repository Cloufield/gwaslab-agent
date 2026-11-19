"""Smoke tests for plot_associations."""

import matplotlib
matplotlib.use("Agg")

import pandas as pd

from matplotlib.figure import Figure

from gwaslab.sumstats.sumstats import Sumstats


def test_plot_associations_smoke(tmp_path):
    df = pd.DataFrame({
        "rsID": ["rs1", "rs1", "rs2"],
        "reported_trait_GCV2": ["TraitA", "TraitB", "TraitA"],
        "BETA_GCV2": [0.1, -0.2, 0.05],
        "P_GCV2": [1e-8, 1e-6, 1e-5],
    })
    path = tmp_path / "associations.tsv"
    df.to_csv(path, sep="\t", index=False)
    ss = Sumstats(df[["rsID"]], fmt="gwaslab")
    fig = ss.plot_associations(associations=path, verbose=False)
    assert isinstance(fig, Figure)
