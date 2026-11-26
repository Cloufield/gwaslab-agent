"""Smoke tests for plot_associations."""

import matplotlib
matplotlib.use("Agg")

import pandas as pd

from matplotlib.figure import Figure

from gwaslab_agent.sumstats.sumstats import Sumstats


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


def test_plot_associations_range_and_decimals(tmp_path):
    import pytest

    from gwaslab_agent.common.errors import UsageError

    df = pd.DataFrame({
        "rsID": ["rs1", "rs1", "rs2"],
        "reported_trait_GCV2": ["TraitA", "TraitB", "TraitA"],
        "BETA_GCV2": [0.1, -0.2, 0.05],
        "P_GCV2": [1e-8, 1e-6, 1e-5],
    })
    path = tmp_path / "associations.tsv"
    df.to_csv(path, sep="\t", index=False)
    ss = Sumstats(df[["rsID"]], fmt="gwaslab")
    fig = ss.plot_associations(associations=path, verbose=False,
                               style_overrides={"heatmap.vmin": -1, "heatmap.vmax": 1, "heatmap.value_decimals": 3})
    texts = {t.get_text() for t in fig.axes[0].texts}
    assert {"0.100", "-0.200", "0.050"} <= texts
    assert [im for ax in fig.axes for im in ax.collections if im.get_array() is not None][0].get_clim() == (-1, 1)
    with pytest.raises(UsageError, match="vmin"):
        ss.plot_associations(associations=path, verbose=False,
                             style_overrides={"heatmap.vmin": 1, "heatmap.vmax": 0})
