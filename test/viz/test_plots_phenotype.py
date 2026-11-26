import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex

from gwaslab_agent import Phenotype
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.layers.legend import find_keys
from gwaslab_agent.viz.themes import resolve_style


def test_categorical_missing_count():
    ph = Phenotype(
        pd.DataFrame({"IID": list("abc"), "site": ["A", "B", None]}), covariates={"site": "categorical"}
    )
    ax = ph.plot_covariates(["site"]).axes[0]
    assert [p.get_height() for p in ax.patches] == [1, 1, 1]
    assert [t.get_text() for t in ax.get_xticklabels()] == ["A", "B", "(missing)"]


def test_qc_heatmaps_and_proportions():
    ph = Phenotype(
        pd.DataFrame(
            {"IID": list("abcd"), "a": [1, 2, 3, 4], "b": [2, None, 6, 8], "site": ["A", "A", "B", "B"]}
        ),
        traits={"a": "quantitative"},
        covariates={"b": "quantitative", "site": "categorical"},
    )
    missing = ph.plot_missingness(["a", "b"], group="site").axes[0]
    assert [t.get_text() for t in missing.texts] == ["0/2", "1/2", "0/2", "0/2"]
    r = ph.plot_correlation(["a", "b"]).axes[0]
    assert r.texts[1].get_text() == "1.00\nN=3"
    ax = ph.plot_covariates(["site"], proportions=True).axes[0]
    assert [p.get_height() for p in ax.patches] == [0.5, 0.5]


def test_keyed_phenotype_pcs_share_group_palette_with_other_plots():
    frame = pd.DataFrame(
        {
            "FID": ["X", "Y", "X", "Y", "X"],
            "IID": ["01", "01", "02", "02", "03"],
            "site": ["South", "North", "North", "South", "West"],
            "sbp": [110, 135, 120, 141, None],
            "dbp": [75, 80, 84, 90, 72],
            "PC1": [11, 12, 13, 14, 15],
            "PC2": [30, 32, 31, 35, 36],
        }
    )
    ph = Phenotype(
        frame,
        traits={"sbp": "quantitative", "dbp": "quantitative"},
        covariates={"site": "categorical", "PC1": "quantitative", "PC2": "quantitative"},
    )
    fit = ph.pca(["sbp", "dbp"])
    fit = fit._replace(scores=fit.scores.iloc[::-1])
    style = resolve_style("gwaslab", {"palette": ["#33aa77", "#cc5522", "#3355aa"], "scatter.size": 5})
    ax = ph.plot_pcs(fit, x="PC2", y="PC1", group="site", style=style).axes[0]
    assert ax.get_xlabel() == f"PC2 ({fit.variance.FRACTION.iloc[1]:.2%})"
    assert "N=4" in ax.get_title() and "Missing PCs=1" in ax.get_title()
    by_id = fit.scores.set_index(["FID", "IID"])
    expected = by_id.loc[[("Y", "01"), ("X", "02")], ["PC2", "PC1"]]
    np.testing.assert_allclose(ax.collections[0].get_offsets(), expected)
    ancestry = ph.plot_ancestry_pcs(group="site", style=style).axes[0]
    bars = ph.plot_covariates(["site"], group="site", style=style).axes[0]
    for plot in (ax, ancestry):
        assert [c.get_label() for c in plot.collections] == ["North", "South", "West"]
        assert [to_hex(c.get_facecolor()[0]) for c in plot.collections] == style["palette"]
        assert all(c.get_sizes().tolist() == [25] for c in plot.collections)
    assert len(ax.collections[-1].get_offsets()) == 0
    assert [t.get_text() for t in find_keys(ax.figure)["group"].get_texts()] == ["North", "South", "West"]
    assert [to_hex(c.patches[0].get_facecolor()) for c in bars.containers] == style["palette"]
    for x, y in [("PC1", "PC1"), ("PC1", "PC3")]:
        with pytest.raises(InputError, match="different fitted"):
            ph.plot_pcs(fit, x=x, y=y)


def test_phenotype_plots_use_the_panel_core_and_take_plot_arguments(tmp_path):
    """No layout engine (the panel core sizes the figure); style_overrides, title, xlabel,
    ylabel and out as in the other plot_* methods."""
    ph = Phenotype(
        pd.DataFrame({"IID": list("abcdef"), "a": [1.0, 2, 3, 4, 5, 6], "b": [2.0, 1, 4, 3, 6, 5],
                      "PC1": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6], "PC2": [1.0, 0, 1, 0, 1, 0],
                      "site": list("AABBCC")}),
        traits={"a": "quantitative"},
        covariates={"b": "quantitative", "site": "categorical", "PC1": "quantitative", "PC2": "quantitative"},
    )
    figs = {
        "ancestry": ph.plot_ancestry_pcs(group="site", title="T", xlabel="X", ylabel="Y",
                                         style_overrides={"palette": ["#000000", "#ff0000", "#00ff00"]},
                                         out=tmp_path / "ancestry.png"),
        "covariates": ph.plot_covariates(["b", "site"], group="site", title="T", xlabel="X", ylabel="Y",
                                         out=tmp_path / "covariates.pdf"),
        "missingness": ph.plot_missingness(["a", "b"], group="site", title="T", xlabel="X", ylabel="Y",
                                           out=tmp_path / "missingness.svg"),
        "correlation": ph.plot_correlation(["a", "b"], title="T", xlabel="X", ylabel="Y",
                                           out=tmp_path / "correlation.png"),
    }
    magic = {".png": b"\x89PNG", ".pdf": b"%PDF", ".svg": b"<?xml"}
    for name, fig in figs.items():
        assert fig.get_layout_engine() is None, name
        assert [t.get_text() for t in fig.texts] == ["T"], name
        ax = fig.axes[0]
        assert ax.get_xlabel() == "X" and ax.get_ylabel() == "Y", name
        out = next(tmp_path.glob(f"{name}.*"))
        assert out.read_bytes()[:len(magic[out.suffix])] == magic[out.suffix], name
    anc = figs["ancestry"].axes[0]
    assert [to_hex(c.get_facecolor()[0]) for c in anc.collections] == ["#000000", "#ff0000", "#00ff00"]
    # the QC matrix colour bar is a key right of the matrix
    heat = figs["correlation"].axes[0]
    (cax,) = heat.child_axes
    assert find_keys(figs["correlation"])["scale"] is cax and cax.get_position().x0 > heat.get_position().x1
    # stacked covariate panels: the upper x title clears the lower panel's title
    upper, lower = figs["covariates"].axes[:2]
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    canvas = FigureCanvasAgg(figs["covariates"])
    canvas.draw()
    renderer = canvas.get_renderer()
    assert upper.xaxis.label.get_window_extent(renderer).y0 > lower.title.get_window_extent(renderer).y1
