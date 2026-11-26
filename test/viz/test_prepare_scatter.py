"""Generic scatter (``viz.prepare.scatter``): points, SEs, groups and the fit text."""

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.viz.prepare.compare import fit_line
from gwaslab_agent.viz.prepare.scatter import fit_text, scatter_points


def test_points_drop_non_numeric_and_zero_missing_se():
    df = pd.DataFrame({"a": [1, 2, "x", 4], "b": [1.0, np.nan, 3, 8], "se": [0.1, 0.2, 0.3, np.nan],
                       "g": ["p", "q", "p", None]})
    pts, groups = scatter_points(df, x="a", y="b", y_se="se", hue="g")
    assert pts["X"].tolist() == [1.0, 4.0] and pts["Y"].tolist() == [1.0, 8.0]
    assert pts["Y_SE"].tolist() == [0.1, 0.0] and pts["X_SE"].tolist() == [0.0, 0.0]
    assert groups == ["p", "NA"] and pts["GROUP"].tolist() == [0, 1]
    plain, none = scatter_points(df, x="a", y="b")
    assert none == [] and plain["GROUP"].tolist() == [0, 0]


def test_points_errors():
    df = pd.DataFrame({"a": [1.0], "b": ["x"]})
    with pytest.raises(InputError, match="no column"):
        scatter_points(df, x="a", y="c")
    with pytest.raises(InputError, match="no row"):
        scatter_points(df, x="a", y="b")


def test_fit_text_matches_independent_fit():
    x = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    y = 1.0 - 0.5 * x + np.array([0.01, -0.02, 0.0, 0.02, -0.01])
    # independent least squares: slope = cov(x, y) / var(x)
    slope = np.sum((x - x.mean()) * (y - y.mean())) / np.sum((x - x.mean()) ** 2)
    intercept = y.mean() - slope * x.mean()
    fit = fit_line(x, y)
    assert fit["slope"] == pytest.approx(slope) and fit["intercept"] == pytest.approx(intercept)
    assert fit["r"] == pytest.approx(np.corrcoef(x, y)[0, 1])
    text = fit_text(fit)
    assert text.startswith(f"y = {intercept:.2f} − {abs(slope):.2f}x, r = −")
    assert fit_text(fit_line([1, 1, 1], [1, 2, 3])) is None
