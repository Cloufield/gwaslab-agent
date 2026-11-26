import pandas as pd
import pytest
from gwaslab_agent import Phenotype
from gwaslab_agent.common.errors import InputError


def test_pca_scores_follow_ids():
    ph = Phenotype(
        pd.DataFrame({"IID": list("abcd"), "x": [1, 2, None, 4], "y": [2, 0, 3, 2]}),
        traits={"x": "quantitative", "y": "quantitative"},
    )
    result = ph.pca(["x", "y"])
    assert result.scores.IID.tolist() == list("abd")
    assert result.loadings.index.tolist() == ["x", "y"]
    with pytest.raises(InputError, match="rank"):
        ph.pca(["x", "y"], components=3)
