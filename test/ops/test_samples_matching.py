import pandas as pd
import pytest
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.ops.samples import join_samples


def test_ambiguous_iid_fallback():
    left = pd.DataFrame({"IID": ["1", "1"], "FID": ["A", "B"]})
    right = pd.DataFrame({"IID": ["1"], "age": [40]})
    with pytest.raises(InputError, match="Duplicate"):
        join_samples(left, right, ["age"])
