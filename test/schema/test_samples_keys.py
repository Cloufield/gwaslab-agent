import pandas as pd
import pytest
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.samples import canonical_ids, sample_keys


def test_family_key():
    frame = canonical_ids(pd.DataFrame({"#FID": ["a", "b"], "#IID": ["1", "1"]}))
    assert sample_keys(frame) == ["FID", "IID"]
    with pytest.raises(InputError, match="duplicate"):
        sample_keys(frame[["IID"]])
