import pandas as pd
import pytest
from gwaslab.common.errors import InputError
from gwaslab.schema.samples import canonical_ids, sample_keys


def test_family_key():
    frame = canonical_ids(pd.DataFrame({"#FID": ["a", "b"], "#IID": ["1", "1"]}))
    assert sample_keys(frame) == ["FID", "IID"]
    with pytest.raises(InputError, match="duplicate"):
        sample_keys(frame[["IID"]])
