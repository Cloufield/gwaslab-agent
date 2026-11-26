import numpy as np
import pandas as pd
import pytest
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.ops.phenotype import transform_values


def test_transform_records_and_constant():
    x = pd.Series([1.0, 1.0, 3.0, np.nan], name="x")
    z, record = transform_values(x, "zscore")
    assert record["n"] == 3 and z.std(ddof=0) == pytest.approx(1)
    ranked, record = transform_values(x, "int")
    assert ranked[0] == ranked[1] < ranked[2] and np.isnan(ranked[3])
    with pytest.raises(InputError, match="Constant"):
        transform_values(x[:2], "zscore")


def test_int_keeps_missing_nullable_integer_positions():
    values = pd.Series([1, 2, pd.NA], dtype="Int64", index=[3, 3, 1])
    ranked, _ = transform_values(values, "int")
    assert np.isnan(ranked[2]) and ranked[0] == pytest.approx(-ranked[1])
