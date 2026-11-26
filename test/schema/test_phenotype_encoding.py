import pandas as pd
import pytest
from gwaslab_agent import Phenotype
from gwaslab_agent.common.errors import InputError


def test_binary_string_codes():
    frame = pd.DataFrame({"IID": ["1", "2", "3"], "case": ["yes", "no", "unknown"]})
    ph = Phenotype(
        frame, traits={"case": "binary"}, binary_labels={"case": ("no", "yes")}, missing={"case": ["unknown"]}
    )
    assert ph.data.case.iloc[:2].tolist() == [1, 0]
    assert pd.isna(ph.data.case.iloc[2])
    with pytest.raises(InputError, match="labels"):
        Phenotype(frame, traits={"case": "binary"})
