import pandas as pd
from gwaslab_agent import Phenotype


def test_qc_positions_and_rates():
    frame = pd.DataFrame({"IID": ["a", "b", "a", None], "v": [1, 2, 3, 4]})
    issues = Phenotype.check_ids(frame)
    assert issues.ROW.tolist() == [1, 3, 4]
    assert issues.ISSUE.tolist() == ["duplicate", "duplicate", "missing"]
    ph = Phenotype(frame.iloc[:2], traits={"v": "quantitative"}, missing={"v": [2]})
    assert ph.qc().MISSING_RATE.tolist() == [0.5]


def test_range_flags_keep_keys_and_boundaries():
    ph = Phenotype(
        pd.DataFrame({"IID": list("abcde"), "x": [1, 2, 3, 4, None]}), traits={"x": "quantitative"}
    )
    flags = ph.outliers({"x": (2, 3)})
    assert flags.IID.tolist() == ["a", "d"] and flags.VALUE.tolist() == [1, 4]
    assert len(ph.data) == 5
