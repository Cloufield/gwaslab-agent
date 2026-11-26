import pandas as pd
from gwaslab_agent.io.samples import eigenvector_table, sample_table


def test_eigenvec_header_and_literal_ids(tmp_path):
    p = tmp_path / "p.eigenvec"
    p.write_text("#FID IID PC1\n00 001 0.3\n00 NA -0.2\n")
    assert eigenvector_table(p).IID.tolist() == ["001", "NA"]
    assert sample_table(pd.DataFrame({"IID": ["09"]})).IID.iloc[0] == "09"
