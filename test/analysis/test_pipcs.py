"""Fine-mapping result loading joins coordinates through the analysis layer."""

import pandas as pd

from gwaslab.analysis.pipcs import _read_pipcs
from gwaslab.common.log import Log


def test_read_pipcs_merges_study_coordinates(tmp_path):
    path = tmp_path / "locus.csv"
    path.write_text("SNPID,variable_prob,cs,variable\na,0.95,1,4\n")
    study = pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [23]})
    result = _read_pipcs(study, prefix=str(path), study="trait", log=Log(verbose=False))
    assert result.loc[0, ["CHR", "POS", "PIP", "CREDIBLE_SET_INDEX", "N_SNP", "STUDY"]].tolist() == [
        1, 23, 0.95, 1, 4, "trait",
    ]
