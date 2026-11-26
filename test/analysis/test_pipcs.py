"""Fine-mapping result loading joins coordinates through the analysis layer."""

import pandas as pd

from gwaslab_agent.analysis.pipcs import _read_pipcs
from gwaslab_agent.common.log import Log


def test_read_pipcs_merges_study_coordinates(tmp_path):
    path = tmp_path / "locus.csv"
    path.write_text("SNPID,variable_prob,cs,variable\na,0.95,1,4\n")
    study = pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [23]})
    result = _read_pipcs(study, prefix=str(path), study="trait", log=Log(verbose=False))
    assert result.loc[0, ["CHR", "POS", "PIP", "CREDIBLE_SET_INDEX", "N_SNP", "STUDY"]].tolist() == [
        1, 23, 0.95, 1, 4, "trait",
    ]


def test_read_pipcs_group_without_pip_raises(tmp_path):
    import pytest

    from gwaslab_agent.common.errors import InputError

    path = tmp_path / "locus.csv"
    path.write_text("SNPID,CHR,POS,cs,S1,S2\na,1,23,1,0.9,0.1\n")
    with pytest.raises(InputError, match="group G1 has no PIP"):
        _read_pipcs(pd.DataFrame({"SNPID": ["a"], "CHR": [1], "POS": [23]}), prefix=str(path), group="G1",
                    studie_names=["S1", "S2"], log=Log(verbose=False))
