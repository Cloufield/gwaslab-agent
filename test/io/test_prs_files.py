import numpy as np
import pytest

import gwaslab_agent as gl
from gwaslab_agent.common.errors import InputError


def test_score_denominator_and_sample_keys(tmp_path):
    a, b = [tmp_path / f"{i}.sscore" for i in (1, 2)]
    header = "#FID IID ALLELE_CT DENOM SCORE1_SUM SCORE1_AVG\n"
    a.write_text(header + "01 001 2 4 8 2\n02 001 2 2 4 2\n02 NA 0 0 0 NA\n")
    b.write_text(header + "02 NA 0 0 0 NA\n02 001 4 5 1 .2\n01 001 2 6 2 .333333\n")
    df = gl.read_prs(a, chromosomes=[b]).set_index(["#FID", "IID"])
    assert df.loc["01", "001"]["SCORE1_AVG_recal"] == 1
    assert df.loc["02", "001"]["SCORE1_AVG_recal"] == pytest.approx(5/7)
    assert np.isnan(df.loc["02", "NA"]["SCORE1_AVG_recal"])
    b.write_text(header + "02 001 4 5 1 .2\n")
    with pytest.raises(InputError, match="matching sample IDs"):
        gl.read_prs(a, chromosomes=[b])


def test_profile_and_average_only(tmp_path):
    p = tmp_path / "x.profile"
    p.write_text("FID IID CNT SCORE\n1 001 4 .75\n")
    profile = gl.io.read_prs(p)
    assert profile.iloc[0]["SCORE1_AVG"] == .75 and "SCORE1_SUM" not in profile
    assert gl.read_prs(p, profile_no_mean_imputation=True).iloc[0]["SCORE1_SUM"] == 3
    a = tmp_path / "a.sscore"
    a.write_text("#IID ALLELE_CT HEIGHT_AVG\n001 2 2.5\n")
    assert gl.read_prs(a).iloc[0]["HEIGHT_AVG"] == 2.5
    b = tmp_path / "b.sscore"
    b.write_bytes(a.read_bytes())
    with pytest.raises(InputError, match="DENOM"):
        gl.read_prs(a, chromosomes=[b])



def test_profile_phenotype_missing_code(tmp_path):
    path = tmp_path / "target.profile"
    path.write_text("FID IID PHENO CNT SCORESUM\n0 001 -9 2 -9\n0 002 -1 2 0\n")
    frame = gl.read_prs(path)
    assert np.isnan(frame.loc[0, "PHENO"]) and frame.loc[0, "SCORE1_SUM"] == -9
    assert frame.loc[1, "PHENO"] == -1
    frame = gl.read_prs(path, profile_missing_phenotype="-1")
    assert frame.loc[0, "PHENO"] == -9 and np.isnan(frame.loc[1, "PHENO"])
