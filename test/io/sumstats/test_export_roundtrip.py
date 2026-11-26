"""save -> load round trip of the formatbook formats: alleles and statistics survive.

Losses a format has by design are listed per format and asserted as absent, so a change in
either direction shows up here.
"""
import math

import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.sumstats.sumstats import Sumstats

_DATA = pd.DataFrame({
    "SNPID": ["1:100:G:A", "1:200:C:T", "2:300:GCC:G"], "rsID": ["rs1", "rs2", "rs3"],
    "CHR": [1, 1, 2], "POS": [100, 200, 300], "EA": ["A", "T", "G"], "NEA": ["G", "C", "GCC"],
    "EAF": [0.1, 0.5, 0.2], "BETA": [0.1, -0.05, 0.3], "SE": [0.02, 0.01, 0.1],
    "P": [1e-3, 5.7e-7, 0.01], "N": [1000, 2000, 1500],
})

# format -> (significance column read back, columns the format does not store)
_FORMATS = {
    "gwaslab": ("P", set()),
    "gsf": ("P", set()),
    "ldsc": ("P", {"SE"}),  # LDSC input has Beta and P only
    "ssf": ("P", set()),
    "plink": ("P", set()),
    "metal": ("P", set()),
    "regenie": ("MLOG10P", set()),  # LOG10P only
    "saige": ("P", set()),
    "fastgwa": ("P", set()),
    "bolt_lmm": ("P", set()),
    "plink2": ("P", set()),
    "vcf": ("MLOG10P", set()),  # LP only
}


@pytest.mark.parametrize("fmt", list(_FORMATS))
def test_save_load_round_trip(tmp_path, fmt):
    significance, lost = _FORMATS[fmt]
    s = Sumstats(_DATA, build="19", verbose=False)
    path = s.save(out=str(tmp_path / "study"), fmt=fmt, verbose=False)["sumstats"]
    back = gl.load(str(path), verbose=False) if fmt == "gsf" else gl.load(str(path), fmt=fmt, verbose=False)
    data = back.data.reset_index(drop=True)

    assert len(data) == 3
    assert data["EA"].astype(str).tolist() == ["A", "T", "G"]
    assert data["NEA"].astype(str).tolist() == ["G", "C", "GCC"]
    for column in {"BETA", "SE"} - lost:
        assert data[column].astype(float).tolist() == pytest.approx(_DATA[column].tolist(), rel=1e-4)
    for column in lost:
        assert column not in data.columns
    if significance == "P":
        assert data["P"].astype(float).tolist() == pytest.approx(_DATA["P"].tolist(), rel=1e-4)
    else:
        expected = [-math.log10(p) for p in _DATA["P"]]
        assert "P" not in data.columns
        assert data["MLOG10P"].astype(float).tolist() == pytest.approx(expected, abs=1e-4)
