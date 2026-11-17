"""Study ancestry picks the "auto" reference panel (ARCHITECTURE goal 12)."""

import pandas as pd
import pytest

import gwaslab.reference.ancestry as ref_ancestry
from gwaslab.common.errors import InputError
from gwaslab.schema.ancestry import superpopulation


def _sumstats(**kwargs):
    import gwaslab as gl

    df = pd.DataFrame({"SNPID": ["1:100"], "CHR": [1], "POS": [100], "EA": ["A"], "NEA": ["G"], "P": [0.5]})
    return gl.Sumstats(df, fmt="gwaslab", verbose=False, **kwargs)


def test_superpopulation():
    assert superpopulation("eas") == "EAS"
    assert superpopulation("JPT") == "EAS"
    assert superpopulation("Unknown") is None
    assert superpopulation(None) is None


def test_declared_ancestry_wins_over_inferred():
    ss = _sumstats(ancestry="EUR")
    assert ss.ancestry == "EUR"
    ss.meta["gwaslab"]["ancestry"] = "Unknown"
    ss.meta["gwaslab"]["inferred_ancestry"] = "CHB"
    assert ss.ancestry == "EAS"
    assert _sumstats().ancestry is None


def test_auto_panel(monkeypatch):
    calls = []
    monkeypatch.setattr(ref_ancestry, "get_path", lambda name, log=None: calls.append(name) or f"/ref/{name}.vcf.gz")
    ss = _sumstats(ancestry="SAS", build="38")
    assert ss._panel("auto") == "/ref/1kg_sas_hg38.vcf.gz"
    assert ss._panel("my.vcf.gz") == "my.vcf.gz"
    assert calls == ["1kg_sas_hg38"]


def test_auto_panel_needs_ancestry_and_build():
    with pytest.raises(InputError, match="needs the study ancestry"):
        _sumstats(build="19")._panel("auto")
    with pytest.raises(InputError, match="needs build 19 or 38"):
        _sumstats(ancestry="EAS")._panel("auto")
