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


def test_multi_auto_panels(monkeypatch):
    import gwaslab as gl

    monkeypatch.setattr(ref_ancestry, "get_path", lambda name, log=None: f"/ref/{name}.vcf.gz")
    eas, eur = _sumstats(ancestry="EAS", build="19"), _sumstats(ancestry="EUR", build="19")
    same = gl.SumstatsMulti([eas, _sumstats(ancestry="JPT", build="19")], verbose=False)
    assert same._panel("auto") == "/ref/1kg_eas_hg19.vcf.gz"
    assert same._panel("x.vcf.gz") == "x.vcf.gz"
    mixed = gl.SumstatsMulti([eas, eur], verbose=False)
    with pytest.raises(InputError, match="one reference panel for all studies"):
        mixed._panel("auto")
    # per study: "auto" for all, or an "auto" entry next to a path
    assert mixed._panels(["auto"]) == ["/ref/1kg_eas_hg19.vcf.gz", "/ref/1kg_eur_hg19.vcf.gz"]
    assert mixed._panels(["own.vcf.gz", "auto"]) == ["own.vcf.gz", "/ref/1kg_eur_hg19.vcf.gz"]
    assert mixed._panels(["one.vcf.gz"]) == ["one.vcf.gz"]
    assert mixed._panels(None) is None
