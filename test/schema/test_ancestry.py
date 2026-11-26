"""Study ancestry picks the "auto" reference panel (ARCHITECTURE goal 12)."""

import pandas as pd
import pytest

import gwaslab_agent.reference.ancestry as ref_ancestry
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.schema.ancestry import superpopulation


def _sumstats(**kwargs):
    import gwaslab_agent as gl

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
    import gwaslab_agent as gl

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


def test_ld_score_panel(monkeypatch):
    names = []
    monkeypatch.setattr(ref_ancestry, "get_path", lambda name, log=None: names.append(name) or f"/ld/{name}/")
    assert ref_ancestry.ld_score_panel("CEU") == "/ld/1kg_eur_ldscores/"
    assert ref_ancestry.ld_score_panel("EAS") == "/ld/1kg_eas_ldscores/"
    with pytest.raises(InputError, match="no 1000 Genomes LD scores for AFR"):
        ref_ancestry.ld_score_panel("AFR")
    with pytest.raises(InputError, match="need the study ancestry"):
        ref_ancestry.ld_score_panel(None)
    monkeypatch.setattr(ref_ancestry, "get_path", lambda name, log=None: False)
    with pytest.raises(InputError, match="add_local_data"):
        ref_ancestry.ld_score_panel("EUR")


def test_auto_ld_scores_on_sumstats(monkeypatch):
    monkeypatch.setattr(ref_ancestry, "get_path", lambda name, log=None: f"/ld/{name}/")
    eur, eas = _sumstats(ancestry="EUR"), _sumstats(ancestry="EAS")
    assert eur._ld_scores("auto") == "/ld/1kg_eur_ldscores/"
    assert eur._ld_scores("my_ld/") == "my_ld/" and eur._ld_scores(None) is None
    assert _sumstats()._ld_scores("auto", (eas,)) == "/ld/1kg_eas_ldscores/"  # unknown takes the other's
    with pytest.raises(InputError, match="one ancestry for all traits"):
        eur._ld_scores("auto", (eas,))


def test_explicit_mixed_ancestry_does_not_select_inferred_panel():
    ss = _sumstats(ancestry="mixed", build="38")
    ss.meta["gwaslab"]["inferred_ancestry"] = "JPT"
    with pytest.raises(InputError, match="needs the study ancestry"):
        ss._panel("auto")
