"""SumstatsMulti.plot_compare_effect and its table (gwaslab_agent.viz.prepare.compare)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest
from matplotlib.figure import Figure
from scipy.stats import false_discovery_control, norm

import gwaslab_agent as gl
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.viz.prepare.compare import compare_effect_table


def _study(seed: int, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    pos = 1_000_000 + np.arange(n) * 20_000
    df = pd.DataFrame({
        "SNPID": [f"1:{p}_A_G" for p in pos],
        "CHR": 1,
        "POS": pos,
        "EA": "A",
        "NEA": "G",
        "EAF": rng.uniform(0.05, 0.95, n),
        "BETA": rng.normal(0, 0.02, n),
        "SE": np.full(n, 0.01),
    })
    # three strong signals 2 Mb apart
    for i in range(0, n, 100):
        df.loc[i, "BETA"] = 0.2 + 0.01 * i / 100
    df["MLOG10P"] = -np.log10(2 * norm.sf(np.abs(df["BETA"] / df["SE"])) + 1e-300)
    return df


@pytest.fixture
def pair():
    d1 = _study(1)
    d2 = _study(2)
    # the top lead of study 1 is missing from study 2
    d2 = d2.loc[d2["SNPID"] != d1.loc[d1["MLOG10P"].idxmax(), "SNPID"]].reset_index(drop=True)
    return d1, d2


@pytest.mark.parametrize("allele_dtype", ["object", "category"])
def test_table_aligns_flipped_alleles(allele_dtype):
    d1 = _study(1)
    d2 = d1.copy()
    d2[["EA", "NEA"]] = d2[["NEA", "EA"]].to_numpy()
    d2["BETA"] = -d2["BETA"]
    d2["EAF"] = 1 - d2["EAF"]
    d1, d2 = (df.astype({"EA": allele_dtype, "NEA": allele_dtype}) for df in (d1, d2))
    t = compare_effect_table(d1, d2, sig_level=5e-8)
    assert len(t) > 0
    np.testing.assert_allclose(t["BETA_1"], t["BETA_2"])
    np.testing.assert_allclose(t["EAF_1"], t["EAF_2"])
    assert (t["EA"] == "A").all()
    assert (t["SIG"] == 3).all()


def test_table_keeps_lead_missing_in_one_study(pair):
    d1, d2 = pair
    t = compare_effect_table(d1, d2, sig_level=5e-8)
    missing = t["BETA_2"].isna()
    assert missing.sum() == 1
    assert t.loc[missing, "SIG"].iloc[0] == 1


def test_fdr_with_missing_lead_does_not_crash(pair):
    """Regression: NaN P_HET of a lead missing in one study broke false_discovery_control."""
    d1, d2 = pair
    t = compare_effect_table(d1, d2, sig_level=5e-8, het_test="fdr")
    missing = t["BETA_2"].isna()
    assert t.loc[missing, "P_HET"].isna().all()
    ok = ~missing
    assert t.loc[ok, "P_HET"].notna().all()
    np.testing.assert_allclose(t.loc[ok, "P_HET"], false_discovery_control(t.loc[ok, "P_HET_RAW"].to_numpy()))


def test_bonferroni_counts_testable_rows_only(pair):
    d1, d2 = pair
    t = compare_effect_table(d1, d2, sig_level=5e-8, het_test="bonferroni")
    ok = t["P_HET_RAW"].notna()
    np.testing.assert_allclose(t.loc[ok, "P_HET"], np.minimum(t.loc[ok, "P_HET_RAW"] * ok.sum(), 1))


def test_variants_override_leads(pair):
    d1, d2 = pair
    ids = list(d2["SNPID"].iloc[[3, 7]])
    t = compare_effect_table(d1, d2, variants=ids)
    assert list(t["SNPID"]) == ids


def test_unknown_het_test_raises(pair):
    with pytest.raises(UsageError):
        compare_effect_table(*pair, het_test="is_q")


@pytest.mark.parametrize("het_test", ["none", "q", "fdr", "bonferroni"])
def test_plot_compare_effect_op(pair, het_test, tmp_path):
    d1, d2 = pair
    m = gl.SumstatsMulti([gl.Sumstats(d1, fmt="gwaslab", verbose=False),
                          gl.Sumstats(d2, fmt="gwaslab", verbose=False)], verbose=False)
    out = tmp_path / "cmp.png"
    fig = m.plot_compare_effect(het_test=het_test, anno="SNPID", out=out, verbose=False)
    assert isinstance(fig, Figure)
    assert out.exists()


def _boundary_pair(use_p: bool):
    d = pd.DataFrame({"SNPID": ["a", "b", "c"], "CHR": [1, 2, 3], "POS": [100, 100, 100], "EA": ["A", "C", "G"],
                      "NEA": ["G", "T", "A"], "BETA": [0.1, 0.2, 0.3], "SE": [0.01] * 3,
                      "P": [5e-8, 5.0000001e-8, 1e-3]})
    if not use_p:
        d["MLOG10P"] = -np.log10(d["P"])
        d = d.drop(columns="P")
    return d, d.copy()


@pytest.mark.parametrize("use_p", [True, False])
def test_sig_category_at_threshold_is_significant(use_p):
    # P == sig_level counts as significant (P <= sig_level), as in ops.get_lead
    d1, d2 = _boundary_pair(use_p)
    t = compare_effect_table(d1, d2, sig_level=5e-8, variants=["a", "b", "c"])
    assert dict(zip(t["SNPID"], t["SIG"])) == {"a": 3, "b": 0, "c": 0}


def test_case_mismatch_drop_is_logged():
    from gwaslab_agent.common.log import Log

    d1, d2 = _boundary_pair(True)
    d2["EA"], d2["NEA"] = ["a", "C", "G"], ["g", "T", "A"]
    log = Log(verbose=False)
    t = compare_effect_table(d1, d2, sig_level=5e-8, variants=["a", "b", "c"], log=log)
    assert t["SNPID"].tolist() == ["b", "c"]
    assert "Dropping 1 variants whose alleles differ" in log.log_text
    assert "1 of them differ only in letter case" in log.log_text


def test_legend_title_uses_le(pair):
    from matplotlib.text import Text

    from gwaslab_agent.viz.plots.compare_effect import plot_compare_effect

    d1, d2 = pair
    fig = plot_compare_effect(compare_effect_table(d1, d2, sig_level=5e-8), sig_level=5e-8)
    texts = {t.get_text() for t in fig.findobj(Text)}
    assert any(t.startswith("P ≤ ") and t.endswith(" in") for t in texts), texts
    assert not any(t.startswith("P < ") for t in texts)
