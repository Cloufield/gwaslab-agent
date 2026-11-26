"""Prepare steps of the standalone plots (§8 step 8b.2 group C): values only, no drawing."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2, false_discovery_control

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.viz.prepare.compare import af_points, daf_table, fit_line, heterogeneity
from gwaslab_agent.viz.prepare.effect import MAX_VARIANTS, effect_rows
from gwaslab_agent.viz.prepare.forest import SUMMARY_LABEL, Z975, fixed_effect, forest_rows
from gwaslab_agent.viz.prepare.gwheatmap import gwheatmap_points
from gwaslab_agent.viz.prepare.power import power_curves, power_x_curves, swept
from gwaslab_agent.viz.prepare.rg import adjust_p, cell_size, rg_cells
from gwaslab_agent.viz.prepare.sankey import P_CATEGORY_ORDER as _P_ORDER, prepare_sankey_data
from gwaslab_agent.viz.prepare.manhattan import highlight_groups
from gwaslab_agent.viz.prepare.trumpet import trumpet_points


# --------------------------------------------------------------------------- forest

def test_fixed_effect_inverse_variance():
    r = fixed_effect([0.1, 0.3], [0.1, 0.1])
    assert r["BETA"] == pytest.approx(0.2)
    assert r["SE"] == pytest.approx(0.1 / np.sqrt(2))
    assert r["Q"] == pytest.approx(2.0)
    assert r["Q_P"] == pytest.approx(chi2.sf(2.0, 1))
    assert r["I2"] == pytest.approx(50.0)


def test_fixed_effect_three_studies_closed_form():
    # weights 1/se^2 = 100, 25, 400 -> beta = (10 + 5 - 4) / 525, se = 1/sqrt(525)
    beta, se = [0.1, 0.2, -0.01], [0.1, 0.2, 0.05]
    r = fixed_effect(beta, se)
    b = 11.0 / 525.0
    q = 100 * (0.1 - b) ** 2 + 25 * (0.2 - b) ** 2 + 400 * (-0.01 - b) ** 2
    assert r["BETA"] == pytest.approx(b, rel=1e-12)
    assert r["SE"] == pytest.approx(1 / np.sqrt(525.0), rel=1e-12)
    assert r["Q"] == pytest.approx(q, rel=1e-12) and r["Q_DF"] == 2
    assert r["Q_P"] == pytest.approx(chi2.sf(q, 2), rel=1e-12)
    assert r["I2"] == pytest.approx(max(0.0, (q - 2) / q * 100), rel=1e-12)


def test_forest_rows_drop_bad_se_and_na_group():
    df = pd.DataFrame({"s": list("abcde"), "beta": [0.1, 0.2, 0.3, 0.4, np.inf],
                       "se": [0.1, -0.1, 0.0, 0.2, 0.1], "g": ["x", "x", "x", None, "x"]})
    rows = forest_rows(df, study_col="s", group_col="g")
    assert rows.loc[~rows["SUMMARY"], "LABEL"].tolist() == ["a", "d"]
    assert rows["GROUP"].tolist() == ["x", "x", "NA", "NA"]
    summ = rows.loc[rows["SUMMARY"]].set_index("GROUP")
    assert summ.loc["x", "BETA"] == pytest.approx(0.1) and summ.loc["NA", "SE"] == pytest.approx(0.2)
    assert np.isfinite(rows["CI_L"]).all()
    with pytest.raises(InputError, match="positive standard error"):
        forest_rows(df.iloc[[1, 2]], study_col="s")


def test_forest_rows_groups_and_summary():
    df = pd.DataFrame({"s": list("abcd"), "beta": [0.1, 0.2, np.nan, 0.4], "se": [0.1, 0.1, 0.1, 0.2],
                       "g": ["x", "x", "y", "y"]})
    rows = forest_rows(df, study_col="s", group_col="g")
    assert list(rows["GROUP"].unique()) == ["x", "y"]
    assert "c" not in set(rows["LABEL"])  # missing effect dropped
    summ = rows.loc[rows["SUMMARY"]]
    assert list(summ["LABEL"]) == [SUMMARY_LABEL] * 2
    first = rows.iloc[0]
    assert first["CI_L"] == pytest.approx(first["BETA"] - Z975 * first["SE"])
    assert rows.loc[~rows["SUMMARY"] & (rows["GROUP"] == "x"), "WEIGHT"].max() == pytest.approx(1.0)


def test_forest_rows_missing_column():
    with pytest.raises(InputError, match="no column"):
        forest_rows(pd.DataFrame({"s": ["a"]}), study_col="s")


# --------------------------------------------------------------------------- power

def test_swept_one_quantity():
    name, fixed = swept({"power": [0.8], "n": [100, 200]})
    assert name == "n" and fixed == {"power": 0.8}
    with pytest.raises(UsageError):
        swept({"power": [0.5, 0.8], "n": [100, 200]})


def test_power_curves_monotone_in_n():
    c = power_curves(binary=False, values={"power": [0.8], "sig_level": [5e-8], "n": [1000, 10000]}, n_grid=50)
    assert c.attrs["swept"] == "n"
    at = c.loc[(c["MAF"] - 0.1).abs() < 0.02].groupby("CURVE")["BETA"].mean()
    assert at[10000] < at[1000]  # larger samples detect smaller effects


def test_power_x_curves_range_and_power():
    c = power_x_curves(binary=False, x="n", values={"maf": [0.3], "beta": [0.1], "sig_level": [5e-8]},
                       x_range=(10, 1e5), n_points=30)
    assert c["X"].min() == pytest.approx(10) and c["X"].max() == pytest.approx(1e5)
    assert c["POWER"].between(0, 1).all()
    assert c["POWER"].iloc[-1] > c["POWER"].iloc[0]


# --------------------------------------------------------------------------- rg

def test_adjust_p_keeps_nan():
    p = pd.Series([0.01, np.nan, 0.04])
    assert np.isnan(adjust_p(p, "fdr")[1])
    np.testing.assert_allclose(adjust_p(p, "fdr")[[0, 2]], false_discovery_control([0.01, 0.04]))
    np.testing.assert_allclose(adjust_p(p, "bonferroni")[[0, 2]], [0.02, 0.08])
    with pytest.raises(InputError):
        adjust_p(p, "holm")


def test_cell_size():
    assert cell_size(0.01, 0.05) == 1.0
    assert cell_size(np.nan, 0.05) == 1.0
    assert cell_size(0.5, 0.05) == pytest.approx(np.log10(2) / -np.log10(0.05))
    assert cell_size(0.99, 0.05) == 0.1  # floor


def test_rg_cells_matrix_and_stars():
    t = pd.DataFrame({"p1": ["A", "A", "B"], "p2": ["B", "C", "C"], "rg": [0.5, -1.4, 0.2],
                      "p": [1e-6, 0.03, 0.5]})
    cells = rg_cells(t, sig_level=0.05)
    assert len(cells) == 4  # rows: p1 traits (A, B); columns: p2 traits (B, C)
    ab = cells.set_index(["ROW_TRAIT", "COL_TRAIT"])
    assert ab.loc[("A", "B"), "STARS"] == "***"
    assert ab.loc[("A", "C"), "RG"] == -1.0  # clipped
    assert ab.loc[("A", "C"), "STARS"] == "**"  # 0.03 * 3 > 0.05, BH 0.045 < 0.05
    assert ab.loc[("B", "C"), "STARS"] == ""
    assert ab.loc[("B", "B"), "RG"] == 1.0
    assert cells.loc[(cells["ROW_TRAIT"] == "A"), "y"].iloc[0] == 1  # first trait at the top


def test_rg_cells_order_and_orientation():
    t = pd.DataFrame({"p1": ["A", "C"], "p2": ["B", "A"], "rg": [0.5, 0.3], "p": [0.01, 0.02]})
    cells = rg_cells(t, order=["C", "B", "A", "Z"])
    assert list(dict.fromkeys(cells["ROW_TRAIT"])) == ["C", "B", "A"]  # order: both axes, square
    assert list(dict.fromkeys(cells["COL_TRAIT"])) == ["C", "B", "A"]
    ab = cells.set_index(["ROW_TRAIT", "COL_TRAIT"])
    assert ab.loc[("C", "A"), "RG"] == pytest.approx(0.3)
    assert ab.loc[("A", "C"), "RG"] == pytest.approx(0.3)
    assert np.isnan(ab.loc[("C", "B"), "RG"])  # pair not tested
    assert ab.loc[("C", "A"), "TRIANGLE"] == "upper" and ab.loc[("A", "C"), "TRIANGLE"] == "lower"
    assert ab.loc[("B", "B"), "TRIANGLE"] == "diagonal"


def test_rg_cells_star_rules():
    t = pd.DataFrame({"p1": ["A", "A", "B"], "p2": ["B", "C", "C"], "rg": [0.5, 0.1, 0.2],
                      "p": [1e-6, 0.03, 0.5]})
    ab = rg_cells(t, stars=["bonferroni"]).set_index(["ROW_TRAIT", "COL_TRAIT"])
    assert ab.loc[("A", "B"), "STARS"] == "*" and ab.loc[("A", "C"), "STARS"] == ""
    ab = rg_cells(t, stars=[]).set_index(["ROW_TRAIT", "COL_TRAIT"])
    assert ab.loc[("A", "B"), "STARS"] == ""
    with pytest.raises(InputError):
        rg_cells(t, stars=["holm"])


def test_rg_cells_missing_columns():
    with pytest.raises(InputError):
        rg_cells(pd.DataFrame({"p1": ["A"], "p2": ["B"]}))


# --------------------------------------------------------------------------- compare

def test_fit_line():
    x = np.arange(10.0)
    f = fit_line(x, 2 * x + 1)
    assert f["slope"] == pytest.approx(2) and f["intercept"] == pytest.approx(1) and f["n"] == 10
    assert np.isnan(fit_line([1, 2], [1, 2])["slope"])


def test_heterogeneity_nan_rows_excluded_from_fdr():
    b1 = np.array([0.1, 0.2, 0.3, 0.5])
    s1 = np.array([0.05, 0.05, 0.05, 0.05])
    b2 = np.array([0.1, np.nan, 0.1, 0.1])
    s2 = np.array([0.05, 0.05, 0.05, 0.05])
    h = heterogeneity(b1, s1, b2, s2, test="fdr")
    assert np.isnan(h["P_HET"][1]) and np.isnan(h["Q"][1])
    ok = [0, 2, 3]
    np.testing.assert_allclose(h["P_HET"][ok], false_discovery_control(h["P_HET_RAW"][ok]))
    q = (b1 - b2) ** 2 / (s1 ** 2 + s2 ** 2)
    np.testing.assert_allclose(h["Q"][ok], q[ok], atol=1e-12)
    hb = heterogeneity(b1, s1, b2, s2, test="bonferroni")
    np.testing.assert_allclose(hb["P_HET"][ok], np.minimum(hb["P_HET_RAW"][ok] * 3, 1))


def test_heterogeneity_all_missing():
    h = heterogeneity([np.nan], [0.1], [0.1], [0.1], test="fdr")
    assert h["P_HET"].isna().all()


def test_af_points_and_daf_table():
    d = pd.DataFrame({"EAF": [0.1, 0.5, 0.9], "DAF": [0.0, 0.3, -0.05]})
    t = daf_table(d)
    np.testing.assert_allclose(t["RAF"], [0.1, 0.2, 0.95])
    pts = af_points(t, x="RAF", y="EAF", threshold=0.2)
    assert list(pts["OUTLIER"]) == [False, True, False]


# --------------------------------------------------------------------------- effect

def test_effect_rows_blocks():
    d = pd.DataFrame({"SNPID": ["b", "a", "a"], "STUDY": ["s1", "s2", "s1"], "CHR": [2, 1, 1],
                      "POS": [5, 1, 1], "BETA": [0.1, 0.2, 0.3], "SE": [0.01] * 3})
    r = effect_rows(d, label="SNPID", hue="STUDY", gap=1)
    assert list(r["SNPID"]) == ["a", "a", "b"]
    assert list(r["Y"]) == [0, -1, -3]
    assert r.loc[r["SNPID"] == "a", "BLOCK_Y"].iloc[0] == pytest.approx(-0.5)


def test_effect_rows_too_many():
    d = pd.DataFrame({"SNPID": [str(i) for i in range(MAX_VARIANTS + 1)], "BETA": 0.1, "SE": 0.01})
    with pytest.raises(InputError, match="too many"):
        effect_rows(d, label="SNPID")


# --------------------------------------------------------------------------- sankey

def test_sankey_link_totals_match_rows():
    rng = np.random.default_rng(0)
    df = pd.DataFrame({"EAF": rng.uniform(0.001, 0.5, 200), "P": 10 ** -rng.uniform(1, 12, 200)})
    nodes, links, bands, names, work = prepare_sankey_data(df, columns=["MAF", "P"])
    assert names == ["MAF", "P"]
    assert links["value"].sum() == pytest.approx(len(work))
    assert {"node_id", "y0", "y1"} <= set(nodes.columns)


# --------------------------------------------------------------------------- trumpet

def test_trumpet_points_minor_allele():
    d = pd.DataFrame({"EAF": [0.2, 0.8, 0.5], "BETA": [0.1, 0.1, 0.1], "MLOG10P": [9, 9, 1]})
    t = trumpet_points(d, sig_level=5e-8)
    assert list(t["MAF"]) == pytest.approx([0.2, 0.2])
    assert list(t["BETA_MINOR"]) == [0.1, -0.1]


def test_highlight_groups_window():
    d = pd.DataFrame({"SNPID": ["a", "b", "c"], "CHR": [1, 1, 2], "POS": [100, 50_000, 100]})
    g = highlight_groups(d, ["a"], window_kb=100)
    assert list(g) == [0, 0, -1]
    assert list(highlight_groups(d, None, 100)) == [-1, -1, -1]


# --------------------------------------------------------------------------- gwheatmap

def test_gwheatmap_points_shared_offsets():
    d = pd.DataFrame({"CHR": [1, 2], "POS": [100, 200], "REF_CHR": [2, 2], "REF_START": [300, 50],
                      "CIS/TRANS": ["Trans", "Cis"], "MLOG10P": [10, 20]})
    pts, offsets = gwheatmap_points(d)
    assert pts["X"].iloc[1] == 200 + offsets[2]
    assert pts["Y"].iloc[0] == 300 + offsets[2]
    assert offsets[2] > offsets[1]


def test_gwheatmap_points_hint():
    with pytest.raises(InputError) as e:
        gwheatmap_points(pd.DataFrame({"CHR": [1], "POS": [1]}))
    assert e.value.hint_op == "ops.check_cis"


def test_sankey_p_preset_prefers_mlog10p():
    df = pd.DataFrame({"EAF": [0.2, 0.2, 0.2], "P": [0.5, 0.5, 0.5], "MLOG10P": [400.0, 6.0, 1.0]})
    *_, work = prepare_sankey_data(df, columns=["MAF", "P"])
    assert list(work["_stage_1"]) == [_P_ORDER[0], _P_ORDER[1], _P_ORDER[2]]
    *_, work = prepare_sankey_data(df.drop(columns="MLOG10P"), columns=["MAF", "P"])
    assert set(work["_stage_1"]) == {_P_ORDER[2]}


@pytest.mark.parametrize("order,expect", [("position", ["b", "a", "d", "c"]), ("given", ["d", "a", "c", "b"]),
                                          ("effect", ["b", "c", "d", "a"]), ("p", ["b", "c", "a", "d"])])
def test_effect_rows_order(order, expect):
    d = pd.DataFrame({"SNPID": ["a", "b", "c", "d"], "CHR": [1, 1, 2, 2], "POS": [5, 1, 3, 2],
                      "BETA": [0.1, -0.5, 0.3, 0.2], "SE": [0.1] * 4, "P": [1e-3, 1e-9, 1e-5, 1e-2]})
    r = effect_rows(d, label="SNPID", order=order, ids=["d", "1:5", "c", "b"])
    assert list(r.sort_values("Y", ascending=False)["SNPID"]) == expect
    assert r.attrs["headings"] == []


def test_effect_rows_groups_and_errors():
    d = pd.DataFrame({"SNPID": ["a", "b", "c", "d"], "BETA": [0.1, -0.5, 0.3, 0.2], "SE": [0.1] * 4,
                      "G": ["x", "y", "x", "y"]})
    r = effect_rows(d, label="SNPID", order="effect", group="G", gap=1)
    # groups in the order of their first variant (b: y), largest |BETA| first within each
    assert list(r["SNPID"]) == ["b", "d", "c", "a"]
    assert r.attrs["headings"] == [("y", 0.0), ("x", -5.0)]
    assert list(r["Y"]) == [-1.0, -3.0, -6.0, -8.0]
    with pytest.raises(UsageError, match="given"):
        effect_rows(d, label="SNPID", order="given")
    with pytest.raises(UsageError, match="order"):
        effect_rows(d, label="SNPID", order="size")
    with pytest.raises(InputError, match="P or MLOG10P"):
        effect_rows(d, label="SNPID", order="p")
    with pytest.raises(InputError, match="GENE"):
        effect_rows(d, label="SNPID", group="GENE")


def test_trumpet_points_threshold_inclusive():
    # P == sig_level is drawn (P <= sig_level); P alone works without MLOG10P
    d = pd.DataFrame({"EAF": [0.2, 0.3, 0.4], "BETA": [0.1, 0.2, 0.3], "P": [5e-8, 5.0000001e-8, 1e-9]})
    assert trumpet_points(d, sig_level=5e-8)["BETA"].tolist() == [0.1, 0.3]
    m = d.assign(MLOG10P=-np.log10(d["P"])).drop(columns="P")
    assert trumpet_points(m, sig_level=5e-8)["BETA"].tolist() == [0.1, 0.3]
