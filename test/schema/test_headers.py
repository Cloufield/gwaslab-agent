"""The ``schema/headers`` registry (ARCHITECTURE.md §3 `schema/headers`, §6, §8 step 19).

Self-checks of the packs and of the queries the consumers use (casts, flips, load
keywords, order, the formatbook and the generated columns page).
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.package_data import DATA_DIR
from gwaslab_agent.schema import headers as H


def test_accept_classes_widen_v4_lists():
    assert H.is_valid_dtype("POS", "int32") and H.is_valid_dtype("POS", "Int64")
    assert H.is_valid_dtype("BETA", "float32") and H.is_valid_dtype("BETA", pd.Float64Dtype())
    assert H.is_valid_dtype("SNPID", pd.StringDtype("pyarrow"))
    assert not H.is_valid_dtype("SNPID", pd.StringDtype("python"))
    assert not H.is_valid_dtype("SNPID", object)
    assert H.is_valid_dtype("DIRECTION", object) and not H.is_valid_dtype("EA", object)
    assert H.is_valid_dtype("not_a_reserved_column", object)


def test_status_accepts_only_64_bit_integers():
    """A v5 STATUS code needs 64 bits (E28); int32 would wrap it."""
    assert H.is_valid_dtype("STATUS", "Int64") and H.is_valid_dtype("STATUS", "int64")
    assert not H.is_valid_dtype("STATUS", "int32") and not H.is_valid_dtype("STATUS", "Int32")
    assert not H.is_valid_dtype("STATUS", "float64")
    assert H.is_valid_dtype("POS", "int32")


def test_study_suffix_resolves_to_base_header():
    assert H.get("BETA_2").name == "BETA" and H.study_suffix("BETA_2") == "_2"
    assert H.get("EAF_CASE_1").name == "EAF_CASE"
    assert H.get("HR_95L").name == "HR_95L" and H.study_suffix("HR_95L") == ""
    assert H.get("nonsense_3") is None


def test_shared_columns():
    assert H.shared_columns() == ("SNPID", "rsID", "CHR", "POS", "EA", "NEA")


def test_flip_plan_ops():
    plan = {c: op for c, op, _ in H.flip_plan(list(H.REGISTRY.headers))}
    assert {c for c, op in plan.items() if op == "complement"} == {
        "EAF", "NEAF", "EAF_CASE", "EAF_CONTROL", "NEAF_CASE", "NEAF_CONTROL"}
    assert {c for c, op in plan.items() if op == "swap"} == {"EA", "NEA", "EAC", "NEAC"}
    assert {"BETA", "Z", "T", "BETA_RANDOM", "Z_RANDOM", "BETA_G", "BETA_95L"} <= {
        c for c, op in plan.items() if op == "negate"}
    assert plan["OR"] == plan["HR_95U"] == "invert" and plan["DIRECTION"] == "reverse"
    assert not {"SE", "P", "MAF", "RAF", "N", "REF", "ALT"} & set(plan)


def test_flip_plan_bounds_and_suffixes():
    plan = H.flip_plan(["BETA_1", "BETA_95L_1", "BETA_95U_1", "OR_95L", "EA", "NEA", "SE"])
    assert ("BETA_95L_1", "negate", "BETA_95U_1") in plan
    assert ("BETA_95U_1", "negate", "BETA_95L_1") in plan
    assert ("BETA_1", "negate", None) in plan
    assert ("EA", "swap", "NEA") in plan
    assert ("OR_95L", "unknown", None) in plan  # lone bound: nothing to compute it from
    assert not any(c == "SE" for c, _, _ in plan)


def test_load_keywords_match_load_parameters():
    import inspect

    from gwaslab_agent.io.sumstats.load import _preformat

    params = set(inspect.signature(_preformat).parameters)
    keywords = H.load_keywords()
    assert set(keywords) <= params
    column_params = {"snpid", "rsid", "chrom", "pos", "ea", "nea", "ref", "alt", "eaf", "neaf", "maf", "n",
                     "beta", "se", "chisq", "z", "f", "t", "p", "q", "mlog10p", "test", "info", "OR",
                     "OR_95L", "OR_95U", "beta_95L", "beta_95U", "HR", "HR_95L", "HR_95U", "i2", "snpr2",
                     "phet", "dof", "ncase", "ncontrol", "neff", "direction", "status"}
    assert set(keywords) == column_params


def test_formatbook_targets_are_registered_or_passthrough():
    fb = json.loads((DATA_DIR / "formatbook.json").read_text())
    targets = {t for v in fb.values() if isinstance(v, dict) and "format_dict" in v
               for t in v["format_dict"].values() if t}
    unknown = {t for t in targets if t not in H.REGISTRY.headers and not H.is_passthrough(t)}
    assert not unknown


def test_order_by_group_then_declaration():
    cols = ["custom", "P", "BETA", "FILE", "EA", "SNPID", "CHR", "NEA", "POS", "STATUS"]
    assert H.order(cols) == ["SNPID", "CHR", "POS", "EA", "NEA", "STATUS", "BETA", "P", "FILE", "custom"]


def test_cast_frame():
    df = pd.DataFrame({"POS": [1.0, np.nan], "SNPID": ["a", "b"], "EA": ["A", "G"], "BETA": np.float32([0.1, 0.2]),
                       "custom": ["x", "y"], "P": ["bad", "0.1"]})
    out, changes = H.cast_frame(df)
    assert out["POS"].dtype == "Int64" and out["SNPID"].dtype == pd.StringDtype("pyarrow")
    assert isinstance(out["EA"].dtype, pd.CategoricalDtype)
    assert out["BETA"].dtype == np.float32  # valid as read
    assert "custom" not in changes and changes["P"].endswith("failed")


@pytest.mark.parametrize("bad, message", [
    ({"X": {"kind": "nope", "group": "key"}}, "unknown kind"),
    ({"X": {"kind": "count", "group": "nope"}}, "unknown group"),
    ({"BETA": {"kind": "count", "group": "key"}}, "already registered"),
    ({"X": {"kind": "count", "group": "sample", "keyword": "beta"}}, "keyword"),
    ({"X": {"kind": "count", "group": "sample", "pair": "N"}}, "point back"),
    ({"X": {"kind": "count", "group": "sample", "dtype": "category"}}, "accept"),
    ({"X": {"kind": "real", "group": "effect", "bound": ["BETA", "lower"]}}, "flips like"),
])
def test_register_rejects_contradictions(bad, message):
    reg = H.Registry(json.loads((H.HEADER_DIR / "kinds.json").read_text()))
    reg.add_pack("core", json.loads((H.HEADER_DIR / "core.json").read_text())["headers"])
    with pytest.raises(H.HeaderError, match=message):
        reg.add_pack("ext", bad)
    assert "X" not in reg.headers


def test_heterogeneity_q_is_not_the_fdr_q():
    """Cochran's Q (unbounded) is Q_HET; Q is the FDR q value in [0, 1]."""
    assert H.get("Q_HET").kind.name == "stat_unsigned" and H.sanity_range("Q_HET")[1] == float("inf")
    assert H.sanity_range("Q") == (0, 1)
    fb = json.loads((DATA_DIR / "formatbook.json").read_text())
    for fmt in ("gwaslab", "auto"):
        assert fb[fmt]["format_dict"].get("Q") in (None, "Q_HET"), fmt


def test_columns_page_lists_every_header():
    from gwaslab_agent_cli.columns_page import render_columns_page

    page = render_columns_page()
    rows = {cells[1].strip(" `"): cells for line in page.splitlines() if line.startswith("| `")
            for cells in [line.split("|")]}
    assert set(H.REGISTRY.headers) <= rows.keys()
    assert all(rows[name][3].strip() not in {"", "—"} for name in H.REGISTRY.headers)
    assert "from `BETA_95U`, negated" in rows["BETA_95L"][7]
    assert "**Deprecated.** Use `I2_HET`." in rows["I2"][2]
    assert "Input (`tensorqtl_cis_nominal_interaction`)" in rows["BETA_G"][3]
    assert "qc.md#qcfill_data" in rows["P_MANTISSA"][3]
    assert "`status=`" in rows["STATUS"][4] and "`Int64`" in rows["STATUS"][5]
