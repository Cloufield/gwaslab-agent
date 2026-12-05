"""QC report checks (``gwaslab_agent.sumstats.report_checks``) on small tables with known answers."""

import json

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from gwaslab_agent.sumstats.report_checks import qc_checks, report_record, verdict

META_38 = {"gwaslab": {"genome_build": "38"}}


def _table(n=2000, lam=1.0, seed=1):
    """``n`` variants whose P gives lambda GC ``lam``: chi-square quantiles of uniform P scaled by
    ``lam`` (the median scales with them), so the expected value does not depend on gwaslab."""
    rng = np.random.default_rng(seed)
    u = (np.arange(n) + 0.5) / n
    p = stats.chi2.sf(lam * stats.chi2.isf(u, 1), 1)
    z = np.sqrt(stats.chi2.isf(p, 1))
    se = np.full(n, 0.02)
    return pd.DataFrame({"CHR": rng.integers(1, 23, n), "POS": np.arange(n) * 1000 + 1, "EA": "A", "NEA": "G",
                         "EAF": 0.3, "BETA": z * se, "SE": se, "P": p, "N": 10000})


def _by_id(checks):
    return {c["id"]: c for c in checks}


def _run(data, meta=META_38, **kw):
    args = {"n_before": len(data), "n_leads": 1, "n_regional_failed": 0, **kw}
    return _by_id(qc_checks(data, meta, **args))


def test_clean_table_passes_every_check():
    checks = _run(_table())
    assert {c["status"] for c in checks.values()} == {"pass"}
    assert checks["lambda_gc"]["value"] == pytest.approx(1.0, abs=1e-3)
    assert checks["p_consistency"]["value"] == 0
    assert verdict(list(checks.values())) == "pass"


def test_lambda_gc_matches_an_independent_value_and_warns_above_1_1():
    data = _table(lam=1.2)
    expected = np.median(stats.chi2.isf(data["P"], 1)) / stats.chi2.ppf(0.5, 1)
    check = _run(data)["lambda_gc"]
    assert check["value"] == pytest.approx(expected, rel=1e-6)
    assert check["value"] == pytest.approx(1.2, rel=1e-3)
    assert check["status"] == "warn"
    assert _run(_table(lam=0.85))["lambda_gc"]["status"] == "warn"


def test_lambda_gc_of_a_few_variants_is_only_shown():
    check = _run(_table(n=50, lam=3.0))["lambda_gc"]
    assert check["status"] == "info"
    assert verdict([check]) == "pass"


def test_p_inconsistent_with_beta_se_warns_above_one_percent():
    data = _table()
    data.loc[:29, "P"] = data.loc[:29, "P"] / 100  # 30 of 2000 = 1.5%, each 100-fold off
    check = _run(data)["p_consistency"]
    assert check["value"] == pytest.approx(30 / 2000)
    assert check["status"] == "warn"


@pytest.mark.parametrize("n_after, status", [(0, "fail"), (850, "warn"), (950, "pass")])
def test_removed_variants(n_after, status):
    assert _run(_table().iloc[:n_after], n_before=1000)["variants"]["status"] == status


@pytest.mark.parametrize("drop, status", [(["NEA"], "fail"), (["P"], "fail"), (["SE"], "warn"),
                                          (["BETA", "SE"], "warn")])
def test_required_columns(drop, status):
    assert _run(_table().drop(columns=drop))["columns"]["status"] == status


def test_missing_metadata_and_columns_warn():
    data = _table().drop(columns=["N", "EAF"])
    data = pd.concat([data, data.iloc[[0, 1]]], ignore_index=True)
    checks = _run(data, meta={"gwaslab": {"genome_build": "99"}})
    assert checks["build"]["status"] == "warn"
    assert checks["sample_size"]["status"] == "warn"
    assert checks["eaf"]["status"] == "warn"
    assert (checks["duplicates"]["status"], checks["duplicates"]["value"]) == ("warn", 2)


def test_regional_plot_failures_and_no_leads():
    assert _run(_table(), n_leads=4, n_regional_failed=1)["regional_plots"]["status"] == "warn"
    assert _run(_table(), n_leads=0)["regional_plots"]["status"] == "skip"


def test_verdict_takes_the_worst_judged_result():
    checks = [{"status": s} for s in ("pass", "skip", "info")]
    assert verdict(checks) == "pass"
    assert verdict(checks + [{"status": "warn"}]) == "warn"
    assert verdict(checks + [{"status": "warn"}, {"status": "fail"}]) == "fail"


def test_record_is_plain_json():
    data = _table(n=20)
    leads = data.iloc[[0, 1]].assign(EAF=[np.nan, 0.3])
    record = report_record(title="t", generated="now", version="v", checks=qc_checks(
        data, META_38, n_before=20, n_leads=2, n_regional_failed=0), n_before=20, n_after=20,
        lead_variants=leads, steps=["Basic QC"], harmonized=False, files={"report": "r.html"})
    back = json.loads(json.dumps(record, allow_nan=False))
    assert back["n_leads"] == 2 and back["leads"][0]["EAF"] is None
    assert back["min_p"] == pytest.approx(float(leads["P"].min()))
    assert back["files"] == {"report": "r.html"}
