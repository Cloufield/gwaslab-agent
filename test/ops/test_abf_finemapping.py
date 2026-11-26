"""ABF fine-mapping op: log ABF, PIP and credible set (Wakefield 2009), and invalid variants."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.abf_finemapping import make_credible_set, run_abf_finemapping


def _log_abf(beta, se, w):
    # Wakefield (2009): log ABF = 0.5 * (log(1 - r) + r z^2), r = W^2 / (W^2 + SE^2)
    r = w ** 2 / (w ** 2 + se ** 2)
    return 0.5 * (math.log(1 - r) + r * (beta / se) ** 2)


def test_page_example_log_abf_pip_and_credible_set():
    locus = pd.DataFrame({"BETA": [0.2, 0.0], "SE": [0.1, 0.1]})
    out = run_abf_finemapping(locus, w=0.2, coverage=0.8, log=Log(verbose=False))
    # r = 0.8, z = [2, 0]: log ABF = 0.5 * (ln 0.2 + 3.2), 0.5 * ln 0.2
    assert out["log_ABF"].tolist() == pytest.approx([0.795281, -0.804719], abs=1e-6)
    assert out["PIP"].tolist() == pytest.approx([0.832018, 0.167982], abs=1e-6)
    assert out["PIP"].tolist()[0] == pytest.approx(1 / (1 + math.exp(-1.6)), rel=1e-12)
    assert out["log_PIP"].to_numpy() == pytest.approx(np.log(out["PIP"].to_numpy()), rel=1e-12)
    assert out["CREDIBLE_SET"].tolist() == [True, False]
    both = run_abf_finemapping(locus, w=0.2, coverage=0.95, log=Log(verbose=False))
    assert both["CREDIBLE_SET"].tolist() == [True, True]
    assert locus.columns.tolist() == ["BETA", "SE"]


def test_invalid_variants_are_excluded_with_a_warning_and_others_unchanged():
    locus = pd.DataFrame({"BETA": [0.3, 0.1, np.nan, 0.05, 0.2, np.inf],
                          "SE": [0.05, 0.05, 0.05, 0.0, -0.1, 0.1]})
    log = Log(verbose=False)
    out = run_abf_finemapping(locus, w=0.2, log=log)
    a, b = _log_abf(0.3, 0.05, 0.2), _log_abf(0.1, 0.05, 0.2)
    assert out["log_ABF"].tolist()[:2] == pytest.approx([a, b], rel=1e-12)
    assert out["PIP"].tolist()[:2] == pytest.approx([1 / (1 + math.exp(b - a)), 1 / (1 + math.exp(a - b))], rel=1e-12)
    assert out[["log_ABF", "PIP", "log_PIP"]].iloc[2:].isna().all().all()
    assert out["CREDIBLE_SET"].tolist() == [True, False, False, False, False, False]
    assert "Excluded 4 variant(s)" in log.log_text
    # the valid variants alone give the same PIPs
    alone = run_abf_finemapping(locus.iloc[:2], w=0.2, log=Log(verbose=False))
    assert out["PIP"].iloc[:2].tolist() == pytest.approx(alone["PIP"].tolist(), rel=1e-15)


@pytest.mark.parametrize("locus", [
    pd.DataFrame({"BETA": [], "SE": []}),
    pd.DataFrame({"BETA": [np.nan, 0.1], "SE": [0.1, 0.0]}),
])
def test_empty_or_all_invalid_locus_raises(locus):
    with pytest.raises(InputError):
        run_abf_finemapping(locus, log=Log(verbose=False))


def test_missing_columns_raise():
    with pytest.raises(InputError, match="SE"):
        run_abf_finemapping(pd.DataFrame({"BETA": [0.1]}), log=Log(verbose=False))


@pytest.mark.parametrize("w", [0, -0.2, np.nan, np.inf])
def test_invalid_prior_sd_raises(w):
    with pytest.raises(UsageError, match="w must be"):
        run_abf_finemapping(pd.DataFrame({"BETA": [0.1], "SE": [0.1]}), w=w, log=Log(verbose=False))


def test_make_credible_set_takes_the_crossing_variant():
    locus = pd.DataFrame({"SNPID": list("abcd"), "PIP": [0.1, 0.5, 0.3, 0.1]})
    log = Log(verbose=False)
    # sorted 0.5, 0.3, 0.1, 0.1 -> cumulative 0.5, 0.8, 0.9, 1.0
    assert make_credible_set(locus, coverage=0.5, log=log)["SNPID"].tolist() == ["b", "c"]
    assert make_credible_set(locus, coverage=0.79, log=log)["SNPID"].tolist() == ["b", "c"]
    assert make_credible_set(locus, coverage=0.85, log=log)["SNPID"].tolist() == ["b", "c", "a"]
    assert len(make_credible_set(locus, coverage=1.0, log=log)) == 4


def test_make_credible_set_skips_missing_pip_and_checks_coverage():
    locus = pd.DataFrame({"SNPID": list("abc"), "PIP": [np.nan, 0.9, 0.1]})
    log = Log(verbose=False)
    assert make_credible_set(locus, coverage=0.95, log=log)["SNPID"].tolist() == ["b", "c"]
    for coverage in (0, 1.5):
        with pytest.raises(UsageError):
            make_credible_set(locus, coverage=coverage, log=log)
