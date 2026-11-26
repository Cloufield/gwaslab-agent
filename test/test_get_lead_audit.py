"""Regressions from the ops.get_lead audit (docs_build/LOG.md E8-E11, docs_build/AUDIT.md)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.signals import get_lead


def _log() -> Log:
    log = Log()
    log.verbose = False
    return log


def _found(log: Log) -> str:
    return next(line for line in log.log_text.splitlines() if "significant variants in total" in line)


@pytest.mark.parametrize("cols", [{"P": [0.5, 0.2]}, {"MLOG10P": [0.3, 0.7]}])
def test_no_significant_variant_is_reported_as_none(cols):
    """E8: an empty selection used to adopt the score's index, logging every variant as significant."""
    log = _log()
    out = get_lead(pd.DataFrame({"CHR": [1, 1], "POS": [1, 2], **cols}), log=log)
    assert len(out) == 0
    assert "Found 0 significant" in _found(log)
    assert "No lead snps at given significance threshold" in log.log_text


@pytest.mark.docs_case("gwaslab_agent.ops.signals")
def test_extract_lead_variants_from_chained_loci(docs_case):
    """Split loci at gaps between significant variants and select the lowest P value per locus."""
    pos = [100_000, 500_000, 900_000, 1_300_000, 3_000_000]
    p = [1e-9, 1e-12, 1e-9, 1e-9, 1e-9]
    variants = pd.DataFrame({"CHR": [1] * len(pos), "POS": pos, "P": p})
    window_kb = 500
    docs_case.describe(
        {"Variants": variants.to_dict("records"), "Window (kb)": window_kb},
        {"Lead variants": [{"CHR": 1, "POS": 500_000, "P": 1e-12},
                           {"CHR": 1, "POS": 3_000_000, "P": 1e-9}]},
    )
    out = get_lead(variants, window_kb=window_kb, log=_log())
    docs_case.verify({"Lead variants": out[["CHR", "POS", "P"]].to_dict("records")})


def test_ties_keep_the_first_position():
    out = get_lead(pd.DataFrame({"CHR": [1, 1], "POS": [300, 200], "P": [1e-10, 1e-10]}), log=_log())
    assert out["POS"].tolist() == [200]


def test_variants_without_coordinates_are_logged():
    """E10: significant rows with no CHR or POS were dropped silently."""
    log = _log()
    df = pd.DataFrame({"CHR": [1, None], "POS": [100, 50], "P": [1e-9, 1e-20]})
    out = get_lead(df, log=log)
    assert out["POS"].tolist() == [100]
    assert "Skipped 1 significant variants without a valid CHR or POS" in log.log_text


def test_chrx_is_numbered():
    out = get_lead(pd.DataFrame({"CHR": ["X"], "POS": [10], "P": [1e-9]}), log=_log())
    assert out["CHR"].tolist() == [23]


def test_mlog10p_is_used_without_falling_back_to_p():
    df = pd.DataFrame({"CHR": [1, 1], "POS": [100, 200], "P": [1e-9, 1e-10], "MLOG10P": [9.0, np.nan]})
    assert get_lead(df, log=_log())["POS"].tolist() == [100]
    assert get_lead(df, use_p=True, log=_log())["POS"].tolist() == [200]


@pytest.mark.parametrize("kwargs, message", [
    ({"sig_level": 0}, "sig_level must be in (0, 1]"),
    ({"sig_level": 2}, "sig_level must be in (0, 1]"),
    ({"window_kb": -5}, "window_kb must be >= 0"),
    ({"wc_correction": True}, "wc_correction needs columns BETA and SE"),
])
def test_bad_input_is_an_input_error(kwargs, message):
    """E9, E11: wc_correction without BETA raised KeyError (exit 1); bad thresholds ran silently."""
    with pytest.raises(InputError, match=message.replace("(", r"\(").replace("]", r"\]")):
        get_lead(pd.DataFrame({"CHR": [1], "POS": [1], "P": [1e-9]}), log=_log(), **kwargs)


def test_winners_curse_recovers_the_true_effect():
    """Zhong & Prentice (2008): correcting the mean of selected estimates gives back the true effect."""
    from gwaslab_agent.algorithm.finemapping.winners_curse import _selection_threshold, winners_curse_correct

    rng = np.random.default_rng(1)
    beta, se = 0.03, 0.006
    obs = rng.normal(beta, se, 2_000_000)
    selected = obs[np.abs(obs / se) > _selection_threshold(5e-8)]
    mean_selected = selected[selected > 0].mean()
    assert mean_selected > beta * 1.15  # the bias being corrected
    assert winners_curse_correct(mean_selected, se) == pytest.approx(beta, rel=0.02)
