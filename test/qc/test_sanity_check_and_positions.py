"""check_sanity, check_data_consistency, fix_pos, fix_chr(remove=True) and normalize_allele edge cases.

Expected values are stated by hand from the documented rules (docs/QC&Filtering.md).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.qc.fix_allele import normalize_allele
from gwaslab_agent.qc.fix_chr_pos import fix_chr, fix_pos
from gwaslab_agent.qc.sanity_check import check_data_consistency, check_sanity, count_p_betase_inconsistent
from gwaslab_agent.schema import status


def _log_lines(log: Log, needle: str) -> list[str]:
    return [line for line in log.log_text.splitlines() if needle in line]


def test_sanity_hwe_p():
    """HWE_P has no range check: requested or given a range it is listed as not checked, values kept."""
    df = pd.DataFrame({"HWE_P": [1.5, 0.2], "P": [0.1, 0.2]})
    log = Log(verbose=False)
    out = check_sanity(df, cols=["HWE_P"], ranges={"HWE_P": [0, 1]}, log=log)
    assert out["HWE_P"].tolist() == [1.5, 0.2]
    assert _log_lines(log, "Not checked") and "HWE_P" in _log_lines(log, "Not checked")[0]


def test_sanity_range_of_wrong_length_is_usage_error():
    with pytest.raises(UsageError):
        check_sanity(pd.DataFrame({"P": [0.1]}), ranges={"P": [0]}, log=Log(verbose=False))


@pytest.mark.parametrize("n, warns", [(1, False), (9, False), (20, True)])
def test_bounded_p_warning_needs_a_minimum_count(n, warns):
    """The 'bounded P' warning needs > 1% and at least 10 variants at the minimum P."""
    df = pd.DataFrame({"P": [1e-10] * n + [0.5] * 100})
    log = Log(verbose=False)
    check_sanity(df, log=log)
    assert bool(_log_lines(log, "Bounded P values")) is warns


def test_consistency_without_id_columns_names_the_row():
    """No SNPID/rsID: the check still runs and names the row label (was KeyError 'rsID')."""
    log = Log(verbose=False)
    check_data_consistency(pd.DataFrame({"N": [100, 70], "N_CASE": [30, 30], "N_CONTROL": [40, 40]}), log=log)
    assert any("1 variant(s)" in line for line in _log_lines(log, "Potentially inconsistent"))
    assert any("(row label) with max difference: 0 with 30.0" in line for line in log.log_text.splitlines())


def test_consistency_flags_small_p_far_from_betase():
    """BETA/SE = 0.5/0.05 gives Z = 10, P = 1.5240e-23 (-log10 22.817); the table's P = 1e-5 is
    10^17.8-fold off. The absolute tolerance once accepted any two P below 1e-3 (GCST90013445).
    Row b: 0.2/0.1 gives Z = 2, P = 0.0455003 exactly: consistent. SNPID is empty: named by rsID."""
    df = pd.DataFrame({"SNPID": pd.Series([pd.NA, pd.NA], dtype="string"), "rsID": ["rsA", "rsB"],
                       "BETA": [0.5, 0.2], "SE": [0.05, 0.1], "P": [1e-5, 0.0455002638964]})
    log = Log(verbose=False)
    check_data_consistency(df, log=log)
    assert _log_lines(log, "Potentially inconsistent: 1 variant(s)")
    assert _log_lines(log, "Variant rsID with max fold change: rsA with 6.56e+17x")
    assert _log_lines(log, "likely rounding): 0; larger: 1")


def test_consistency_rounding_of_tiny_p_is_reported_as_rounding():
    """BETA/SE rounded to 4 decimals at Z near 38: P(BETA/SE) is 4.2e-317 (-log10 316.37) for a
    table P of 9.1e-315 (-log10 314.04), 0.7 % apart on the -log10 scale: likely rounding.
    Values of rs2253907 in GCST90013445."""
    df = pd.DataFrame({"rsID": ["rs2253907"], "CHR": [6], "POS": [31369093],
                       "BETA": [0.4987], "SE": [0.0131], "P": [9.1e-315]})
    log = Log(verbose=False)
    check_data_consistency(df, log=log)
    assert _log_lines(log, "Potentially inconsistent: 1 variant(s)")
    assert _log_lines(log, "likely rounding): 1; larger: 0")


def test_consistency_names_variant_by_chr_pos_without_ids():
    """No SNPID or rsID values: the variant is named CHR:POS (0.1/0.02 gives P 5.733e-7, not 0.5)."""
    df = pd.DataFrame({"SNPID": [None], "CHR": [7], "POS": [123], "BETA": [0.1], "SE": [0.02], "P": [0.5]})
    log = Log(verbose=False)
    check_data_consistency(df, log=log)
    assert _log_lines(log, "Variant CHR:POS with max fold change: 7:123 with")


@pytest.mark.parametrize("stat, value", [("MLOG10P", 6.2416), ("P", 5.733e-7)])
def test_consistency_single_missing_value_is_not_inconsistent(stat, value):
    """BETA/SE = 0.1/0.02 gives Z = 5, MLOG10P 6.2416, P 5.733e-7; row b has SE missing (one NaN)."""
    df = pd.DataFrame({"SNPID": ["a", "b"], "BETA": [0.1, 0.1], "SE": [0.02, np.nan], stat: [value, value]})
    log = Log(verbose=False)
    check_data_consistency(df, log=log)
    assert not _log_lines(log, "Potentially inconsistent")


def test_count_p_betase_inconsistent_matches_the_logged_check():
    """Rows as in the tests above: a (0.5/0.05, P 1e-5) is 10^17.8-fold off; b (0.2/0.1 gives
    P 0.0455003) agrees; c has SE missing and is not compared. The log names one variant too."""
    df = pd.DataFrame({"SNPID": ["a", "b", "c"], "BETA": [0.5, 0.2, 0.1], "SE": [0.05, 0.1, np.nan],
                       "P": [1e-5, 0.0455002638964, 0.5]})
    assert count_p_betase_inconsistent(df) == (2, 1)
    log = Log(verbose=False)
    check_data_consistency(df, log=log)
    assert _log_lines(log, "Potentially inconsistent: 1 variant(s)")
    assert count_p_betase_inconsistent(df.drop(columns="SE")) == (0, 0)


@pytest.mark.parametrize("value", [1e20, np.inf, -np.inf])
def test_fix_pos_unrepresentable_position_is_missing(value):
    """A POS beyond Int64 or infinite becomes missing with STATUS pos invalid (was TypeError/OverflowError)."""
    df = pd.DataFrame({"POS": [value, 100.0], "STATUS": status.new(2)})
    out = fix_pos(df, log=Log(verbose=False))
    assert pd.isna(out["POS"].iloc[0]) and out["POS"].iloc[1] == 100
    assert status.get(out["STATUS"], "pos").tolist() == ["invalid", "valid"]
    assert len(fix_pos(df, remove=True, log=Log(verbose=False))) == 1


def test_fix_pos_remove_accepts_numpy_bool():
    df = pd.DataFrame({"POS": [np.nan, 100.0], "STATUS": status.new(2)})
    assert len(fix_pos(df, remove=np.True_, log=Log(verbose=False))) == 1


@pytest.mark.parametrize("labels", [
    ["1", "26", "300", "X"], [1, 26, 300, 22], ["chr1", "26", "300", "0"], [None, 5, 99, 1]])
def test_fix_chr_remove_leaves_no_invalid_chr(labels):
    """Invariant: after fix_chr(remove=True) no row has STATUS chr invalid."""
    df = pd.DataFrame({"CHR": pd.Series(labels, dtype=object), "STATUS": status.new(len(labels))})
    out = fix_chr(df, remove=True, log=Log(verbose=False))
    assert (status.get(out["STATUS"], "chr") != "invalid").all()
    assert out["CHR"].dropna().between(1, 25).all()


def test_normalize_allele_logs_changed_rows_by_label():
    """The log names the changed variant (s1 at label 1), not the row at position 1 of the subset."""
    df = pd.DataFrame({"SNPID": ["s0", "s1", "s2"], "POS": pd.array([100, 200, 300], dtype="Int64"),
                       "EA": ["A", "ACT", "C"], "NEA": ["G", "AGT", "T"]})
    df["STATUS"] = status.set(status.set(status.new(3), allele="snp"), np.array([False, True, False]), allele="mnp")
    log = Log(verbose=False)
    out = normalize_allele(df, log=log)
    assert out[["POS", "EA", "NEA"]].values.tolist()[1] == [201, "C", "G"]
    ids = _log_lines(log, "Not normalized allele IDs")
    assert ids and "s1" in ids[0] and "s0" not in ids[0] and "s2" not in ids[0]
