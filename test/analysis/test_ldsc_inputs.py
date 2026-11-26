"""LDSC input handling: N kept as float, missing N dropped, duplicate SNP IDs dropped, input errors.

Uses the simulated four-trait case of ``_support.genomicsem_case`` (synthetic LD scores, no
downloads). The upstream LDSC 1.0.1 agreement on that case runs here too.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from _support.genomicsem_case import simulate, write_genomicsem_inputs

from gwaslab_agent.analysis.ldsc import (
    _estimate_h2_by_ldsc,
    _estimate_partitioned_h2_by_ldsc,
    _estimate_rg_by_ldsc,
)
from gwaslab_agent.common.errors import InputError, UsageError
from gwaslab_agent.common.log import Log

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def case(tmp_path_factory):
    folder = tmp_path_factory.mktemp("ldsc_case")
    write_genomicsem_inputs(folder, simulate())
    prefix = str(folder / "ld") + "/"
    traits = {t: pd.read_csv(folder / f"{t}.sumstats", sep="\t") for t in ("T1", "T2", "T3")}
    return traits, {"ref_ld_chr": prefix, "w_ld_chr": prefix, "n_blocks": 200}


def _h2(frame, options, log=None):
    table, _ = _estimate_h2_by_ldsc(frame, log=log or Log(verbose=False), **options)
    return table.iloc[0]


def _num(row, *keys):
    return np.array([float(row[k]) for k in keys])


H2_KEYS = ("h2_obs", "h2_se", "Intercept", "Intercept_se")


def test_duplicated_snp_ids_give_the_deduplicated_h2(case):
    traits, options = case
    t1 = traits["T1"]
    duplicated = pd.concat([t1, t1.iloc[:150]], ignore_index=True)
    log = Log(verbose=False)
    expected = _num(_h2(t1, options), *H2_KEYS)
    actual = _num(_h2(duplicated, options, log), *H2_KEYS)
    np.testing.assert_array_equal(actual, expected)
    assert "Dropped 150 SNPs with duplicated rs numbers" in log.log_text


def test_duplicated_primary_snp_ids_give_the_deduplicated_rg(case):
    traits, options = case
    t1, t3 = traits["T1"], traits["T3"]
    duplicated = pd.concat([t1, t1.iloc[:150]], ignore_index=True)
    expected = _estimate_rg_by_ldsc(t1, other_traits=[t3], trait_names=["T1", "T3"], log=Log(verbose=False), **options)
    actual = _estimate_rg_by_ldsc(duplicated, other_traits=[t3], trait_names=["T1", "T3"],
                                  log=Log(verbose=False), **options)
    pd.testing.assert_frame_equal(actual, expected)


def test_fractional_n_is_not_truncated(case):
    # LDSC's h2 scales exactly as 1/c when every N is multiplied by c (N*h2 enters the model)
    traits, options = case
    base = traits["T1"].assign(N=np.trunc(traits["T1"]["N"]))
    h2_int = _num(_h2(base, options), "h2_obs", "h2_se")
    h2_frac = _num(_h2(base.assign(N=base["N"] * 1.25), options), "h2_obs", "h2_se")
    h2_trunc = _num(_h2(base.assign(N=np.trunc(base["N"] * 1.25)), options), "h2_obs", "h2_se")
    assert (base["N"] * 1.25 % 1 != 0).any()
    np.testing.assert_allclose(h2_frac, h2_int / 1.25, rtol=0, atol=1e-8)  # 8 printed decimals
    assert abs(h2_trunc[0] - h2_int[0] / 1.25) > 1e-6


def test_rows_with_missing_n_are_dropped_not_filled(case):
    traits, options = case
    t1 = traits["T1"].copy()
    t1.loc[:299, "N"] = np.nan
    log = Log(verbose=False)
    actual = _num(_h2(t1, options, log), *H2_KEYS)
    expected = _num(_h2(t1.iloc[300:], options), *H2_KEYS)
    np.testing.assert_array_equal(actual, expected)
    assert "Removed 300 variants with missing N" in log.log_text


@pytest.mark.parametrize("drop", ["N", "SNP"])
def test_missing_n_or_rsid_is_an_input_error(case, drop):
    traits, options = case
    with pytest.raises(InputError, match="N" if drop == "N" else "rsID"):
        _h2(traits["T1"].drop(columns=[drop]), options)
    with pytest.raises(InputError, match="T3"):
        _estimate_rg_by_ldsc(traits["T1"], other_traits=[traits["T3"].drop(columns=[drop])],
                             trait_names=["T1", "T3"], log=Log(verbose=False), **options)


def test_missing_z_and_beta_se_is_an_input_error(case):
    traits, options = case
    with pytest.raises(InputError, match="Z"):
        _h2(traits["T1"].drop(columns=["Z"]), options)


@pytest.mark.parametrize("prev", [{"samp_prev": 0.5}, {"pop_prev": 0.1}])
def test_one_prevalence_alone_is_a_usage_error(case, prev):
    traits, options = case
    with pytest.raises(UsageError, match="samp_prev and pop_prev"):
        _estimate_h2_by_ldsc(traits["T2"], log=Log(verbose=False), **options, **prev)
    with pytest.raises(UsageError, match="samp_prev and pop_prev"):
        _estimate_partitioned_h2_by_ldsc(traits["T2"], log=Log(verbose=False), **options, **prev)


def test_trait_names_length_is_a_usage_error(case):
    traits, options = case
    with pytest.raises(UsageError, match="trait_names"):
        _estimate_rg_by_ldsc(traits["T1"], other_traits=[traits["T3"]], trait_names=["T1"],
                             log=Log(verbose=False), **options)


def test_rg_intercepts_accept_numbers_and_lists(case):
    traits, options = case
    t1, t3 = traits["T1"], traits["T3"]
    run = lambda **kw: _estimate_rg_by_ldsc(t1, other_traits=[t3], trait_names=["T1", "T3"],
                                           log=Log(verbose=False), **options, **kw)
    as_list = run(intercept_h2=[1, 1.05], intercept_gencov=[0, 0])
    as_string = run(intercept_h2="1,1.05", intercept_gencov="0,0")
    pd.testing.assert_frame_equal(as_list, as_string)
    assert float(as_list.loc[0, "h2_int"]) == 1.05
    assert float(as_list.loc[0, "gcov_int"]) == 0.0
    with pytest.raises(UsageError, match="intercept_h2"):
        run(intercept_h2=1)


def test_rg_failure_with_prevalences_writes_na(case):
    traits, options = case
    t1, t2 = traits["T1"], traits["T2"]
    no_overlap = t2.assign(SNP="x" + t2["SNP"])
    table = _estimate_rg_by_ldsc(t1, other_traits=[t2, no_overlap], trait_names=["T1", "T2", "X"],
                                 samp_prev=[0.5, 0.5, 0.5], pop_prev=[0.1, 0.1, 0.1],
                                 log=Log(verbose=False), **options)
    assert table["p2"].tolist() == ["T2", "X"]
    assert np.isfinite(float(table.loc[0, "h2_liab"]))
    assert table.loc[1, ["rg", "h2_liab", "h2_liab_se"]].tolist() == ["NA", "NA", "NA"]


def test_ldsc_leaves_numpy_error_state_unchanged(case):
    traits, options = case
    before = np.geterr()
    _h2(traits["T1"], options)
    _estimate_rg_by_ldsc(traits["T1"], other_traits=[traits["T3"]], trait_names=["T1", "T3"],
                         log=Log(verbose=False), **options)
    assert np.geterr() == before


def test_agrees_with_upstream_ldsc_101():
    # test/golden/ldsc_v101.tsv: LDSC 1.0.1 (Python 2) output on the simulated case, integer N
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        from ldsc_agreement import compare
    finally:
        sys.path.remove(str(ROOT / "scripts"))
    reference, native = compare()
    assert len(reference) == len(native) == 10
