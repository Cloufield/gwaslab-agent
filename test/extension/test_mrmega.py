"""Test native MR-MEGA against analytical cases and official v0.2 output."""

import re
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2

import gwaslab_agent as gl
from _support.mrmega_case import FLAGS, GOLDEN, aligned_data as _aligned_data
from gwaslab_agent.common.errors import UsageError
from gwaslab_agent.common.log import Log
from gwaslab_agent.extension.mrmega import mrmega
from gwaslab_agent.extension.mrmega.mrmega import (
    _marker_rows,
    meta_regress_mrmega,
    meta_regress_mrmega_python,
)


IDENTIFIERS = ["SNPID", "CHR", "POS", "EA", "NEA"]
HEADER = {"SNPID": "MarkerName", "CHR": "Chromosome", "POS": "Position"}
TESTS = ["association", "ancestry_het", "residual_het"]
COEFFICIENTS = [f"{field}_{i}" for i in range(3) for field in ("beta", "se")]


def _study_table(data, study):
    return data[IDENTIFIERS + [f"{field}_{study}" for field in ("BETA", "SE", "EAF", "N")]].rename(
        columns={f"{field}_{study}": field for field in ("BETA", "SE", "EAF", "N")}
    ).dropna()


def _run_v02(binary, data, gc, gco, directory, *, studies=6, num_pcs=2):
    paths = []
    for study in range(1, studies + 1):
        path = directory / f"study{study}.tsv"
        _study_table(data, study).rename(columns=HEADER).to_csv(path, sep="\t", index=False)
        paths.append(path.name)
    (directory / "studies.txt").write_text("\n".join(paths) + "\n", encoding="utf-8")
    command = [binary, "-i", "studies.txt", "-o", "output", "--qt", "--pc", str(num_pcs)]
    if gc:
        command.append("--gc")
    if gco:
        command.append("--gco")
    completed = subprocess.run(command, cwd=directory, capture_output=True, text=True, timeout=30)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    return pd.read_csv(directory / "output.result", sep="\t").rename(
        columns={"MarkerName": "SNPID"}
    ).set_index("SNPID")


@pytest.fixture(scope="module")
def reference():
    # Unmodified MR-MEGA v0.2 from the University of Tartu release archive.
    # Archive SHA-256: e91eb5bdba0a398619e6cd98c351ea72d94e09d6f5a1d25bb7da8a66da938ffe
    return pd.read_csv(GOLDEN, sep="\t").set_index(["variants", "gc", "gco", "SNPID"])


def _assert_matches(actual, expected):
    assert set(actual.index) == set(expected.index)
    actual = actual.reindex(expected.index)
    assert actual["Comments"].fillna("").tolist() == expected["Comments"].fillna("").tolist()
    assert actual["Effects"].tolist() == expected["Effects"].tolist()
    for column in ("Nsample", "Ncohort", *(f"ndf_{test}" for test in TESTS)):
        np.testing.assert_allclose(actual[column], expected[column], rtol=0, atol=0)
    for column in ["EAF", *COEFFICIENTS, *(f"chisq_{test}" for test in TESTS), "lnBF"]:
        observed = actual[column].to_numpy()
        target = expected[column].to_numpy()
        if column in {"beta_1", "beta_2"} and np.nansum(observed * target) < 0:
            observed = -observed
        np.testing.assert_allclose(observed, target, rtol=8e-6, atol=2e-7, err_msg=column)
    for test in TESTS:
        p_column = f"P-value_{test}"
        chisq = actual[f"chisq_{test}"]
        df = actual[f"ndf_{test}"]
        comparable = expected[p_column].gt(1e-10)
        np.testing.assert_allclose(
            actual.loc[comparable, p_column], expected.loc[comparable, p_column],
            rtol=2e-4, atol=2e-9, err_msg=p_column,
        )
        valid = chisq.gt(0)
        np.testing.assert_allclose(actual.loc[valid, p_column], chi2.sf(chisq[valid], df[valid]),
                                   rtol=1e-12, atol=0, err_msg=p_column)
        assert actual.loc[~valid, p_column].isna().all()


@pytest.mark.parametrize("size", [17, 18])
@pytest.mark.parametrize("gc,gco", FLAGS)
def test_offline_reference(reference, size, gc, gco):
    data = _aligned_data(size).sample(frac=1, random_state=4)
    result = meta_regress_mrmega_python(data, use_genomic_control=gc, use_gco=gco, log=Log(False))
    _assert_matches(result.set_index("SNPID"), reference.loc[(size, gc, gco)])


@pytest.fixture(scope="module")
def mrmega_v02():
    binary = shutil.which("MR-MEGA") or shutil.which("mrmega") or shutil.which("MRMEGA")
    if binary is None:
        pytest.skip("MR-MEGA v0.2 is not installed")
    version = subprocess.run([binary, "--version"], capture_output=True, text=True, check=True, timeout=10)
    if re.search(r"version:\s*0\.2(?=\s|$)", version.stdout + version.stderr) is None:
        pytest.skip(f"MR-MEGA v0.2 required; found {(version.stdout + version.stderr).strip()}")
    return binary


@pytest.mark.parametrize("size", [17, 18])
@pytest.mark.parametrize("gc,gco", FLAGS)
def test_live_reference(mrmega_v02, size, gc, gco, tmp_path):
    data = _aligned_data(size)
    upstream = _run_v02(mrmega_v02, data, gc, gco, tmp_path)
    result = meta_regress_mrmega_python(data, use_genomic_control=gc, use_gco=gco, log=Log(False))
    _assert_matches(result.set_index("SNPID"), upstream)


@pytest.mark.parametrize("studies,num_pcs,fit", [(3, 0, True), (3, 1, False), (4, 1, True),
                                               (4, 2, False), (5, 2, True)])
def test_study_limit_matches_official(mrmega_v02, studies, num_pcs, fit, tmp_path):
    data = _aligned_data()
    official = _run_v02(mrmega_v02, data, False, False, tmp_path, studies=studies, num_pcs=num_pcs)
    wide = data.drop(columns=[f"{field}_{i}" for i in range(studies + 1, 7)
                              for field in ("BETA", "SE", "EAF", "N")])
    native = meta_regress_mrmega_python(wide, num_pcs=num_pcs, use_genomic_control=False,
                                         use_gco=False, log=Log(False)).set_index("SNPID")
    assert pd.notna(native.loc["v3", "BETA"]) == fit
    official = official.reindex(native.index)
    assert native["Comments"].tolist() == official["Comments"].fillna("").tolist()
    np.testing.assert_array_equal(native["ndf_association"], official["ndf_association"])


def _minimal_data():
    data = pd.DataFrame({"SNPID": ["first", "other"], "CHR": [1, 1], "POS": [1, 1_000_001]})
    for i, frequency in enumerate([.1, .2, .4, .7], start=1):
        data[f"BETA_{i}"] = [i * .1, i * -.1]
        data[f"SE_{i}"] = [.1, .12]
        data[f"EAF_{i}"] = [frequency, 0.0]
    return data


def test_single_ancestry_marker_and_no_markers():
    log = Log(False)
    data = _minimal_data()
    result = meta_regress_mrmega_python(data, num_pcs=1, use_genomic_control=False, use_gco=False, log=log)
    np.testing.assert_allclose(result.BETA, [.25, -.25])
    assert any("sole ancestry marker" in record["message"] for record in log.records)

    result = meta_regress_mrmega_python(data, num_pcs=1, min_maf=.25, use_genomic_control=False,
                                        use_gco=False, log=log)
    assert result.BETA.isna().all()
    assert result.Comments.tolist() == ["NoAncestryMarkers", "NoAncestryMarkers"]


def test_four_studies_keep_requested_pc_count():
    data = _minimal_data()
    log = Log(False)
    result = meta_regress_mrmega(data, use_genomic_control=False, use_gco=False, log=log)
    assert result.Comments.tolist() == ["SmallCohortCount", "SmallCohortCount"]
    assert result[["beta_0", "beta_1", "beta_2", "ndf_association"]].isna().all().all()
    assert any("requires at least 5" in record["message"] for record in log.records)


def test_marker_selection_keeps_last_and_uses_global_first_record():
    data = _aligned_data()
    eaf = data[[f"EAF_{i}" for i in range(1, 7)]].to_numpy(dtype=np.float32, copy=True)
    valid = np.isfinite(eaf)
    order = np.arange(len(data))
    rows = _marker_rows(data, order, eaf, valid, .01, None, Log(False))
    assert {0, 1, 5, 10}.isdisjoint(rows)
    assert 2 in rows
    eaf[0] = 0
    data.loc[1, "POS"] = 1_000
    rows = _marker_rows(data, order, eaf, valid, .01, None, Log(False))
    assert 0 not in rows
    assert 1 in rows


def test_explicit_markers_are_forwarded():
    data = _aligned_data()
    kwargs = dict(num_pcs=1, use_genomic_control=False, use_gco=False, log=Log(False))
    selected = ["v1", "v4"]
    wrapped = meta_regress_mrmega(data, **kwargs, selected_marker_snpids=selected)
    direct = meta_regress_mrmega_python(data, **kwargs, selected_marker_snpids=selected)
    automatic = meta_regress_mrmega_python(data, **kwargs)
    pd.testing.assert_frame_equal(wrapped, direct)
    assert not np.allclose(wrapped.BETA, automatic.BETA)


def test_rank_deficient_study_pattern_does_not_affect_other_rows():
    data = _minimal_data()
    for n in (5, 6):
        data[f"BETA_{n}"] = [.3, np.nan]
        data[f"SE_{n}"] = .1
        data[f"EAF_{n}"] = .5
    for n in range(1, 5):
        data[f"EAF_{n}"] = .125
    result = meta_regress_mrmega_python(data, num_pcs=1, use_genomic_control=False,
                                        use_gco=False, log=Log(False))
    assert np.isfinite(result.BETA.iloc[0])
    assert result.Comments.iloc[1] == "collinear"
    assert np.isnan(result.BETA.iloc[1])


def test_nullable_columns_missing_sample_sizes_and_noncontiguous_studies():
    data = _aligned_data().convert_dtypes()
    data = data.drop(columns=["N_1"]).rename(columns=lambda column: re.sub("_6$", "_9", column))
    data["data"] = "unrelated metadata"
    data.loc[3, "SE_3"] = np.inf
    data.loc[4, "BETA_4"] = pd.NA
    data.loc[6, "EAF_5"] = 1.0 + 1e-10
    result = meta_regress_mrmega_python(data, use_genomic_control=False, use_gco=False)
    assert result.Ncohort.iloc[[3, 4, 6]].tolist() == [5, 5, 5]
    assert result.Effects.iloc[3][2] == "?"
    assert result.Effects.iloc[4][3] == "?"
    assert result.Nsample.iloc[0] == sum(1000 + i * 300 for i in range(2, 7))
    with pytest.raises(UsageError, match="EAF_9"):
        meta_regress_mrmega_python(data.drop(columns="EAF_9"))


def test_undefined_gc_is_neutral():
    data = _minimal_data().iloc[:1]
    log = Log(False)
    result = meta_regress_mrmega_python(data, num_pcs=1, log=log)
    assert np.isfinite(result.P.iloc[0])
    assert any("input GC is undefined" in record["message"] for record in log.records)
    assert any("output GC is undefined" in record["message"] for record in log.records)


def test_blocked_fit_with_missing_studies_beyond_first_mask_byte(monkeypatch):
    data = _aligned_data()
    for i in range(1, 7):
        for field in ("EAF", "BETA", "SE", "N"):
            data[f"{field}_{i + 6}"] = data[f"{field}_{i}"]
    data.loc[7, "SE_10"] = np.nan
    data.loc[8, "BETA_12"] = np.nan
    kwargs = dict(use_genomic_control=False, use_gco=False, log=Log(False))
    whole = meta_regress_mrmega_python(data, **kwargs)
    monkeypatch.setattr(mrmega, "_VARIANT_BLOCK", 3)
    blocked = meta_regress_mrmega_python(data, **kwargs)
    pd.testing.assert_frame_equal(blocked, whole)
    assert blocked.Ncohort.iloc[[6, 7, 8]].tolist() == [12, 11, 11]
    assert blocked.Effects.iloc[7][9] == blocked.Effects.iloc[8][11] == "?"
    assert blocked.BETA.notna().all()


@pytest.mark.parametrize("study_count,fitted", [(4, 0), (6, 17)])
def test_public_entry_writes_output(tmp_path, study_count, fitted):
    data = _aligned_data()
    studies = [gl.Sumstats(_study_table(data, i), fmt="gwaslab", build="19", verbose=False)
               for i in range(1, study_count + 1)]
    multi = gl.SumstatsMulti(studies, verbose=False)
    destination = tmp_path / "mrmega.tsv.gz"
    result = multi.run_meta_regression(use_genomic_control=False, use_gco=False, out=destination, verbose=False)
    written = pd.read_csv(destination, sep="\t")
    assert len(written) == len(data)
    assert written.columns.tolist() == result.columns.tolist()
    np.testing.assert_allclose(written.P, result.P, rtol=1e-12)
    assert written.BETA.notna().sum() == fitted
