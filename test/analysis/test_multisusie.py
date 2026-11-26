"""Exercise the public MultiSuSiE file-list contract with small offline inputs."""

import json
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import gwaslab_agent as gl
from gwaslab_agent.analysis import multisusie
from gwaslab_agent.common.errors import DependencyError, InputError
from gwaslab_agent.common.process import run_process


@pytest.fixture
def locus(tmp_path):
    data = pd.DataFrame({"SNPID": ["a", "b", "c"], "CHR": 1, "POS": [100, 101, 102], "EA": "G", "NEA": "A",
                         "BETA": [.2, -.05, .03], "SE": .03, "N": 2000})
    kwargs = {"snpid": "SNPID", "chrom": "CHR", "pos": "POS", "ea": "EA", "nea": "NEA",
              "beta": "BETA", "se": "SE", "n": "N", "build": "19", "verbose": False}
    multi = gl.SumstatsMulti([gl.Sumstats(data.copy(), study=name, **kwargs) for name in ("A", "B")],
                             names=["A", "B"], verbose=False)
    matrix = np.array([[1, -.4, .1], [-.4, 1, -.15], [.1, -.15, 1]])
    np.savetxt(tmp_path / "r.tsv", matrix, delimiter="\t")
    (tmp_path / "order.tsv").write_text("a\nb\nc\n")
    for i in (1, 2):
        data.to_csv(tmp_path / f"{i}.tsv", sep="\t", index=False)
    files = pd.DataFrame([{"LOCUS": "locus", "SUBSTUDY": i, "STUDY": name, "LD_R_MATRIX": "r.tsv",
                           "LOCUS_SUMSTATS": f"{i}.tsv", "SNPID_LIST": "order.tsv", "LD_STATISTIC": "r",
                           "LD_ALLELE_CODING": "ea"} for i, name in enumerate(multi.names, 1)])
    filelist = tmp_path / "loci.tsv"
    files.to_csv(filelist, sep="\t", index=False)
    return multi, filelist, data, files


@pytest.fixture
def calls(monkeypatch):
    calls = []

    def fit(**arguments):
        calls.append(arguments)
        return SimpleNamespace(pip=np.array([.93, .2, .01]), sets=[[np.array([0, 1])]])

    monkeypatch.setattr(multisusie, "_backend", lambda: fit)
    return calls


def test_passes_ordered_signed_arrays_to_solver(locus, calls):
    multi, filelist, _, files = locus
    files.iloc[::-1].to_csv(filelist, sep="\t", index=False)
    result = multi.run_multisusie_rss(filelist=filelist, sample_sizes=[1000, 2000], verbose=False)
    assert result["SNPID"].tolist() == ["a", "b", "c"]
    assert result["CREDIBLE_SET_INDEX"].tolist() == [1, 1, 0]
    assert calls[0]["population_sizes"] == [1000, 2000]
    assert calls[0]["R_list"][1][0, 1] == pytest.approx(-.4)


@pytest.mark.parametrize("problem, message", [
    ("order", "order differ"), ("duplicate", "duplicate variant IDs"), ("alleles", "alleles differ"),
    ("squared", "requires signed r"), ("asymmetric", "not symmetric"), ("nonfinite", "non-finite"),
    ("diagonal", "unit diagonal"), ("se", "SE must be finite"), ("studies", "one row per input study"),
    ("labels", "SUBSTUDY 1 has STUDY 'B', expected 'A'"),
])
def test_rejects_bad_ld_before_fitting(locus, calls, problem, message):
    multi, filelist, data, files = locus
    directory = filelist.parent
    if problem == "order":
        permutation = [1, 0, 2]
        data = data.iloc[permutation]
        matrix = np.loadtxt(directory / "r.tsv")
        np.savetxt(directory / "s2.ld", matrix[np.ix_(permutation, permutation)], delimiter="\t")
        (directory / "s2.order").write_text("b\na\nc\n")
        files.loc[1, ["LD_R_MATRIX", "SNPID_LIST"]] = ["s2.ld", "s2.order"]
    if problem == "duplicate":
        data.loc[1, "SNPID"] = "a"
    if problem == "alleles":
        data.loc[1, ["EA", "NEA"]] = ["A", "G"]
    if problem == "squared":
        files.loc[1, "LD_STATISTIC"] = "r2"
    if problem in ("asymmetric", "nonfinite", "diagonal"):
        matrix = np.loadtxt(directory / "r.tsv")
        index, value = {"asymmetric": ((0, 1), .7), "nonfinite": ((0, 1), np.nan), "diagonal": ((0, 0), .7)}[problem]
        matrix[index] = value
        np.savetxt(directory / "s2.ld", matrix, delimiter="\t")
        files.loc[1, "LD_R_MATRIX"] = "s2.ld"
    if problem == "se":
        data.loc[1, "SE"] = 0
    if problem == "studies":
        files.loc[1, "SUBSTUDY"] = 1
    if problem == "labels":
        files["STUDY"] = ["B", "A"]
    data.to_csv(directory / "2.tsv", sep="\t", index=False)
    files.to_csv(filelist, sep="\t", index=False)
    with pytest.raises(InputError, match=message):
        multi.run_multisusie_rss(filelist=filelist, verbose=False)
    assert not calls


def test_legacy_assumption_only_relaxes_missing_metadata(locus, calls):
    multi, filelist, _, files = locus
    files = files.drop(columns=["LD_STATISTIC", "LD_ALLELE_CODING", "SNPID_LIST"])
    files.to_csv(filelist, sep="\t", index=False)
    with pytest.raises(InputError, match="LD_STATISTIC=r"):
        multi.run_multisusie_rss(filelist=filelist, verbose=False)
    multi.run_multisusie_rss(filelist=filelist, assume_aligned_ld=True, verbose=False)
    assert len(calls) == 1
    files["LD_STATISTIC"] = "r2"
    files.to_csv(filelist, sep="\t", index=False)
    with pytest.raises(InputError, match="requires signed r"):
        multi.run_multisusie_rss(filelist=filelist, assume_aligned_ld=True, verbose=False)


def test_optional_backend_reports_install_hint(locus, monkeypatch):
    multi, filelist, _, _ = locus
    monkeypatch.setitem(sys.modules, "MultiSuSiE", None)
    with pytest.raises(DependencyError, match="optional MultiSuSiE") as error:
        multi.run_multisusie_rss(filelist=filelist, verbose=False)
    assert "pip install" in error.value.hint_command


def test_multisusie_fills_paired_missing_ld_only_on_request(locus, calls):
    multi, filelist, _, _ = locus
    path = filelist.parent / "r.tsv"
    matrix = np.loadtxt(path)
    matrix[0, 1] = matrix[1, 0] = np.nan
    np.savetxt(path, matrix, delimiter="\t")
    with pytest.raises(InputError, match="non-finite"):
        multi.run_multisusie_rss(filelist=filelist, verbose=False)
    multi.run_multisusie_rss(filelist=filelist, fillldna=True, verbose=False)
    assert calls[0]["R_list"][0][0, 1] == calls[0]["R_list"][0][1, 0] == 0


def test_python_and_cli_agree_with_official_backend(locus):
    pytest.importorskip("MultiSuSiE")
    multi, filelist, _, _ = locus
    args = {"filelist": filelist, "L": 2, "verbose": False}
    expected = multi.run_multisusie_rss(**args)
    paths = [filelist.parent / f"study{i}.gsf" for i in (1, 2)]
    for path, study in zip(paths, multi.studies):
        study.save(fmt="gsf", out=path, verbose=False)
    out = filelist.parent / "result.tsv"
    process = run_process(
        [sys.executable, "-m", "gwaslab_agent_cli.main", "analysis", "run-multisusie-rss", "--in", str(paths[0]),
         "--in", str(paths[1]), "--filelist", str(filelist), "--L", "2",
         "--out", str(out), "--quiet"], merge_stderr=False, check=True,
    )
    assert json.loads(process.output)["status"] == "ok"
    actual = pd.read_csv(out, sep="\t")
    np.testing.assert_allclose(actual["PIP"], expected["PIP"], atol=1e-6, rtol=0)
    assert actual["CREDIBLE_SET_INDEX"].tolist() == expected["CREDIBLE_SET_INDEX"].tolist()
