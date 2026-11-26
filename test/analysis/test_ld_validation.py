"""The same LD checks run before the Python and R fine-mapping backends."""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.analysis.coloc import _run_coloc_susie_python
from gwaslab_agent.analysis.ld_validation import read_ld_filelist, read_locus_ld
from gwaslab_agent.analysis.r import coloc as r_coloc
from gwaslab_agent.analysis.r import mesusie as r_mesusie
from gwaslab_agent.analysis.r import susie as r_susie
from gwaslab_agent.analysis.susie import _run_susie_rss_python
from gwaslab_agent.common.errors import InputError
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.matrix import read_matrix


@pytest.fixture
def locus_files(tmp_path):
    stats = pd.DataFrame({"SNPID": ["001", "rs2", "rs3"], "EA": "G", "NEA": "A",
                          "CHR": 1, "POS": [101, 102, 103], "BETA": [.2, -.04, .03], "SE": .03, "N": 1000})
    stats = stats.assign(BETA_1=stats.BETA, SE_1=stats.SE, BETA_2=stats.BETA, SE_2=stats.SE)
    stats.to_csv(tmp_path / "stats.tsv", sep="\t", index=False)
    (tmp_path / "order.tsv").write_text("001\nrs2\nrs3\n")
    matrix = np.array([[1, -.4, .1], [-.4, 1, -.2], [.1, -.2, 1]])
    np.savetxt(tmp_path / "matrix.tsv", matrix, delimiter="\t")
    entries = {"SNPID": "rs2", "LD_R_MATRIX": "matrix.tsv", "LOCUS_SUMSTATS": "stats.tsv",
               "SNPID_LIST": "order.tsv", "LD_STATISTIC": "r", "LD_ALLELE_CODING": "ea"}
    path = tmp_path / "filelist.tsv"
    pd.DataFrame([{**entries, "STUDY": "A", "SUBSTUDY": 1}]).to_csv(path, sep="\t", index=False)
    return path, stats, entries, matrix


@pytest.mark.parametrize("problem,reason", [("diagonal", "missing diagonal"), ("one-sided", "one-sided"),
                                           ("infinite", "non-finite"), ("out-of-range", "out-of-range")])
def test_explicit_fill_does_not_hide_invalid_correlations(locus_files, problem, reason):
    path, _, _, matrix = locus_files
    if problem == "diagonal":
        matrix[0, 0] = np.nan
    elif problem == "one-sided":
        matrix[0, 1] = np.nan
    else:
        matrix[0, 1] = matrix[1, 0] = np.inf if problem == "infinite" else -1.5
    np.savetxt(path.parent / "matrix.tsv", matrix, delimiter="\t")
    with pytest.raises(InputError, match=f"Locus rs2, study A:.*{reason}"):
        read_locus_ld(read_ld_filelist(path).iloc[0], path, fillldna=True, log=Log(verbose=False))


def test_legacy_warning_and_explicit_fill(locus_files):
    path, _, entries, matrix = locus_files
    entries.pop("LD_STATISTIC")
    pd.DataFrame([{**entries, "STUDY": "A"}]).to_csv(path, sep="\t", index=False)
    matrix[0, 1] = matrix[1, 0] = np.nan
    matrix_path = path.parent / "matrix.tsv"
    np.savetxt(matrix_path, matrix, delimiter="\t")
    matrix_path.write_text(matrix_path.read_text().replace("nan", "NA"))
    row = read_ld_filelist(path).iloc[0]
    log = Log(verbose=False)
    with pytest.raises(InputError, match="non-finite"):
        read_locus_ld(row, path, log=log)
    result = read_locus_ld(row, path, fillldna=True, log=log)
    assert result.matrix[0, 1] == result.matrix[1, 0] == 0
    assert result.matrix[1, 2] == -.2
    assert any("legacy LD input lacks LD_STATISTIC" in record["message"] for record in log.records)
    assert any("filled 1 missing off-diagonal LD pair" in record["message"] for record in log.records)


def _fit(backend, path, stats, *, log, fillldna=False):
    if backend == "python_susie":
        return _run_susie_rss_python(stats, filelist=str(path), fillldna=fillldna, log=log)
    if backend == "r_susie":
        return r_susie._run_susie_rss(stats, filelist=str(path), fillldna=fillldna, log=log)
    if backend == "python_coloc":
        return _run_coloc_susie_python(str(path), ns=(1000, 1000), fillldna=fillldna, log=log)
    if backend == "r_coloc":
        return r_coloc._run_coloc_susie(str(path), ns=(1000, 1000), fillldna=fillldna, log=log)
    return r_mesusie._run_mesusie(str(path), study_names=["A", "B"], fillldna=fillldna, log=log)


def _write_studies(backend, path, entries):
    rows = [{**entries, "STUDY": "A", "SUBSTUDY": 1}]
    if backend == "r_mesusie":
        rows.insert(0, {**entries, "STUDY": "B", "SUBSTUDY": 2})
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


@pytest.mark.parametrize("backend", ["python_susie", "r_susie", "python_coloc", "r_coloc", "r_mesusie"])
@pytest.mark.parametrize("problem", ["wrong_order", "squared", "nonfinite"])
def test_fits_share_ld_rejection(locus_files, monkeypatch, backend, problem):
    path, stats, entries, matrix = locus_files
    monkeypatch.setattr(r_susie, "require_tool", lambda *args, **kwargs: None)
    monkeypatch.setattr(r_susie, "require_r_package", lambda *args, **kwargs: None)
    monkeypatch.setattr(r_coloc, "require_tool", lambda *args, **kwargs: None)
    if problem == "wrong_order":
        (path.parent / "order.tsv").write_text("001\nrs3\nrs2\n")
        reason = "variant order"
    elif problem == "squared":
        entries["LD_STATISTIC"] = "r2"
        reason = "requires signed r"
    else:
        matrix[0, 1] = matrix[1, 0] = np.nan
        np.savetxt(path.parent / "matrix.tsv", matrix, delimiter="\t")
        reason = "non-finite"
    _write_studies(backend, path, entries)
    with pytest.raises(InputError, match=f"Locus rs2, study A:.*{reason}"):
        _fit(backend, path, stats, log=Log(verbose=False))


@pytest.mark.parametrize("backend", ["r_susie", "r_coloc", "r_mesusie"])
def test_r_receives_the_checked_matrix_and_canonical_ids(locus_files, monkeypatch, backend):
    path, stats, entries, matrix = locus_files
    monkeypatch.setattr(r_susie, "require_tool", lambda *args, **kwargs: None)
    monkeypatch.setattr(r_susie, "require_r_package", lambda *args, **kwargs: None)
    monkeypatch.setattr(r_coloc, "require_tool", lambda *args, **kwargs: None)

    matrix[0, 1] = matrix[1, 0] = np.nan
    np.savetxt(path.parent / "matrix.tsv", matrix, delimiter="\t")
    _write_studies(backend, path, entries)
    expected = np.nan_to_num(matrix)
    count = 2 if backend == "r_mesusie" else 1
    consumed = []

    class BackendReached(Exception):
        pass

    def inspect(script):
        paths = [json.loads(item) for item in re.findall(r'read.csv\(("[^"]+")', script)]
        assert len(paths) == count * 2
        for stats_path, matrix_path in zip(paths[::2], paths[1::2]):
            assert pd.read_csv(stats_path, sep="\t", dtype={"SNPID": str})["SNPID"].tolist() == ["001", "rs2", "rs3"]
            np.testing.assert_array_equal(read_matrix(matrix_path), expected)
        consumed.extend(paths)
        raise BackendReached

    def inspect_runner(_runner, *, script_content, **kwargs):
        inspect(script_content)

    def inspect_process(args, **kwargs):
        inspect(Path(args[1]).read_text())

    monkeypatch.setattr(r_susie.RScriptRunner, "execute", inspect_runner)
    monkeypatch.setattr(r_coloc, "run_process", inspect_process)
    with pytest.raises(BackendReached):
        _fit(backend, path, stats, fillldna=True, log=Log(verbose=False))
    assert all(not Path(path).exists() for path in consumed)


def test_mesusie_legacy_labels_map_only_to_known_studies(locus_files):
    path, _, entries, _ = locus_files
    for name in ("LD_STATISTIC", "LD_ALLELE_CODING", "SNPID_LIST"):
        entries.pop(name)
    rows = pd.DataFrame([{**entries, "LOCUS": "rs2", "STUDY": label} for label in ("B", "A")])
    log = Log(verbose=False)
    ordered, _, sizes = r_mesusie._mesusie_ld_inputs(
        "rs2", rows, path, study_names=["A", "B"], sizes=[1000, 2000], fillldna=False, log=log)
    assert ordered["STUDY"].tolist() == ["A", "B"]
    assert sizes == [1000, 2000]
    assert any("inferred input study order" in record["message"] for record in log.records)
    rows.loc[0, "STUDY"] = "C"
    with pytest.raises(InputError, match="one row per input study"):
        r_mesusie._mesusie_ld_inputs("rs2", rows, path, study_names=["A", "B"], sizes=None, fillldna=False, log=log)


def test_mesusie_rejects_effect_allele_mismatch_between_studies(locus_files):
    path, stats, entries, _ = locus_files
    stats.loc[0, ["EA", "NEA"]] = ["A", "G"]
    stats.to_csv(path.parent / "second.tsv", index=False, sep="\t")
    rows = pd.DataFrame([{**entries, "LOCUS": "rs2", "STUDY": "A", "SUBSTUDY": 1},
                         {**entries, "LOCUS": "rs2", "STUDY": "B", "SUBSTUDY": 2, "LOCUS_SUMSTATS": "second.tsv"}])
    with pytest.raises(InputError, match="Locus rs2, study B:.*alleles differ"):
        r_mesusie._mesusie_ld_inputs(
            "rs2", rows, path, study_names=["A", "B"], sizes=None, fillldna=False, log=Log(verbose=False))


def test_mesusie_rejects_conflicting_study_number_and_label(locus_files):
    path, _, entries, _ = locus_files
    rows = pd.DataFrame([{**entries, "LOCUS": "rs2", "STUDY": label, "SUBSTUDY": index}
                         for index, label in enumerate(["B", "A"], 1)])
    with pytest.raises(InputError, match="Locus rs2: SUBSTUDY 1 has STUDY 'B', expected 'A'"):
        r_mesusie._mesusie_ld_inputs(
            "rs2", rows, path, study_names=["A", "B"], sizes=[1000, 2000], fillldna=False, log=Log(verbose=False))
