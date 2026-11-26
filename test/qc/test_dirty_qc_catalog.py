"""Row-by-row checks of Basic QC on the dirty-row catalog in ``dirty_qc_cases.py``.

All catalog rows are written to one TSV and run through the public entry point
(``Sumstats(path, fmt="gwaslab").basic_check()``), once with ``remove=False`` and once with
``remove=True``. Each case is then checked on its own row, so one failing case names the input
that went wrong instead of failing a whole-table comparison.
"""
from __future__ import annotations

import csv
import math

import pandas as pd
import pytest
from dirty_qc_cases import CASES, COLUMNS, DEDUP_GROUPS, Case, dedup_rows, table_rows

from gwaslab_agent.schema import status
from gwaslab_agent.sumstats.sumstats import Sumstats


def _write(path, rows, *, newline="\n", bom=False, quote=False):
    with open(path, "w", newline="", encoding="utf-8-sig" if bom else "utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(COLUMNS), delimiter="\t", lineterminator=newline,
                                quoting=csv.QUOTE_ALL if quote else csv.QUOTE_MINIMAL)
        writer.writeheader()
        writer.writerows(rows)
    return path


def _run(path, **kwargs) -> pd.DataFrame:
    s = Sumstats(sumstats=str(path), fmt="gwaslab", other=["CASE"], verbose=False)
    s.basic_check(verbose=False, **kwargs)
    return s.data


@pytest.fixture(scope="module")
def catalog_path(tmp_path_factory):
    return _write(tmp_path_factory.mktemp("dirty") / "catalog.tsv", table_rows(CASES))


@pytest.fixture(scope="module")
def outputs(catalog_path):
    return {remove: _run(catalog_path, remove=remove) for remove in (False, True)}


def _rows(data: pd.DataFrame, case_id: str) -> pd.DataFrame:
    return data[data["CASE"].astype(str) == case_id]


def _status_names(data: pd.DataFrame, name: str) -> pd.Series:
    return status.get(data["STATUS"], name).astype(object)


def _same(observed, expected) -> bool:
    if expected is None:
        return observed is None or pd.isna(observed)
    if observed is None or (not isinstance(observed, str) and pd.isna(observed)):
        return False
    if isinstance(expected, float):
        return math.isclose(float(observed), expected, rel_tol=1e-9, abs_tol=0.0)
    if isinstance(expected, int):
        return float(observed) == expected
    return str(observed) == str(expected)


def _check_row(data: pd.DataFrame, case: Case) -> list:
    row = _rows(data, case.id)
    problems = []
    for key, expected in case.expect.items():
        if key.startswith("status."):
            observed = _status_names(row, key.split(".", 1)[1]).iloc[0]
        elif key not in row.columns:
            observed = f"<column {key} dropped>"
        else:
            observed = row[key].iloc[0]
        if not _same(observed, expected):
            problems.append(f"{key}: expected {expected!r}, got {observed!r}")
    return problems


def _params():
    for remove, mode in ((False, "keep"), (True, "remove")):
        for case in CASES:
            marks = ([pytest.mark.xfail(reason=case.issue, strict=True)]
                     if case.issue and mode in case.issue_modes else [])
            yield pytest.param(case, remove, id=f"{mode}-{case.id}", marks=marks)


@pytest.mark.parametrize("case,remove", list(_params()))
def test_dirty_row(outputs, case: Case, remove: bool):
    data = outputs[remove]
    n = len(_rows(data, case.id))
    removed = case.removed == "always" or (remove and case.removed == "remove")
    label = f"[{case.basis}] {case.note} (remove={remove})"
    if removed:
        assert n == 0, f"{label}: expected the row to be removed, it was kept"
        return
    assert n == 1, f"{label}: expected one output row, got {n}"
    problems = _check_row(data, case)
    assert not problems, f"{label}: " + "; ".join(problems)


def test_clean_columns_survive(outputs):
    """No statistic column is dropped: every column has valid values in most rows."""
    for remove, data in outputs.items():
        missing = [c for c in COLUMNS if c not in data.columns]
        assert not missing, f"remove={remove}: columns dropped: {missing}"


@pytest.mark.parametrize("variant", ["crlf", "bom", "quoted"])
def test_file_encoding_does_not_change_qc(tmp_path, outputs, variant):
    """Windows line ends, a UTF-8 BOM or quoted fields give the same QC result as a plain file."""
    kw = {"crlf": {"newline": "\r\n"}, "bom": {"bom": True}, "quoted": {"quote": True}}[variant]
    path = _write(tmp_path / f"{variant}.tsv", table_rows(CASES), **kw)
    data = _run(path, remove=False)
    expected = outputs[False]
    assert list(data.columns) == list(expected.columns)
    pd.testing.assert_frame_equal(data.reset_index(drop=True), expected.reset_index(drop=True))


@pytest.mark.parametrize("group", DEDUP_GROUPS, ids=[g.id for g in DEDUP_GROUPS])
def test_dedup_group(tmp_path, group):
    data = _run(_write(tmp_path / f"{group.id}.tsv", dedup_rows(group)), remove=True, remove_dup=True)
    survivors = sorted(data["CASE"].astype(str))
    assert survivors == sorted(group.survivors), f"[{group.basis}] {group.note}: survivors {survivors}"
    for case_id, dup in group.survivors.items():
        observed = _status_names(_rows(data, case_id), "dup").iloc[0]
        assert observed == dup, f"[{group.basis}] {group.note}: row {case_id} dup={observed!r}, expected {dup!r}"


def test_dedup_repeated_p_zero_writes_no_column(tmp_path):
    """Two rows with P = 0: the larger MLOG10P (900) is kept as given; no Z/P_MANTISSA/P_EXPONENT is added."""
    group = next(g for g in DEDUP_GROUPS if g.id == "dup-p-zero")
    data = _run(_write(tmp_path / "pzero.tsv", dedup_rows(group)), remove=True, remove_dup=True)
    assert data["MLOG10P"].tolist() == [900.0]
    assert not {"P_MANTISSA", "P_EXPONENT"} & set(data.columns)

