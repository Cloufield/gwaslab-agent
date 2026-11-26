"""Invariants of ``basic_check`` on the dirty-row catalog (``dirty_qc_cases.py``).

The catalog tests check each row against a hand-written outcome. These tests check properties
that must hold for any input: row order, splitting the table, rerunning QC, the input route and
the row-removal log do not change the result, and every kept row agrees with its STATUS.
"""
from __future__ import annotations

import csv
import gzip

import numpy as np
import pandas as pd
import pytest
from dirty_qc_cases import CASES, COLUMNS, table_rows

from gwaslab_agent.schema import status
from gwaslab_agent.sumstats.sumstats import Sumstats

ROWS = table_rows(CASES)
ACGT = set("ACGT")
FIELDS = ("snpid", "rsid", "chr", "pos", "allele", "stats", "dup", "fixed")


def _write(path, rows, opener=open):
    with opener(path, "wt", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(COLUMNS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _qc(source, **kwargs) -> Sumstats:
    s = Sumstats(sumstats=source if isinstance(source, pd.DataFrame) else str(source), fmt="gwaslab",
                 other=["CASE"], verbose=False)
    s.basic_check(verbose=False, **kwargs)
    return s


def _canonical(data: pd.DataFrame) -> pd.DataFrame:
    """The table keyed by CASE with STATUS split into named fields, independent of row order."""
    out = data.assign(CASE=data["CASE"].astype(str)).set_index("CASE").sort_index()
    for name in FIELDS:
        out[f"STATUS.{name}"] = status.get(out["STATUS"], name).astype(str)
    out = out.drop(columns="STATUS")
    return out.astype({c: object for c in out.columns if isinstance(out[c].dtype, pd.CategoricalDtype)})


def _assert_same(a: pd.DataFrame, b: pd.DataFrame, what: str):
    a, b = _canonical(a), _canonical(b)
    assert list(a.index) == list(b.index), f"{what}: kept rows differ: {sorted(set(a.index) ^ set(b.index))}"
    assert list(a.columns) == list(b.columns), f"{what}: columns differ"
    for col in a.columns:
        x, y = a[col], b[col]
        same = (x.isna() & y.isna()) | (x == y).fillna(False)
        if not same.all():
            bad = list(x.index[~same])[:5]
            raise AssertionError(f"{what}: column {col} differs for {bad}: {x[bad].tolist()} vs {y[bad].tolist()}")


@pytest.fixture(scope="module", params=[False, True], ids=["keep", "remove"])
def reference(request, tmp_path_factory):
    path = _write(tmp_path_factory.mktemp("inv") / "catalog.tsv", ROWS)
    return request.param, path, _qc(path, remove=request.param)


@pytest.mark.parametrize("seed", [1, 2])
def test_row_order_does_not_matter(tmp_path, reference, seed):
    remove, _, base = reference
    shuffled = [ROWS[i] for i in np.random.default_rng(seed).permutation(len(ROWS))]
    out = _qc(_write(tmp_path / "shuffled.tsv", shuffled), remove=remove)
    _assert_same(base.data, out.data, f"shuffled (seed {seed})")


def test_output_is_sorted(reference):
    _, _, base = reference
    keys = base.data[["CHR", "POS"]].astype("float64").fillna(np.inf).to_numpy()
    order = np.lexsort((keys[:, 1], keys[:, 0]))
    assert (order == np.arange(len(order))).all(), "output is not sorted by CHR, POS"


def test_halves_give_the_same_rows(tmp_path, reference):
    """Each row's outcome depends on that row only (no deduplication here)."""
    remove, _, base = reference
    half = len(ROWS) // 2
    parts = [_qc(_write(tmp_path / f"part{i}.tsv", rows), remove=remove).data
             for i, rows in enumerate((ROWS[:half], ROWS[half:]))]
    _assert_same(base.data, pd.concat(parts, ignore_index=True), "two halves")


def test_second_basic_check_changes_nothing(reference):
    remove, path, base = reference
    again = _qc(path, remove=remove)
    again.basic_check(remove=remove, verbose=False)
    _assert_same(base.data, again.data, "basic_check twice")


@pytest.mark.parametrize("route", ["gzip", "dataframe"])
def test_input_route_does_not_matter(tmp_path, reference, route):
    remove, _, base = reference
    if route == "gzip":
        source = _write(tmp_path / "catalog.tsv.gz", ROWS, opener=gzip.open)
    else:
        source = pd.read_csv(_write(tmp_path / "c.tsv", ROWS), sep="\t", dtype=str)
    _assert_same(base.data, _qc(source, remove=remove).data, f"input via {route}")


def test_removed_rows_are_logged_with_a_reason(reference):
    _, _, base = reference
    step = next(st for st in base.meta["gwaslab"]["steps"] if st["op"].endswith("basic_check"))
    events = [e for e in step["events"] if e["kind"] == "rows_removed"]
    removed = len(ROWS) - len(base.data)
    assert (step["rows_in"], step["rows_out"]) == (len(ROWS), len(base.data))
    logged = sum(e["n"] for e in events)
    assert logged == removed, f"log reports {logged} removed rows, the table lost {removed}: {events}"
    assert all(e["reason"] for e in events if e["n"]), f"removal without a reason: {events}"


def test_kept_rows_agree_with_status(reference):
    _, _, base = reference
    d = base.data
    field = {name: status.get(d["STATUS"], name).astype(str) for name in FIELDS}
    ea, nea = d["EA"].astype(str), d["NEA"].astype(str)
    problems = []

    def check(mask, ok, what):
        bad = d.loc[mask & ~ok, "CASE"].astype(str).tolist()
        if bad:
            problems.append(f"{what}: {bad}")

    acgt_ea = ea.map(lambda a: set(a) <= ACGT and a != "")
    acgt_nea = nea.map(lambda a: set(a) <= ACGT and a != "")
    check(field["allele"] == "snp", (ea.str.len() == 1) & (nea.str.len() == 1) & acgt_ea & acgt_nea & (ea != nea),
          "allele=snp without two different single bases")
    check(field["allele"] == "insertion", (nea.str.len() == 1) & (ea.str.len() > 1) & acgt_ea & acgt_nea,
          "allele=insertion with the wrong lengths")
    check(field["allele"] == "deletion", (ea.str.len() == 1) & (nea.str.len() > 1) & acgt_ea & acgt_nea,
          "allele=deletion with the wrong lengths")
    check(field["allele"] == "mnp", (ea.str.len() == nea.str.len()) & (ea.str.len() > 1),
          "allele=mnp with unequal lengths")
    chrom = d["CHR"].astype("Float64")
    check(field["chr"] == "valid", chrom.between(1, 25).fillna(False), "chr=valid outside 1-25")
    pos = d["POS"].astype("Float64")
    check(field["pos"] == "valid", ((pos > 0) & (pos < 250_000_000)).fillna(False), "pos=valid outside bounds")
    check(field["pos"] == "invalid", pos.isna(), "pos=invalid with a position")
    check(field["fixed"].str.contains("normalized"), field["allele"].isin(["snp", "insertion", "deletion"]),
          "normalized row not reclassified")
    for col, lo, hi in (("P", 0, 1), ("EAF", 0, 1), ("SE", 0, np.inf), ("BETA", -100, 100), ("N", 0, 2**31 - 1)):
        check(pd.Series(True, index=d.index), d[col].astype("Float64").between(lo, hi).fillna(False),
              f"{col} outside [{lo}, {hi}]")
    assert not problems, "; ".join(problems)
