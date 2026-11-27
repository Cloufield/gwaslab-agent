"""Output equality of the polars ``qc/fix_sumstats`` functions with the frozen pandas copy.

ARCHITECTURE.md §7.1 gate: identical output on the test fixtures. The pandas
implementations as they were before step 8 live in ``_fix_sumstats_pandas_ref.py``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import _fix_sumstats_pandas_ref as ref
from _equality import RAW, assert_equivalent, make_sumstats
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.sumstats.load import _preformat
from gwaslab_agent.qc.fix_allele import fix_allele
from gwaslab_agent.qc.fix_chr_pos import fix_chr
from gwaslab_agent.qc.fix_sumstats import _allele_pair, fix_id, remove_dup
from gwaslab_agent.qc.sort import sort_coordinate
from gwaslab_agent.schema.chromosomes import Chromosomes
from gwaslab_agent.schema import status
from gwaslab_agent.schema.status import from_legacy, get_field, to_legacy

FIXTURES = {
    "dirty": dict(sumstats=str(RAW / "dirty_sumstats.tsv"), fmt="gwaslab", other=["NOTE"]),
    "realistic": dict(sumstats=str(RAW / "realistic_sumstats.tsv"), fmt="gwaslab"),
    "target": dict(sumstats=str(RAW / "target_sumstats.tsv"), fmt="gwaslab"),
    "to_harmonize": dict(sumstats=str(RAW / "to_harmonize.tsv"), fmt="gwaslab"),
    "duplicate": dict(sumstats=str(RAW / "duplicate.tsv"), rsid="rsID", snpid="SNP", chrom="CHR",
                      pos="POS", ref="REF", alt="ALT", eaf="Frq", beta="BETA", se="SE", p="P"),
    "fixid": dict(sumstats=str(RAW / "fixid.tsv"), snpid="SNPID"),
}


def _legacy(df: pd.DataFrame) -> pd.DataFrame:
    """Fixtures carry 7-digit STATUS (the pandas reference's form); ``run_both`` converts."""
    return df.assign(STATUS=to_legacy(df["STATUS"]).set_axis(df.index).array)


def _load(name: str) -> pd.DataFrame:
    return _legacy(_preformat(log=Log(), **FIXTURES[name]))


@pytest.fixture(scope="module")
def frames() -> dict[str, pd.DataFrame]:
    out = {name: _load(name) for name in FIXTURES}
    out["synthetic_dirty"] = _legacy(make_sumstats(20_000, dirty=True, seed=3))
    out["synthetic_clean"] = _legacy(make_sumstats(20_000, dirty=False, seed=4))
    return out


ALL = list(FIXTURES) + ["synthetic_dirty", "synthetic_clean"]
WITH_CHR = [n for n in ALL if n != "fixid"]


@pytest.mark.parametrize("name", WITH_CHR)
@pytest.mark.parametrize("kwargs", [{}, {"remove": True}, {"skip_status": True}])
def test_fix_chr(frames, name, kwargs):
    assert_equivalent(fix_chr, ref.fix_chr, frames[name], **kwargs)


def test_fix_chr_labels_beyond_legacy():
    """Labels the legacy reference left invalid: M for MT, leading zeros, a zero fraction."""
    labels = ["Mt", "M", "chrM", "chr01", "01", "1.0", "chrX"]
    df = pd.DataFrame({"CHR": pd.Series(labels, dtype="string"), "STATUS": status.new(len(labels))})
    out = fix_chr(df, remove=True, log=Log(verbose=False))
    assert out["CHR"].tolist() == [25, 25, 25, 1, 1, 1, 23]
    assert (status.get(out["STATUS"], "chr") == "valid").all()


@pytest.mark.parametrize("chr_values", [
    ["1", "chrX", "x", "-1", "0", None, "300", "chr23", "Y"],
    ["1", "2", "22"],
    ["chr1", "chr2"],
])
def test_fix_chr_labels(chr_values):
    n = len(chr_values)
    df = pd.DataFrame({
        "CHR": pd.Series(chr_values, dtype="string"),
        "POS": pd.Series(range(1, n + 1), dtype="Int64"),
        "STATUS": pd.Series([1999999] * n, dtype="Int64"),
    }).set_axis(pd.Index(range(10, 10 + 2 * n, 2)), axis=0)
    for kwargs in ({}, {"remove": True}):
        assert_equivalent(fix_chr, ref.fix_chr, df, **kwargs)
        assert_equivalent(fix_chr, ref.fix_chr, df.assign(CHR=df["CHR"].astype(object)), **kwargs)


def test_fix_chr_species():
    chroms = Chromosomes(species="chicken")
    labels = ["24", "Z", "chrZ", "W", "CHRw", "MT", "chrX", "33"]
    df = pd.DataFrame({
        "CHR": pd.Series(labels, dtype="string"),
        "STATUS": from_legacy(pd.Series([4699999] * len(labels), dtype="Int64")),
    })
    out = fix_chr(df, chromosomes=chroms, remove=True, log=Log())
    assert out["CHR"].tolist() == [24, 29, 29, 30, 30, 31]
    assert get_field(out["STATUS"], "chr").eq("valid").all()

    retained = fix_chr(df, chromosomes=chroms, log=Log())
    assert pd.isna(retained.loc[6, "CHR"])
    assert get_field(retained["STATUS"], "chr").tolist() == ["valid"] * 6 + ["invalid"] * 2


@pytest.mark.parametrize("labels", [["1", "26", "300"], [1, 26, 300], ["chr1", "26", "300"]])
def test_fix_chr_remove_drops_numeric_labels_outside_species(labels):
    """v5 divergence from the frozen reference: with every label numeric, the reference skipped
    the species check of ``remove=True`` and kept CHR 26 and 300 (STATUS chr invalid). v5 removes
    them whatever the other labels look like (maintainer decision, L2 qc review)."""
    df = pd.DataFrame({"CHR": labels, "STATUS": status.new(3)})
    out = fix_chr(df, remove=True, log=Log(verbose=False))
    assert out["CHR"].tolist() == [1]
    assert get_field(out["STATUS"], "chr").tolist() == ["valid"]
    if all(str(v).isdigit() for v in labels):
        legacy = ref.fix_chr(_legacy(df), remove=True, log=Log(verbose=False), verbose=False)
        assert legacy["CHR"].tolist() == [1, 26, 300]  # the reference's behaviour, kept for the record


def test_fix_chr_int_input(frames):
    df = frames["synthetic_clean"].assign(CHR=lambda d: d["CHR"].astype("int64"),
                                          STATUS=lambda d: d["STATUS"].astype("int64"))
    assert_equivalent(fix_chr, ref.fix_chr, df)


def _fixed_chr(df: pd.DataFrame) -> pd.DataFrame:
    return ref.fix_chr(df, log=Log(), verbose=False)


def _whole_pos(df: pd.DataFrame) -> pd.DataFrame:
    """v5 divergence: ``sort_coordinate`` (also used by ``remove_dup``) makes a fractional POS
    (13.5, 13.00000001) missing, as ``fix_pos`` does; the frozen reference floored it to 13.
    Parity is compared on input without fractional positions; ``test_sort_coordinate_fractional_pos``
    checks the v5 behaviour."""
    num = pd.to_numeric(df["POS"], errors="coerce")
    fractional = (num.notna() & (num != np.floor(num))).to_numpy()
    return df.assign(POS=df["POS"].where(~fractional)) if fractional.any() else df


def _one_allele_pair_per_id(df: pd.DataFrame) -> pd.DataFrame:
    """v5 divergence: SNPID and rsID duplicates must also share the allele pair (in either order),
    so rows with one ID and different alleles (a multiallelic site) are left to the 'm' rule;
    the frozen reference removed them by ID alone. Parity is compared without such IDs;
    ``test_remove_dup_id_shared_by_different_alleles`` checks the v5 behaviour."""
    if not {"EA", "NEA"} <= set(df.columns):
        return df
    pair = pd.Series(_allele_pair(df["EA"], df["NEA"]), index=df.index)
    keep = np.ones(len(df), dtype=bool)
    for col in ("SNPID", "rsID"):
        if col in df.columns:
            ids = df[col].astype("string")
            n_pairs = pair.groupby(ids.to_numpy(), dropna=True).transform("nunique")
            keep &= ~(ids.notna() & (n_pairs.reindex(df.index) > 1)).to_numpy()
    return df.loc[keep]


@pytest.mark.parametrize("name", WITH_CHR)
@pytest.mark.parametrize("reindex", [True, False])
@pytest.mark.parametrize("fixed", [True, False])
def test_sort_coordinate(frames, name, reindex, fixed):
    df = _fixed_chr(frames[name]) if fixed else frames[name]
    assert_equivalent(sort_coordinate, ref.sort_coordinate, _whole_pos(df), reindex=reindex)


def test_sort_coordinate_fractional_pos():
    """A fractional POS becomes missing (sorted last), as in fix_pos; whole floats are kept."""
    df = pd.DataFrame({"CHR": [1, 1, 1], "POS": [13.5, 2.0, 7.0]})
    out = sort_coordinate(df, log=Log(verbose=False))
    assert out["POS"].tolist()[:2] == [2, 7] and pd.isna(out["POS"].iloc[2])


def test_sort_coordinate_na_and_ties():
    df = pd.DataFrame({
        "CHR": pd.Series([2, None, 1, 1, 2, None, 1], dtype="Int64"),
        "POS": pd.Series([5, 1, None, 3, 5, None, 3], dtype="Int64"),
        "X": list("abcdefg"),
    }).set_axis([7, 3, 9, 1, 0, 5, 2], axis=0)
    for reindex in (True, False):
        assert_equivalent(sort_coordinate, ref.sort_coordinate, df, reindex=reindex)
    as_float = df.assign(POS=df["POS"].astype("float64"))  # whole floats (fractional: see _whole_pos)
    assert_equivalent(sort_coordinate, ref.sort_coordinate, as_float)
    as_cat = df.assign(CHR=pd.Categorical(["2", None, "10", "10", "2", None, "10"]))
    assert_equivalent(sort_coordinate, ref.sort_coordinate, as_cat)


WITH_ALLELES = [n for n in ALL if n != "fixid"]


@pytest.mark.parametrize("name", WITH_ALLELES)
@pytest.mark.parametrize("remove", [False, True])
def test_fix_allele(frames, name, remove):
    assert_equivalent(fix_allele, ref.fix_allele, frames[name], remove=remove)


@pytest.mark.parametrize("as_object", [False, True])
def test_fix_allele_edge_alleles(as_object):
    ea = ["A", "a", "AT", "", None, "<CN0>", "N", "g", "ACGT", "T", "*", "Tt"]
    nea = ["G", "A", "A", "C", "G", "<CN1>", None, "G", "A", "T", "A", "T"]
    df = pd.DataFrame({
        "EA": pd.Series(ea, dtype=object if as_object else "category"),
        "NEA": pd.Series(nea, dtype=object if as_object else "category"),
        "STATUS": pd.Series([1999999, 1999949, 1999999, 1999999, 1999999, 1999999,
                             1999999, 1999999, 1999999, 1999999, 1999999, 1999999], dtype="Int64"),
    }).set_axis(list(range(100, 112)), axis=0)
    for remove in (False, True):
        assert_equivalent(fix_allele, ref.fix_allele, df, remove=remove)


@pytest.mark.parametrize("name", WITH_CHR)
@pytest.mark.parametrize("kwargs", [
    {}, {"keep": "last"}, {"keep": "none"}, {"mode": "s"}, {"mode": "r"}, {"mode": "c"},
    {"mode": "dmn"}, {"keep_col": None}, {"keep_col": "BETA", "keep_ascend": False},
    {"remove_na": True}, {"keep_col": "NOT_A_COLUMN"},
])
@pytest.mark.parametrize("fixed", [True, False])
def test_remove_dup(frames, name, kwargs, fixed):
    df = _fixed_chr(frames[name]) if fixed else frames[name]
    if kwargs.get("keep_col") == "BETA" and "BETA" not in df.columns:
        pytest.skip("no BETA")
    assert_equivalent(remove_dup, ref.remove_dup, _one_allele_pair_per_id(_whole_pos(df)), **kwargs)


def test_remove_dup_falsy_and_na_keys():
    df = pd.DataFrame({
        "SNPID": pd.Series(["a", "a", None, None, "b", "c", "c", "d"], dtype="string[pyarrow]"),
        "rsID": pd.Series(["rs1", "rs2", "rs3", "rs3", None, None, "rs9", "rs9"], dtype="string[pyarrow]"),
        "CHR": pd.Series([1, 1, 0, 0, None, None, 2, 2], dtype="Int64"),
        "POS": pd.Series([5, 5, 7, 7, 9, 9, 0, 0], dtype="Int64"),
        "EA": pd.Categorical(["A", "A", "", "", "C", "C", "G", "G"]),
        "NEA": pd.Categorical(["G", "G", "T", "T", None, None, "A", "A"]),
        "P": [0.5, 0.1, None, 0.2, 0.3, 0.3, 0.4, 0.4],
        "STATUS": pd.Series([1999999] * 8, dtype="Int64"),
    }).set_axis([3, 1, 4, 11, 5, 9, 2, 6], axis=0)
    for keep in ("first", "last", "none"):
        for mode in ("dm", "c", "m", "dmn", "sr"):  # SNPID "c" has two allele pairs: ID modes diverge
            frame = df if mode in ("c", "m") else _one_allele_pair_per_id(df)
            assert_equivalent(remove_dup, ref.remove_dup, frame, keep=keep, mode=mode)
    # several P == 0: v5 diverges from the reference, which wrote MLOG10P, Z, P_MANTISSA and
    # P_EXPONENT into the table (maintainer decision, L2 qc review); the kept rows are the same.
    zero_p = _one_allele_pair_per_id(df.assign(P=[0.0, 0.0, 0.1, 0.2, 0.0, 0.3, 0.4, 0.4], BETA=0.1, SE=0.01))
    v5 = zero_p.assign(STATUS=from_legacy(zero_p["STATUS"], ea=zero_p["EA"], nea=zero_p["NEA"]).set_axis(zero_p.index).array)
    out = remove_dup(v5, log=Log(verbose=False))
    legacy = ref.remove_dup(zero_p, log=Log(verbose=False), verbose=False)
    assert list(out.columns) == list(zero_p.columns)
    assert {"MLOG10P", "Z", "P_MANTISSA", "P_EXPONENT"} <= set(legacy.columns)
    assert out["SNPID"].tolist() == legacy["SNPID"].tolist()


def test_remove_dup_repeated_zero_p_keeps_user_mlog10p():
    """With two or more P = 0, the record with the largest MLOG10P is kept, and no column is
    written: the user's MLOG10P (400 and 900, e.g. from a log-scale P) is not replaced."""
    df = pd.DataFrame({"SNPID": ["a", "a", "b"], "CHR": [1, 1, 1], "POS": [100, 100, 200], "EA": ["A"] * 3,
                       "NEA": ["G"] * 3, "BETA": [0.5, 0.9, 0.1], "SE": [0.01, 0.01, 0.02],
                       "P": [0.0, 0.0, 0.1], "MLOG10P": [400.0, 900.0, 1.0], "STATUS": status.new(3)})
    before = df.copy(deep=True)
    out = remove_dup(df, log=Log(verbose=False))
    assert list(out.columns) == list(df.columns)
    assert out["BETA"].tolist() == [0.9, 0.1] and out["MLOG10P"].tolist() == [900.0, 1.0]
    pd.testing.assert_frame_equal(df, before)
    # without MLOG10P a temporary -log10(P) from BETA/SE ranks them: |0.9/0.01| > |0.5/0.01|
    out = remove_dup(df.drop(columns=["MLOG10P"]), log=Log(verbose=False))
    assert out["BETA"].tolist() == [0.9, 0.1] and "MLOG10P" not in out.columns and "Z" not in out.columns


FIX_ID_KWARGS = [
    {}, {"fixchrpos": True}, {"fixchrpos": True, "overwrite": True}, {"fixeanea": True},
    {"fixeanea": True, "fixeanea_flip": True}, {"fixeanea": True, "overwrite": True},
    {"fixsep": True}, {"fixprefix": True}, {"reversea": True}, {"fixid": True},
    {"fixid": True, "forcefixid": True}, {"fixid": True, "overwrite": True},
    {"reversea": True, "fixeanea": True, "fixchrpos": True},
    {"fixchrpos": True, "fixeanea": True, "fixsep": True, "fixprefix": True, "fixid": True},
]


def _assert_fix_id(df, kwargs):
    try:
        ref.fix_id(df.copy(deep=True), log=Log(), verbose=False, **kwargs)
    except Exception as exc:  # noqa: BLE001 - both must fail the same way
        with pytest.raises(type(exc)):
            fix_id(df, log=Log(), **kwargs)
        return
    assert_equivalent(fix_id, ref.fix_id, df, **kwargs)


@pytest.mark.parametrize("name", ALL)
@pytest.mark.parametrize("kwargs", FIX_ID_KWARGS)
def test_fix_id(frames, name, kwargs):
    _assert_fix_id(frames[name], kwargs)


@pytest.mark.parametrize("drop", [["CHR"], ["POS"], ["CHR", "POS"], ["EA"], ["NEA"], ["EA", "NEA"],
                                  ["SNPID"], ["rsID"]])
@pytest.mark.parametrize("kwargs", FIX_ID_KWARGS)
def test_fix_id_missing_columns(frames, drop, kwargs):
    df = frames["synthetic_dirty"].head(3000).drop(columns=drop)
    # rows without CHR/POS so that values are filled from the IDs
    if "CHR" in df.columns and "POS" in df.columns:
        df.loc[df.index[::3], ["CHR", "POS"]] = pd.NA
    _assert_fix_id(df, kwargs)


def test_fix_id_edge_ids():
    df = pd.DataFrame({
        "SNPID": pd.Series(["1:100:A:G", "chr2_200_c_t", "X-300-AT-A", "NA", "", None, "rs5", "1:2:3",
                            "CHR3:400:G:C", "chrchr1:1:A:G"], dtype=object),
        "rsID": pd.Series(["rs1", "RS2", "1:100_A_G", ".", None, "rs6x", "chr7:700:A:C", "na", "rs9", "rs10"],
                          dtype=object),
        "CHR": pd.Series([None, None, 23, None, None, 1, None, 1, None, None], dtype="Int64"),
        "POS": pd.Series([None, None, 300, None, None, 6, None, 8, None, None], dtype="Int64"),
        "EA": pd.Categorical(["G", None, "A", "A", "C", None, "A", "G", None, "G"]),
        "NEA": pd.Categorical(["A", None, "AT", "G", "T", None, "C", "A", None, "A"]),
        "STATUS": pd.Series([1999999, 1999999, 1960099, 1999999, 1999999, 1999999, 1999999, 1999999,
                             1999999, 1999999], dtype="Int64"),
    }).set_axis(list(range(20, 30)), axis=0)
    for kwargs in FIX_ID_KWARGS:
        _assert_fix_id(df, kwargs)


@pytest.mark.parametrize("id_col", ["rsID", "SNPID"])
def test_remove_dup_id_shared_by_different_alleles(id_col):
    """An ID shared by different alleles is a multiallelic site, not a duplicate: 'd' keeps both,
    'dm' removes the higher P and flags the kept row multiallelic. The same ID with the same
    alleles, also with EA and NEA swapped, is still a duplicate. (GCST90013445: 399 rsIDs.)"""
    df = pd.DataFrame({id_col: ["rs1", "rs1", "rs3", "rs3", "rs2"], "CHR": [1] * 5,
                       "POS": [1000, 1000, 3000, 3000, 2000], "EA": ["C", "T", "G", "A", "A"],
                       "NEA": ["A", "A", "A", "G", "G"], "P": [1e-40, 0.6, 1e-20, 2e-20, 1e-6],
                       "STATUS": status.new(5)})

    def kept(mode):
        out = remove_dup(df.copy(), mode=mode, log=Log(verbose=False))
        return dict(zip(zip(out[id_col], out["EA"]), status.get(out["STATUS"], "dup")))

    assert kept("d") == {("rs1", "C"): "unique", ("rs1", "T"): "unique", ("rs2", "A"): "unique",
                         ("rs3", "G"): "duplicate_kept"}
    assert kept("dm") == {("rs1", "C"): "multiallelic", ("rs2", "A"): "unique", ("rs3", "G"): "duplicate_kept"}
    no_alleles = remove_dup(df.drop(columns=["EA", "NEA"]), mode="d", log=Log(verbose=False))
    assert no_alleles[id_col].tolist() == ["rs1", "rs2", "rs3"]  # without alleles: by ID alone, as before
