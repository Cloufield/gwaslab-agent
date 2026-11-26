"""v5 STATUS core (schema/status): registry, named API, presets, legacy and hm_code conversion."""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from gwaslab_agent.schema import status
from gwaslab_agent.schema.status import FIELDS, LEGACY_MERGES

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "golden"))
import status_cases  # noqa: E402

I64 = "Int64"


def _golden_codes() -> pd.Series:
    cols = [status_cases.read_snapshot(n)[c] for n in status_cases.CASES
            for c in status_cases.read_snapshot(n).columns]
    return pd.Series(pd.concat(cols).dropna().unique(), dtype=I64)


def _all_legacy(build=19) -> pd.Series:
    return pd.Series([build * 10 ** 5 + int("".join(map(str, d))) for d in itertools.product(range(10), repeat=5)],
                     dtype=I64)


def _digit(codes, k):
    return (codes // 10 ** (7 - k)) % 10


# --- layout ------------------------------------------------------------------------------

def test_fields_do_not_overlap_and_fit_int64():
    used = 0
    for f in FIELDS.values():
        bits = f.mask << f.shift
        assert used & bits == 0, f"{f.name} overlaps"
        used |= bits
        assert max(f.values.values()) <= f.mask, f"{f.name} value too large"
    assert used == (1 << 64) - 1
    assert (7 << FIELDS["version"].shift) < 2 ** 63  # version 1-7 stays positive


def test_new_status_is_version_only():
    s = status.new(3)
    assert str(s.dtype) == I64 and (s == 1 << 60).all()
    assert (status.decode(s).drop(columns=["stats", "filled", "fixed"]) == "unchecked").all().all()


# --- named API ---------------------------------------------------------------------------

def test_set_get_is():
    s = status.new(3)
    s = status.set(s, [True, True, False], chr="valid", pos="valid", allele="snp")
    s = status.set(s, [True, False, False], align="flip", source="fasta")
    assert list(status.get(s, "align").astype(str)) == ["flip", "unchecked", "unchecked"]
    assert list(status.is_(s, preset="coords_ok")) == [True, True, False]
    assert list(status.is_(s, align=["flip", "match"])) == [True, False, False]
    s = status.set(s, [True, False, False], align="match", fixed={"swapped"})
    s = status.set(s, [True, False, False], fixed="normalized")
    assert status.get(s, "fixed")[0] == "swapped|normalized"
    assert list(status.is_(s, fixed="none")) == [False, True, True]


def test_upstream_write_resets_downstream_only_where_changed():
    s = status.new(2)
    s = status.set(s, chr="valid", pos="valid", allele="snp", snpid="built_full", rsid="original")
    s = status.set(s, align="match", source="fasta", strand="forward", panel="concordant", dup="unique")
    s2 = status.set(s, [True, False], pos="invalid")
    row0, row1 = status.decode(s2).iloc[0], status.decode(s2).iloc[1]
    assert (row0[["align", "source", "strand", "panel", "dup", "snpid"]] == "unchecked").all()
    assert row0["rsid"] == "original" and row0["allele"] == "snp"
    assert row1["align"] == "match" and row1["snpid"] == "built_full"
    s3 = status.set(s, pos="valid")  # same value: nothing reset
    assert (s3 == s).all()
    s4 = status.set(s, align="flip")  # align resets strand only
    assert status.get(s4, "strand")[0] == "unchecked" and status.get(s4, "panel")[0] == "concordant"


def test_data_changed_resets_on_every_written_row_and_resets_false_keeps_them():
    s = status.set(status.new(1), build="hg19", chr="valid", pos="valid", allele="snp", snpid="built_full")
    s = status.set(s, align="rc", source="fasta", strand="forward", dup="unique")
    assert status.get(status.set(s, build="hg38"), "align")[0] == "rc"  # naming the build moves nothing
    row = status.decode(status.set(s, pos="valid", data_changed=True)).iloc[0]  # same value, new data
    assert (row[["align", "source", "strand", "dup", "snpid"]] == "unchecked").all()
    kept = status.decode(status.set(s, align="match", fixed="rc", resets=False)).iloc[0]
    assert kept["strand"] == "forward" and kept["align"] == "match" and kept["fixed"] == "rc"


def test_na_rows_are_never_written_or_matched():
    s = pd.Series([1 << 60, pd.NA], dtype=I64)
    out = status.set(s, chr="valid")
    assert out.isna().tolist() == [False, True]
    assert status.is_(out, chr="valid").tolist() == [True, False]


@pytest.mark.parametrize("kwargs", [dict(chrom="valid"), dict(chr="good"), dict(fixed="nope"),
                                    dict(version="v1")])
def test_bad_names_raise(kwargs):
    with pytest.raises(ValueError):
        status.set(status.new(1), **kwargs)


def test_unknown_preset_raises():
    with pytest.raises(ValueError):
        status.is_(status.new(1), preset="clean")


# --- legacy ------------------------------------------------------------------------------

def test_golden_codes_round_trip():
    codes = _golden_codes()
    assert len(codes) > 40
    back = status.to_legacy(status.from_legacy(codes))
    assert (back == codes).all(), codes[back != codes].tolist()


def _explained(code: int, digit: int) -> bool:
    for k, value, when, _ in LEGACY_MERGES:
        if k != digit or value != code // 10 ** (7 - k) % 10:
            continue
        if when is None or (code // 10 ** (7 - when[0]) % 10) in when[1]:
            return True
    return False


def test_every_non_round_trip_is_a_listed_merge():
    codes = _all_legacy()
    back = status.to_legacy(status.from_legacy(codes))
    used = set()
    for c, b in zip(codes[back != codes], back[back != codes]):
        changed = [k for k in range(3, 8) if _digit(c, k) != _digit(b, k)]
        explaining = [k for k in range(3, 8) if _explained(int(c), k)]
        assert explaining, f"{c} -> {b} is not a listed merge"
        used.update((k, _digit(c, k)) for k in explaining)
        assert changed, f"{c} -> {b} changed no digit 3-7"
        assert set(changed) <= set(explaining), f"{c} -> {b}: digits {set(changed) - set(explaining)} unexplained"
    listed = {(k, v) for k, v, _, _ in LEGACY_MERGES if k >= 3}
    assert listed <= used, f"merges never seen: {listed - used}"


def test_legacy_conversion_is_a_fixed_point_after_one_pass():
    once = status.to_legacy(status.from_legacy(_all_legacy()))
    assert (status.to_legacy(status.from_legacy(once)) == once).all()


@pytest.mark.parametrize("build, name", [(19, "hg19"), (38, "hg38"), (13, "chm13"), (97, "unmapped"),
                                         (98, "unknown"), (99, "unchecked")])
def test_builds(build, name):
    code = pd.Series([build * 10 ** 5 + 60099], dtype=I64)
    new = status.from_legacy(code)
    assert status.get(new, "build")[0] == name
    assert status.to_legacy(new)[0] == code[0]


def test_unknown_build_digits_become_unchecked():
    assert status.to_legacy(status.from_legacy(pd.Series([1860099], dtype=I64)))[0] == 9960099


def test_from_legacy_passes_v5_and_na_and_rejects_others():
    v5 = status.set(status.new(1), chr="valid")
    s = pd.Series([v5[0], pd.NA, 1960099], dtype=I64)
    out = status.from_legacy(s)
    assert out[0] == v5[0] and pd.isna(out[1]) and out[2] >= 1 << 60
    with pytest.raises(ValueError):
        status.from_legacy(pd.Series([123], dtype=I64))


def test_alleles_refine_legacy_allele_type():
    codes = pd.Series([1960399, 1960399, 1960399, 1960699, 1960699], dtype=I64)
    out = status.from_legacy(codes, ea=["AT", "A", "C", "A", None], nea=["A", "AT", "T", "A", "C"])
    assert list(status.get(out, "allele").astype(str)) == ["insertion", "deletion", "snp", "same", "missing"]
    assert status.get(out, "fixed")[2] == "normalized"
    assert (status.to_legacy(out) == codes).all()


def test_decoded_meaning_of_harmonised_codes():
    out = status.decode(status.from_legacy(pd.Series([1960010, 1960364, 1960002, 9767099], dtype=I64)))
    assert out.loc[0, ["align", "source", "strand", "fixed"]].tolist() == ["match", "fasta", "not_applicable", "swapped"]
    assert out.loc[1, ["allele", "align", "source", "fixed"]].tolist() == ["indel", "match", "panel_af", "swapped"]
    assert out.loc[2, ["strand", "fixed"]].tolist() == ["reverse", "strand_flipped"]
    assert out.loc[3, ["build", "chr", "pos"]].tolist() == ["unmapped", "invalid", "unchecked"]


def test_harmonised_preset_extends_v4_export_definition():
    snap = status_cases.read_snapshot("chr7")["flip_allele_stats"]
    v4 = ((_digit(snap, 4) == 0) & _digit(snap, 5).isin([0, 1, 2, 3]) & _digit(snap, 6).isin([0, 1, 2])
          & _digit(snap, 7).isin([0, 1, 2, 3, 4]))
    new = status.from_legacy(snap)
    v5 = status.is_(new, preset="harmonised")
    assert not (v4 & ~v5).any()
    extra = v5 & ~v4  # only indels oriented by panel AF, which v4 never counted
    assert extra.any() and status.is_(new[extra], source="panel_af").all()


# --- hm_code -----------------------------------------------------------------------------

def test_hm_codes_round_trip():
    codes = pd.Series(range(1, 19))
    assert status.to_hm_code(status.from_hm_code(codes)).tolist() == list(range(1, 19))


def test_hm_coordinate_conversion():
    s = status.from_hm_code([10, 10, 10], coordinate_conversion=["rs", "lo", None])
    assert status.to_hm_coordinate_conversion(s).tolist() == ["rs", "lo", None]


def test_hm_code_of_converted_v4_codes():
    legacy = pd.Series([1960010, 1960000, 1960001, 1960002, 1960007, 1960008, 1980699, 1960099], dtype=I64)
    hm = status.to_hm_code(status.from_legacy(legacy))
    assert hm.tolist()[:7] == [11, 10, 1, 3, 18, 15, 14]
    assert pd.isna(hm[7])  # not harmonised yet


# --- docs page ---------------------------------------------------------------------------

def test_docs_page_tables_match_registry():
    """docs/StatusCode.md holds the tables generated from FIELDS, RESETS, PRESETS, LEGACY_MERGES."""
    from gwaslab_agent.schema.status.doc import sync_status_page

    page = Path(__file__).resolve().parents[2] / "docs" / "StatusCode.md"
    assert not sync_status_page(page, check=True), (
        "docs/StatusCode.md is out of date; run: python -c \"from gwaslab_agent.schema.status.doc import "
        "sync_status_page; sync_status_page('docs/StatusCode.md')\"")
