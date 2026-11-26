"""Property tests of the STATUS codec (ARCHITECTURE §5.7): field writes, value checks, v4 and hm_code.

Expected layouts and values are written out here, not read from ``schema/status``, so a
change to the registry has to be made in both places.
"""
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support.hypothesis_budget import examples
from gwaslab_agent.schema import status

PROPS = settings(max_examples=examples(200), deadline=None)

#: field -> (lowest hex digit, kind, {value name: int}); written out from ARCHITECTURE §3.
LAYOUT = {
    "dup": (14, "state", {"unchecked": 0, "unique": 1, "duplicate_kept": 2, "duplicate_removed": 3,
                          "multiallelic": 4}),
    "stats": (13, "bits", {"p_range": 0x1, "effect_range": 0x2, "eaf_range": 0x4, "n_range": 0x8}),
    "panel": (12, "state", {"unchecked": 0, "concordant": 1, "discordant": 2, "found": 3, "not_found": 4,
                            "multiple": 5, "af_missing": 6}),
    "filled": (11, "bits", {"eaf": 0x1, "beta_se": 0x2, "p": 0x4, "n": 0x8}),
    "build": (10, "state", {"unchecked": 0, "hg19": 1, "hg38": 2, "chm13": 3, "unknown": 4, "unmapped": 5}),
    "snpid": (9, "state", {"unchecked": 0, "chrpos": 1, "other": 2, "built_full": 3, "built_chrpos": 4,
                           "missing": 5}),
    "rsid": (8, "state", {"unchecked": 0, "original": 1, "assigned": 2, "missing": 3, "invalid": 4,
                          "conflict": 5}),
    "chr": (7, "state", {"unchecked": 0, "valid": 1, "invalid": 2, "missing": 3}),
    "pos": (6, "state", {"unchecked": 0, "valid": 1, "invalid": 2, "missing": 3}),
    "allele": (5, "state", {"unchecked": 0, "snp": 1, "insertion": 2, "deletion": 3, "mnp": 4,
                            "long_indel": 5, "same": 6, "non_acgt": 7, "missing": 8, "indel": 9}),
    "align": (4, "state", {"unchecked": 0, "match": 1, "flip": 2, "rc": 3, "rc_flip": 4, "ambiguous": 5,
                           "rc_ambiguous": 6, "not_on_ref": 7, "no_ref": 8}),
    "source": (3, "state", {"unchecked": 0, "fasta": 1, "panel_af": 2, "ref_sumstats": 3,
                            "panel_alleles": 4}),
    "strand": (2, "state", {"unchecked": 0, "not_applicable": 1, "forward": 2, "reverse": 3,
                            "maf_too_high": 4, "not_in_panel": 5, "blocked": 6, "af_missing": 7,
                            "assumed_forward": 8, "assumed_reverse": 9, "skipped": 10}),
    "fixed": (0, "bits", {"swapped": 0x01, "rc": 0x02, "strand_flipped": 0x04, "normalized": 0x08,
                          "lifted": 0x10, "from_rsid": 0x20}),
}
WIDTH = {"fixed": 8}  # bits; every other field is one hex digit
V1 = 1 << 60  # version 1, nothing checked
#: Fields a state write resets where its value changes (snpid only when built).
RESET = {"chr": {"align", "source", "strand", "panel", "dup", "snpid"},
         "pos": {"align", "source", "strand", "panel", "dup", "snpid"},
         "allele": {"align", "source", "strand", "panel", "dup", "snpid"},
         "align": {"strand"}}


def _label(name, value):
    digit, kind, values = LAYOUT[name]
    if kind == "state":
        return {v: k for k, v in values.items()}[value]
    return "|".join(k for k, b in sorted(values.items(), key=lambda kv: kv[1]) if value & b) or "none"


def _pack(raw: dict) -> int:
    return V1 | sum(v << 4 * LAYOUT[n][0] for n, v in raw.items())


@st.composite
def raw_fields(draw):
    """One valid int per field."""
    out = {}
    for name, (_, kind, values) in LAYOUT.items():
        if kind == "state":
            out[name] = draw(st.sampled_from(sorted(values.values())))
        else:
            out[name] = draw(st.integers(0, sum(values.values())))
    return out


def test_layout_matches_registry():
    for name, (digit, kind, values) in LAYOUT.items():
        f = status.FIELDS[name]
        assert (f.digit, f.kind, f.values, 4 * f.width) == (digit, kind, values, WIDTH.get(name, 4))
    assert set(status.FIELDS) == set(LAYOUT) | {"version"}


# --- set / get ---------------------------------------------------------------------------

@PROPS
@given(raw_fields(), st.sampled_from(sorted(LAYOUT)), st.data())
def test_set_then_get_returns_the_value_and_keeps_other_fields(raw, name, data):
    _, kind, values = LAYOUT[name]
    s = pd.Series([_pack(raw)], dtype="Int64")
    before = status.decode(s).iloc[0]
    if kind == "state":
        value = data.draw(st.sampled_from(sorted(values)))
        expected = value
    else:
        value = data.draw(st.sets(st.sampled_from(sorted(values))))
        expected = _label(name, sum(values[v] for v in value))
    out = status.set(s, resets=False, replace_bits=True, **{name: value})
    after = status.decode(out).iloc[0]
    assert after[name] == expected
    assert (after.drop(name) == before.drop(name)).all()
    assert out[0] >> 60 == 1  # version kept


@PROPS
@given(raw_fields(), st.sampled_from(sorted(n for n, v in LAYOUT.items() if v[1] == "state")), st.data())
def test_state_write_changes_only_the_field_and_its_resets(raw, name, data):
    value = data.draw(st.sampled_from(sorted(LAYOUT[name][2])))
    s = pd.Series([_pack(raw)], dtype="Int64")
    before = status.decode(s).iloc[0]
    after = status.decode(status.set(s, **{name: value})).iloc[0]
    assert after[name] == value
    keep = [n for n in LAYOUT if n != name and n not in RESET.get(name, ())]
    assert (after[keep] == before[keep]).all()
    for target in RESET.get(name, ()):
        assert after[target] in (before[target], "unchecked")


@PROPS
@given(raw_fields(), st.sampled_from(["stats", "filled", "fixed"]), st.data())
def test_bit_write_adds_bits(raw, name, data):
    values = LAYOUT[name][2]
    add = data.draw(st.sets(st.sampled_from(sorted(values)), min_size=1))
    out = status.set(pd.Series([_pack(raw)], dtype="Int64"), **{name: add})
    assert status.get(out, name)[0] == _label(name, raw[name] | sum(values[v] for v in add))


@PROPS
@given(raw_fields(), st.sampled_from(sorted(LAYOUT)), st.integers(0, (1 << 12) - 1))
def test_ints_outside_the_defined_values_raise(raw, name, value):
    _, kind, values = LAYOUT[name]
    valid = value in values.values() if kind == "state" else value & ~sum(values.values()) == 0
    s = pd.Series([_pack(raw)], dtype="Int64")
    if valid:
        assert status.get(status.set(s, resets=False, replace_bits=True, **{name: value}), name)[0] \
            == _label(name, value)
    else:
        with pytest.raises(ValueError):
            status.set(s, **{name: value})
        with pytest.raises(ValueError):
            status.is_(s, **{name: value})


def test_bit_overflow_does_not_spill_into_the_next_field():
    s = status.set(status.new(1), strand="forward")
    for bad in (0x40, 0x80, 0x100):
        with pytest.raises(ValueError):
            status.set(s, fixed=bad)
    assert status.get(s, "strand")[0] == "forward"
    with pytest.raises(ValueError):
        status.set(s, stats=0x10)
    with pytest.raises(ValueError):
        status.set(s, strand=11)


def test_fixed_zero_means_none():
    s = status.set(status.new(2), [True, False], fixed="swapped")
    assert status.is_(s, fixed=0).tolist() == status.is_(s, fixed="none").tolist() == [False, True]
    assert status.is_(s, fixed=set()).tolist() == [False, True]


@pytest.mark.parametrize("version", [0, 8, -1, 1.0, True])
def test_new_status_rejects_versions_outside_1_to_7(version):
    with pytest.raises(ValueError):
        status.new(1, version=version)


def test_new_status_accepts_versions_1_to_7():
    assert [int(status.new(1, version=v)[0]) for v in range(1, 8)] == [v << 60 for v in range(1, 8)]


# --- v4 7-digit codes ----------------------------------------------------------------------

#: (allele, align, source, strand, panel, fixed) combinations a v4 code can hold. v4 has no
#: dup, stats, filled; panel only as implied by strand not_in_panel / ambiguous indels; no
#: source ref_sumstats or panel_alleles; no fixed lifted or from_rsid; no align no_ref
#: (becomes unchecked) or rc_ambiguous (becomes not_on_ref); allele insertion/deletion become
#: indel, mnp long_indel, same/missing non_acgt; rsID assigned/conflict become original;
#: built SNPIDs become chrpos/other; missing rsID/SNPID unchecked, missing CHR/POS invalid;
#: strand blocked/skipped become unchecked, af_missing not_in_panel, assumed_* forward/reverse.
ORIENTATION = [
    ("snp", "unchecked", "unchecked", "unchecked", "unchecked", set()),
    ("snp", "match", "fasta", "unchecked", "unchecked", set()),
    ("snp", "match", "fasta", "not_applicable", "unchecked", set()),
    ("snp", "match", "fasta", "forward", "unchecked", {"swapped"}),
    ("snp", "match", "fasta", "reverse", "unchecked", {"strand_flipped"}),
    ("snp", "match", "fasta", "reverse", "unchecked", {"swapped", "strand_flipped"}),
    ("snp", "match", "fasta", "not_applicable", "unchecked", {"rc"}),
    ("snp", "match", "fasta", "maf_too_high", "unchecked", set()),
    ("snp", "match", "fasta", "not_in_panel", "not_found", set()),
    ("snp", "match", "fasta", "forward", "unchecked", {"normalized"}),
    ("snp", "flip", "fasta", "not_applicable", "unchecked", set()),
    ("snp", "rc", "fasta", "unchecked", "unchecked", set()),
    ("snp", "rc_flip", "fasta", "unchecked", "unchecked", set()),
    ("snp", "ambiguous", "fasta", "not_applicable", "found", set()),
    ("snp", "not_on_ref", "fasta", "unchecked", "unchecked", set()),
    ("indel", "unchecked", "unchecked", "unchecked", "unchecked", set()),
    ("indel", "match", "fasta", "unchecked", "unchecked", {"swapped"}),
    ("indel", "match", "panel_af", "not_applicable", "unchecked", {"swapped"}),
    ("indel", "flip", "panel_af", "not_applicable", "unchecked", set()),
    ("indel", "ambiguous", "fasta", "unchecked", "unchecked", set()),
    ("indel", "ambiguous", "fasta", "not_applicable", "not_found", set()),
    ("long_indel", "match", "fasta", "unchecked", "unchecked", set()),
    ("non_acgt", "unchecked", "unchecked", "unchecked", "unchecked", set()),
    ("unchecked", "unchecked", "unchecked", "unchecked", "unchecked", set()),
]


@st.composite
def v4_representable(draw):
    allele, align, source, strand, panel, fixed = draw(st.sampled_from(ORIENTATION))
    fields = dict(
        build=draw(st.sampled_from(["unchecked", "hg19", "hg38", "chm13", "unknown", "unmapped"])),
        rsid=draw(st.sampled_from(["unchecked", "original", "invalid"])),
        snpid=draw(st.sampled_from(["unchecked", "chrpos", "other"])),
        chr=draw(st.sampled_from(["unchecked", "valid", "invalid"])),
        pos=draw(st.sampled_from(["unchecked", "valid", "invalid"])),
        allele=allele, align=align, source=source, strand=strand, panel=panel)
    s = status.set(status.new(1), resets=False, **fields)
    return status.set(s, resets=False, fixed=fixed) if fixed else s


@PROPS
@given(v4_representable())
def test_v4_representable_codes_round_trip(s):
    legacy = status.to_legacy(s)
    assert 10 ** 6 <= legacy[0] < 10 ** 7
    assert status.from_legacy(legacy)[0] == s[0]


def test_to_legacy_rejects_codes_that_are_neither_v4_nor_v5():
    for bad in (123, 10 ** 7, 1 << 40, -1):
        with pytest.raises(ValueError):
            status.to_legacy(pd.Series([bad], dtype="Int64"))
    out = status.to_legacy(pd.Series([1960099, pd.NA], dtype="Int64"))
    assert out[0] == 1960099 and pd.isna(out[1])


# --- hm_code -------------------------------------------------------------------------------

@PROPS
@given(st.lists(st.tuples(st.integers(1, 18), st.sampled_from([None, "rs", "lo"])), min_size=1, max_size=20))
def test_hm_code_round_trip(pairs):
    hm, cc = [p[0] for p in pairs], [p[1] for p in pairs]
    s = status.from_hm_code(hm, coordinate_conversion=cc)
    assert status.to_hm_code(s).tolist() == hm
    assert status.to_hm_coordinate_conversion(s).tolist() == cc
    again = status.from_hm_code(status.to_hm_code(s), status.to_hm_coordinate_conversion(s))
    assert again.tolist() == s.tolist()


def test_from_hm_code_keeps_the_index():
    out = status.from_hm_code(pd.Series([10, 1, pd.NA], index=["a", "b", "c"], dtype="Int64"))
    assert out.index.tolist() == ["a", "b", "c"]
    assert pd.isna(out["c"]) and status.to_hm_code(out)["a"] == 10


def test_strand_not_in_panel_is_hm_code_15():
    s = status.set(status.new(1), chr="valid", pos="valid", allele="snp", align="match", source="fasta",
                   strand="not_in_panel")
    assert status.to_hm_code(s)[0] == 15
