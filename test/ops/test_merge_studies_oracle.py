"""``ops.merge.merge_studies`` (polars joins, ARCHITECTURE.md §7.1) against a pandas oracle (§5.7).

The oracle restates the docstring with dictionaries: a variant is (CHR, POS, allele set); its
alleles are those of the first study that has it; in later studies a swapped variant has BETA
and Z negated and EAF complemented; SE, P and N are unchanged. Union or intersection follows
``keep_all_variants``. Studies are random subsets of a pool with random allele swaps, their
own statistics and shuffled rows.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from _support import edge_cases
from _support.compare import assert_series_close, tolerance, unchanged
from _support.hypothesis_budget import examples
from gwaslab_agent.common.log import Log
from gwaslab_agent.ops.merge import merge_studies

# Pool: the 8 base SNPs plus a second allele pair at the first SNP's position (multiallelic)
# and an insertion at a new position. No palindromic pairs: their orientation is ambiguous.
POOL = [(c, p, ea, nea) for c, p, ea, nea in zip(*(edge_cases.base_frame()[k].astype(object)
                                                    for k in ("CHR", "POS", "EA", "NEA")))]
POOL += [(POOL[0][0], POOL[0][1], "C", "T"), (4, 777_777, "AT", "A")]
STATS = ("EAF", "BETA", "SE", "Z", "P", "N")


@st.composite
def studies(draw):
    n_studies = draw(st.integers(2, 3))
    out = []
    for _ in range(n_studies):
        idx = draw(st.lists(st.integers(0, len(POOL) - 1), min_size=1, max_size=len(POOL), unique=True))
        swap = draw(st.lists(st.booleans(), min_size=len(idx), max_size=len(idx)))
        seed = draw(st.integers(0, 2**16))
        out.append((idx, swap, seed))
    return out


def _study(idx, swap, seed) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for i, s in zip(idx, swap):
        c, p, ea, nea = POOL[i]
        if s:
            ea, nea = nea, ea
        beta, se = float(rng.normal(0, 0.1)), float(rng.uniform(0.01, 0.05))
        rows.append({"CHR": c, "POS": p, "EA": ea, "NEA": nea, "EAF": float(rng.uniform(0.05, 0.95)),
                     "BETA": beta, "SE": se, "Z": beta / se, "P": float(rng.uniform(0, 1)),
                     "N": int(rng.integers(1000, 5000))})
    df = pd.DataFrame(rows).sample(frac=1, random_state=seed % 1000).reset_index(drop=True)
    from gwaslab_agent.schema.status import new_status

    df["SNPID"] = pd.array([f"{c}:{p}:{nea}:{ea}" for c, p, ea, nea in
                            zip(df.CHR, df.POS, df.EA, df.NEA)], dtype="string[pyarrow]")
    df = df.astype({"CHR": "Int64", "POS": "Int64", "N": "Int64"})
    df["EA"], df["NEA"] = pd.Categorical(df["EA"]), pd.Categorical(df["NEA"])
    df["STATUS"] = new_status(len(df))
    return df[["SNPID", "CHR", "POS", "EA", "NEA", "STATUS", *STATS]]


def oracle(frames: list[pd.DataFrame], keep_all: bool) -> pd.DataFrame:
    keys: dict[tuple, tuple[str, str]] = {}  # key -> reference (EA, NEA)
    present = []
    for df in frames:
        seen = {}
        for r in df.itertuples(index=False):
            key = (int(r.CHR), int(r.POS), frozenset((r.EA, r.NEA)))
            keys.setdefault(key, (r.EA, r.NEA))
            seen[key] = r
        present.append(seen)
    rows = []
    for key, (ref_ea, ref_nea) in keys.items():
        if not keep_all and not all(key in s for s in present):
            continue
        row = {"CHR": key[0], "POS": key[1], "EA": ref_ea, "NEA": ref_nea}
        for i, seen in enumerate(present, 1):
            r = seen.get(key)
            for col in STATS:
                v = getattr(r, col) if r is not None else np.nan
                if r is not None and r.EA != ref_ea:
                    v = -v if col in ("BETA", "Z") else (1 - v if col == "EAF" else v)
                row[f"{col}_{i}"] = v
        rows.append(row)
    cols = ["CHR", "POS", "EA", "NEA"] + [f"{c}_{i}" for i in range(1, len(frames) + 1) for c in STATS]
    return pd.DataFrame(rows, columns=cols)


def _sorted(df: pd.DataFrame) -> pd.DataFrame:
    df = df.assign(EA=df["EA"].astype(str), NEA=df["NEA"].astype(str))
    return df.sort_values(["CHR", "POS", "EA", "NEA"], kind="stable").reset_index(drop=True)


@settings(max_examples=examples(120), deadline=None)
@given(studies(), st.booleans())
def test_merge_matches_oracle(spec, keep_all):
    frames = [_study(*s) for s in spec]
    with unchanged(*frames):
        merged = merge_studies(frames, keep_all_variants=keep_all, log=Log(verbose=False))
    want = oracle(frames, keep_all)
    got, want = _sorted(merged), _sorted(want)
    assert len(got) == len(want), (len(got), len(want))
    for col in ("CHR", "POS", "EA", "NEA"):
        assert got[col].astype(object).tolist() == want[col].astype(object).tolist(), col
    for i in range(1, len(frames) + 1):
        for col in STATS:
            name = f"{col}_{i}"
            assert_series_close(got[name].astype("float64"), want[name].astype("float64"),
                                tolerance(col, "float64") or (0.0, 0.0), name=name)


def test_merge_sorted_by_position_and_order_independent_keys():
    a, b = _study(list(range(10)), [False] * 10, 1), _study([9, 3, 0], [True, False, True], 2)
    m = merge_studies([a, b], log=Log(verbose=False))
    pos = list(zip(m["CHR"].astype(int), m["POS"].astype(int)))
    assert pos == sorted(pos)
    m_rev = merge_studies([b, a], log=Log(verbose=False))
    key = lambda d: sorted(zip(d.CHR.astype(int), d.POS.astype(int), d.EA.astype(str), d.NEA.astype(str)))  # noqa: E731
    assert len(m) == len(m_rev) == 10
    # the alleles follow the first study, so the reversed merge orients swapped variants the other way
    assert {(c, p) for c, p, _, _ in key(m)} == {(c, p) for c, p, _, _ in key(m_rev)}


def test_merge_flips_reverse_order_even_when_target_matches_fasta():
    from gwaslab_agent.schema.status import new_status, set_status

    ref = pd.DataFrame({
        "CHR": [1, 1], "POS": [10, 20], "EA": ["A", "A"], "NEA": ["G", "G"],
        "STATUS": set_status(new_status(2), align="match", source="fasta"),
    })
    cohort = pd.DataFrame({
        "CHR": [1, 1, 1], "POS": [10, 20, 30], "EA": ["G", "A", "A"], "NEA": ["A", "G", "G"],
        "BETA": [-0.2, 0.3, 0.4], "EAF": [0.7, 0.2, 0.1], "OR": [0.5, 1.5, 2.0],
        "OR_95L": [0.4, 1.2, 1.5], "DIRECTION": ["-?+", "+?", "+"],
    })
    status = set_status(new_status(3), align="match", source="fasta", strand="reverse", fixed="normalized")
    cohort["STATUS"] = status
    merged = merge_studies([ref, cohort], log=Log(verbose=False)).set_index("POS")

    assert merged.loc[10, "BETA_2"] == pytest.approx(0.2)
    assert merged.loc[10, "EAF_2"] == pytest.approx(0.3)
    assert merged.loc[10, "OR_2"] == pytest.approx(2.0)
    assert pd.isna(merged.loc[10, "OR_95L_2"])
    assert merged.loc[10, "DIRECTION_2"] == "+?-"
    expected = set_status(status, resets=False, source="ref_sumstats", strand="unchecked", fixed="swapped")
    assert merged.loc[10, "STATUS_2"] == expected.iloc[0]
    assert merged.loc[20, "BETA_2"] == pytest.approx(0.3)
    assert merged.loc[20, "STATUS_2"] == status.iloc[1]
    assert merged.loc[20, "OR_95L_2"] == pytest.approx(1.2)
    assert merged.loc[20, "STATUS_1"] == ref.loc[1, "STATUS"]
    assert pd.isna(merged.loc[30, "STATUS_1"])


@pytest.mark.parametrize(
    "mold_align, cohort_fields",
    [
        ("flip", {}),
        ("rc", {}),
        ("rc_flip", {}),
        ("match", {"align": "match", "strand": "reverse"}),
        ("match", {"align": "match", "strand": "assumed_reverse"}),
        ("match", {"align": "match", "strand": "reverse", "fixed": "strand_flipped"}),
    ],
)
def test_merge_leaves_matching_order_and_pending_status_unchanged(mold_align, cohort_fields):
    from gwaslab_agent.schema.status import new_status, set_status

    ref = pd.DataFrame({
        "CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["T"],
        "STATUS": set_status(new_status(1), align=mold_align, source="fasta"),
    })
    cohort = pd.DataFrame({
        "CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["T"],
        "STATUS": set_status(new_status(1), **cohort_fields),
        "BETA": [0.2], "EAF": [0.3], "DIRECTION": ["+?"],
    })
    merged = merge_studies([ref, cohort], log=Log(verbose=False)).iloc[0]
    assert merged["STATUS_1"] == ref["STATUS"].iat[0]
    assert merged["STATUS_2"] == cohort["STATUS"].iat[0]
    assert merged["BETA_2"] == pytest.approx(0.2)
    assert merged["EAF_2"] == pytest.approx(0.3)
    assert merged["DIRECTION_2"] == "+?"


def test_merge_preserves_nullable_status_bits_through_partitions_and_gsf(monkeypatch, tmp_path):
    from gwaslab_agent.ops import merge
    from gwaslab_agent.schema.status import new_status, set_status
    from gwaslab_agent.sumstats.multi import SumstatsMulti, load_multi_gsf
    from gwaslab_agent.sumstats.sumstats import sumstats_from_frame

    log = Log(verbose=False)
    ref = pd.DataFrame({
        "CHR": [1, 1, 2], "POS": [10, 20, 30], "EA": ["A", "A", "C"], "NEA": ["AT", "G", "T"],
        "STATUS": set_status(new_status(3), build="hg19", fixed={"rc", "normalized", "strand_flipped"}),
        "BETA": [0.3, 0.3, 0.3],
    })
    flags = {"rc", "normalized", "strand_flipped"}
    recorded = set_status(new_status(1), resets=False, build="hg19", allele="insertion",
                          align="flip", source="panel_af", strand="reverse", fixed=flags).iat[0]
    cohort = pd.DataFrame({
        "CHR": [1, 1, 1, 3], "POS": [10, 20, 40, 50],
        "EA": ["AT", "G", "C", "C"], "NEA": ["A", "A", "G", "T"],
        "STATUS": pd.array([recorded, pd.NA, pd.NA, pd.NA], dtype="Int64"),
        "BETA": [0.3, 0.3, 0.3, 0.3],
    })
    expected_swap = set_status(cohort["STATUS"], resets=False, allele="deletion", align="match",
                               source="ref_sumstats", strand="unchecked", fixed="swapped").iat[0]
    expected_seed = set_status(new_status(1), align="match", source="ref_sumstats", fixed="swapped").iat[0]
    expected = pd.DataFrame({
        "STATUS_1": pd.array([ref["STATUS"].iat[0], ref["STATUS"].iat[1], pd.NA,
                              ref["STATUS"].iat[2], pd.NA], dtype="Int64"),
        "STATUS_2": pd.array([expected_swap, expected_seed, pd.NA, pd.NA, pd.NA], dtype="Int64"),
    })
    studies = [sumstats_from_frame(df, log=log) for df in (ref, cohort)]
    ordinary = SumstatsMulti(studies, verbose=False)
    monkeypatch.setattr(merge, "_MERGE_PARTITION_ROWS", 1)
    partitioned = SumstatsMulti(studies, verbose=False)
    path = tmp_path / "aligned.gsf"
    partitioned.to_gsf(path, verbose=False)
    restored = load_multi_gsf(path, verbose=False)
    for obj in (ordinary, partitioned, restored):
        pd.testing.assert_frame_equal(obj.data[["STATUS_1", "STATUS_2"]], expected)
        assert obj.data["BETA_2"].iat[1] == pytest.approx(-0.3)


def test_merge_flips_stats_with_legacy_status_or_no_status():
    from gwaslab_agent.schema.status import from_legacy, set_status

    template = pd.DataFrame({"CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["G"]})
    cohort = template.assign(EA="G", NEA="A", BETA=0.3, EAF=0.2, STATUS=["1960011"])
    legacy = merge_studies([template, cohort], log=Log(verbose=False))
    expected = set_status(from_legacy(cohort["STATUS"]), resets=False, align="match",
                          source="ref_sumstats", strand="unchecked", fixed="swapped")
    assert legacy["STATUS_2"].iat[0] == expected.iat[0]
    no_status = merge_studies([template, cohort.drop(columns="STATUS")], log=Log(verbose=False))
    assert "STATUS_2" not in no_status.columns
    for result in (legacy, no_status):
        assert result["BETA_2"].iat[0] == pytest.approx(-0.3)
        assert result["EAF_2"].iat[0] == pytest.approx(0.8)


def test_single_template_and_multi_agree_on_matched_effects():
    from gwaslab_agent.schema.status import new_status, set_status
    from gwaslab_agent.sumstats.multi import SumstatsMulti
    from gwaslab_agent.sumstats.sumstats import sumstats_from_frame

    log = Log(verbose=False)
    template = pd.DataFrame({
        "CHR": 1, "POS": [200, 100, 100, 100, 300],
        "EA": ["A", "A", "C", "G", "A"], "NEA": ["T", "G", "T", "A", "G"],
        "SNPID": ["palindrome", "first", "second", "repeat", "other-strand"],
        "rsID": ["rs200", "rs100", "rs101", "rs102", "rs300"],
        "STATUS": set_status(new_status(5), align="rc_flip", source="fasta"),
    })
    cohort = pd.DataFrame({
        "CHR": 1, "POS": [100, 300, 100, 200, 100, 100],
        "EA": ["G", "T", "T", "A", "A", None], "NEA": ["A", "C", "C", "T", "G", "G"],
        "SNPID": ["study1", "study2", "study3", "study4", "study5", "study6"],
        "STATUS": set_status(new_status(6), align="match", source="fasta", strand="reverse"),
        "BETA": [0.3, 0.5, 0.4, 0.1, 0.2, 0.9], "Z": 2.0, "DIRECTION": "+?",
        "BETA_95L": 0.1, "BETA_95U": 0.6, "OR": 2.0, "OR_95L": 1.25, "OR_95U": 4.0,
        "EAF": 0.2, "DAF": 0.1, "RAF": 0.1, "EAC": 20, "NEAC": 80, "P": 0.01, "SE": 0.05, "N": 100,
    })
    with unchanged(template, cohort):
        single = sumstats_from_frame(cohort, log=log).align_to_template(template=template, verbose=False)
        multi = SumstatsMulti([sumstats_from_frame(template.drop(index=3), log=log),
                               sumstats_from_frame(cohort, log=log)], keep_all_variants=False, verbose=False)
    assert single.data["SNPID"].tolist() == ["palindrome", "first", "first", "second"]
    assert single.data["rsID"].tolist() == ["rs200", "rs100", "rs100", "rs101"]
    assert single.data["BETA"].tolist() == pytest.approx([0.1, -0.3, 0.2, -0.4])
    row = single.data.iloc[1]
    expected = {
        "EA": "A", "NEA": "G", "EAC": 80, "NEAC": 20, "DIRECTION": "-?",
        "BETA_95L": -0.6, "BETA_95U": -0.1, "Z": -2.0, "OR": 0.5, "OR_95L": 0.25, "OR_95U": 0.8,
        "EAF": 0.8, "DAF": -0.1, "RAF": 0.1, "P": 0.01, "SE": 0.05, "N": 100,
    }
    assert {col: row[col] for col in expected} == expected
    assert single.data["STATUS"].iat[0] == cohort["STATUS"].iat[3]
    assert single.data["STATUS"].iat[2] == cohort["STATUS"].iat[4]
    multi_study = multi.study(2)[single.data.columns]
    pd.testing.assert_frame_equal(
        single.data.sort_values("BETA").reset_index(drop=True),
        multi_study.sort_values("BETA").reset_index(drop=True),
    )


def test_merge_fills_missing_effect_after_alignment():
    ref = pd.DataFrame({
        "CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["G"], "BETA": [0.3],
    })
    cohort = pd.DataFrame({
        "CHR": [1], "POS": [10], "EA": ["G"], "NEA": ["A"], "OR": [0.5],
        "annotation": ["keep"],
    })
    merged = merge_studies([ref, cohort], log=Log(verbose=False))
    assert merged.loc[0, "OR_2"] == pytest.approx(2.0)
    assert merged.loc[0, "BETA_2"] == pytest.approx(np.log(2.0))
    assert merged.loc[0, "annotation_2"] == "keep"


def test_merge_fill_preserves_changes_to_existing_confidence_bounds():
    ref = pd.DataFrame({
        "CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["G"], "OR": [2.0],
    })
    cohort = pd.DataFrame({
        "CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["G"],
        "BETA": [0.2], "SE": [0.1], "OR_95L": [1.1],
    })
    merged = merge_studies([ref, cohort], log=Log(verbose=False))
    assert merged.loc[0, "OR_2"] == pytest.approx(np.exp(0.2))
    # fill_data(cols=["OR"]) writes only OR: the cohort's own OR_95L (1.1) is kept, not
    # replaced by exp(BETA - 1.96 SE) (maintainer decision, L2 qc review: fill never
    # overwrites an existing column without overwrite=True).
    assert merged.loc[0, "OR_95L_2"] == 1.1


@pytest.mark.parametrize("column, missing", [("CHR", None), ("POS", 10.5)])
def test_merge_keeps_incomplete_coordinates_separate(column, missing):
    ref = pd.DataFrame({
        "SNPID": ["ref"], "CHR": [1], "POS": [10], "EA": ["A"], "NEA": ["G"], "BETA": [0.1],
    }).assign(**{column: [missing]})
    study = ref.assign(SNPID=["other"], BETA=[0.2])
    union = merge_studies([ref, study], log=Log(verbose=False))
    assert union["SNPID"].tolist() == ["ref", "other"]
    assert union[column].isna().all()
    assert pd.isna(union.loc[0, "BETA_2"]) and pd.isna(union.loc[1, "BETA_1"])
    intersection = merge_studies([ref, study], keep_all_variants=False, log=Log(verbose=False))
    assert intersection.empty
    assert "SNPID" in intersection


@pytest.mark.parametrize("text_chr, number", [("X", 23), ("chr1", 1), ("chrX", 23), (" 7 ", 7)])
def test_merge_maps_text_chromosomes_of_an_unchecked_study(text_chr, number):
    # one study has text CHR (not run through fix_chr); the variant must merge into one row
    ref = pd.DataFrame({"SNPID": ["v"], "CHR": [number], "POS": [10], "EA": ["A"], "NEA": ["G"], "BETA": [0.1]})
    study = ref.assign(CHR=[text_chr], EA=["G"], NEA=["A"], BETA=[0.2])
    merged = merge_studies([ref, study], log=Log(verbose=False))
    assert len(merged) == 1
    assert merged["CHR"].tolist() == [number]
    assert merged["BETA_1"].tolist() == pytest.approx([0.1])
    assert merged["BETA_2"].tolist() == pytest.approx([-0.2])  # swapped alleles flip BETA


@pytest.mark.parametrize("keep_all", [True, False])
def test_chromosome_partitions_preserve_variant_order_and_missing_studies(monkeypatch, keep_all):
    from gwaslab_agent.ops import merge

    a = _study([0, 1, 8, 9], [False] * 4, 3)
    b = _study([0, 8, 3], [True, False, False], 4)
    a.loc[a["CHR"] == 4, "CHR"] = pd.NA
    log = Log(verbose=False)
    expected = merge_studies([a, b], keep_all_variants=keep_all, log=log)
    monkeypatch.setattr(merge, "_MERGE_PARTITION_ROWS", 1)
    actual = merge_studies([a, b], keep_all_variants=keep_all, log=log)
    pd.testing.assert_frame_equal(actual, expected)
