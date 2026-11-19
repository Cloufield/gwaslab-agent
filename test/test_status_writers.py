"""STATUS writers after the switch-over (ARCHITECTURE §8 step 18 phase 6).

The golden snapshots (test/test_status_golden.py) check the 7-digit view of every writer
step; these tests cover the writers the golden cases do not run (casting, merge).
"""
import pandas as pd

from gwaslab.schema import status


def _aligned_pair():
    """Study 2 against study 1 alleles: rows 0-1 match, rows 2-3 swapped."""
    mold = status.from_legacy(pd.Series([1960010, 1960030, 1960000, 1960099], dtype="Int64"))
    df = pd.DataFrame({
        "SNPID": [f"1:{p}" for p in range(4)], "CHR": [1] * 4, "POS": list(range(100, 104)),
        "EA": ["G", "C", "A", "T"], "NEA": ["A", "T", "G", "C"], "BETA": [0.1] * 4, "SE": [0.1] * 4,
        "STATUS": status.from_legacy(pd.Series([1960099] * 4, dtype="Int64")),
        "EA_MOLD": ["G", "C", "G", "C"], "NEA_MOLD": ["A", "T", "A", "T"], "STATUS_MOLD": mold,
    })
    return df


def test_casting_writes_align_from_the_mold():
    from gwaslab.common.log import Log
    from gwaslab.harmonize.casting import _align_with_mold
    from gwaslab.qc.flip import flip_allele_stats

    out = _align_with_mold(_aligned_pair(), log=Log(verbose=False), suffixes=("_MOLD", ""))
    # row 0: the mold was swapped to match REF, this study was not: align match, no fixed bits
    # (v4 copied the mold's digit 6 = 1, docs_build/LOG.md E30)
    got = status.decode(out["STATUS"], ["align", "source", "fixed"])
    assert got["align"].tolist() == ["match", "flip", "flip", "flip"]
    assert got["fixed"].tolist()[0] == "none" and got["source"].tolist() == ["ref_sumstats"] * 4
    out = flip_allele_stats(out, log=Log(verbose=False))
    got = status.decode(out["STATUS"], ["align", "fixed"])
    assert got["align"].tolist() == ["match"] * 4 and got["fixed"].tolist()[1:] == ["swapped"] * 3
    assert out["EA"].astype(str).tolist() == ["G", "T", "G", "C"]


def test_merged_table_keeps_v5_codes_per_study():
    import gwaslab as gl
    from gwaslab.common.log import Log
    from gwaslab.ops.merge import merge_studies

    df = _aligned_pair()[["SNPID", "CHR", "POS", "EA", "NEA", "BETA", "SE"]].assign(P=0.1)
    frames = [gl.Sumstats(df, fmt="gwaslab", verbose=False).data for _ in range(2)]
    merged = merge_studies(frames, log=Log(verbose=False))
    assert {"STATUS_1", "STATUS_2"} <= set(merged.columns)
    assert (merged[["STATUS_1", "STATUS_2"]] >= 1 << 60).all().all()


def test_first_check_resets_nothing():
    # E32: allele unchecked -> snp keeps align; a checked value that changes resets it
    s = status.set(status.new(2), align="match")
    s = status.set(s, allele="snp")
    assert status.is_(s, align="match").all()
    s = status.set(s, [True, False], allele="insertion")
    assert status.get(s, "align").tolist() == ["unchecked", "match"]
    assert status.is_(status.set(s, data_changed=True, allele="insertion"), align="unchecked").all()


def test_fix_allele_empty_allele_is_indel():
    from gwaslab.common.log import Log
    from gwaslab.qc.fix_allele import fix_allele

    df = pd.DataFrame({"EA": pd.Categorical(["", "A", "A"]), "NEA": pd.Categorical(["C", "", "G"]),
                       "STATUS": status.new(3).array})
    out = fix_allele(df, log=Log(verbose=False))  # E33
    assert status.get(out["STATUS"], "allele").tolist() == ["indel", "indel", "snp"]


def test_fix_id_na_strings_are_missing_ids():
    from gwaslab.common.log import Log
    from gwaslab.qc.fix_sumstats import fix_id

    df = pd.DataFrame({"SNPID": ["NA", "", "1:100:A:G", "x"], "rsID": ["NA", None, "rs1", "abc"],
                       "STATUS": status.new(4).array})
    out = fix_id(df, log=Log(verbose=False))  # E31
    assert status.get(out["STATUS"], "snpid").tolist() == ["missing", "missing", "chrpos", "other"]
    assert status.get(out["STATUS"], "rsid").tolist() == ["missing", "missing", "original", "invalid"]
