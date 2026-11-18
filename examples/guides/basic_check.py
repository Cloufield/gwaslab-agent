"""Code shown in docs/guides/qc/basic-check.md (included between the snippet markers).

Runs on repository data: ``test/raw/dirty_sumstats.tsv`` has one problem per row (bad
CHR, POS, alleles, out-of-range statistics, duplicates, multi-allelic variants).
"""

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DIRTY = str(REPO / "test" / "raw" / "dirty_sumstats.tsv")


def main():
    import gwaslab as gl

    path = DIRTY
    # --8<-- [start:quick]
    s = gl.load(path, fmt="auto", build="19")
    s.basic_check(remove=True, remove_dup=True)
    # --8<-- [end:quick]
    assert len(s.data) == 20, len(s.data)

    # --8<-- [start:flag_only]
    s = gl.load(path, fmt="auto", build="19")
    s.basic_check()                      # fix and flag; rows with bad statistics are dropped
    s.data["STATUS"].value_counts()      # the STATUS code records what was fixed
    # --8<-- [end:flag_only]
    assert len(s.data) == 36, len(s.data)

    # --8<-- [start:custom]
    s = gl.load(path, fmt="auto", build="19")
    s.fix_id()
    s.fix_chr(remove=True)
    s.fix_pos(remove=True, upper_limit=300_000_000)
    s.fix_allele(remove=True)
    s.check_sanity(ranges={"P": [1e-300, 1]})
    s.remove_dup(mode="dm")
    s.sort_coordinate()
    # --8<-- [end:custom]


if __name__ == "__main__":
    main()
