"""Chapter 2 (docs/tutorial/02-qc.md): standard QC, STATUS, inflation and filters."""

from _common import collect_figures, enter_work


def main():
    enter_work()
    import gwaslab_agent as gl

    # --8<-- [start:check]
    s = gl.load("t2d_raw.gsf")
    s.basic_check(remove=True, remove_dup=True)
    # --8<-- [end:check]
    assert len(s.data) == 1_102_246, len(s.data)

    # --8<-- [start:status]
    s.lookup_status()
    # --8<-- [end:status]
    print(s.lookup_status().to_string())

    # --8<-- [start:gc]
    s.get_gc()
    # --8<-- [end:gc]
    print("lambda", s.get_gc(verbose=False))

    # --8<-- [start:qq]
    s.plot_qq(stratified=True, out="qq_by_maf.png")
    # --8<-- [end:qq]

    # --8<-- [start:filter]
    common = s.copy()
    common.filter_value(expr="EAF >= 0.01 AND EAF <= 0.99")
    common.get_gc()
    # --8<-- [end:filter]
    print("rows", len(common.data), "lambda", common.get_gc(verbose=False))

    # --8<-- [start:save]
    s.save(fmt="gsf", out="t2d_qc")
    # --8<-- [end:save]

    flagged, remaining = messy()
    print(flagged.to_string())
    print("messy rows", remaining)

    collect_figures("qq_by_maf.png")


def messy():
    """The page's messy-file example (``messy.tsv`` in the working folder).

    Returns the STATUS table after the first call and the number of rows the second keeps.
    """
    import gwaslab_agent as gl

    # --8<-- [start:messy]
    m = gl.load("messy.tsv", fmt="auto", build="19")
    m.basic_check()            # fix and flag, keep the rows
    m.lookup_status()
    # --8<-- [end:messy]
    flagged = m.lookup_status()
    # --8<-- [start:messy_remove]
    m.basic_check(remove=True, remove_dup=True)
    # --8<-- [end:messy_remove]
    return flagged, len(m.data)


if __name__ == "__main__":
    main()
