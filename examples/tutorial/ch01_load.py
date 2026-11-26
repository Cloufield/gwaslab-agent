"""Chapter 1 (docs/tutorial/01-load.md): load the sumstats and look at them."""

from _common import enter_work


def main():
    enter_work()

    # --8<-- [start:load]
    import gwaslab_agent as gl

    s = gl.load("bbj_t2d.txt.gz", fmt="auto", build="19",
                study="BBJ_T2D", trait="Type 2 diabetes",
                ancestry="EAS", exclude=["STATUS"])
    # --8<-- [end:load]
    assert len(s.data) == 1_103_020

    # --8<-- [start:data]
    s.data.head()
    # --8<-- [end:data]
    print(s.data.head().to_string())

    # --8<-- [start:meta]
    s.build, s.trait, s.ancestry
    # --8<-- [end:meta]
    print(s.build, s.trait, s.ancestry)

    # --8<-- [start:summary]
    info = s.summary()
    info["variants"], info["samples"]
    # --8<-- [end:summary]
    print(info["variants"], info["samples"], info["MAF"], info["p_values"], sep="\n")

    # --8<-- [start:save]
    s.save(fmt="gsf", out="t2d_raw")
    # --8<-- [end:save]


if __name__ == "__main__":
    main()
