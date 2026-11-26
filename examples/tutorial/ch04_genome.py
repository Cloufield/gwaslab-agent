"""Chapter 4 (docs/tutorial/04-genome-wide.md): Manhattan and QQ plots, SNP density."""

from _common import collect_figures, enter_work


def main():
    enter_work()
    import gwaslab_agent as gl

    # --8<-- [start:mqq]
    s = gl.load("t2d_hm.gsf")
    s.plot_mqq(out="mqq.png")
    # --8<-- [end:mqq]

    # --8<-- [start:mqq_tuned]
    s.plot_mqq(suggestive_level=1e-6,
               title="Type 2 diabetes, BBJ",
               style_overrides={"figure.width": "double",
                                "axes.skip": 2,     # start the y axis at 2
                                "axes.cut": 30},    # compress above 30
               out="mqq_tuned.png")
    # --8<-- [end:mqq_tuned]

    # --8<-- [start:density]
    s.plot_snp_density(window_kb=500, sig_level=5e-8,
                       style_overrides={"figure.width": "double"},
                       out="snp_density.png")
    # --8<-- [end:density]

    collect_figures("mqq.png", "mqq_tuned.png", "snp_density.png")


if __name__ == "__main__":
    main()
