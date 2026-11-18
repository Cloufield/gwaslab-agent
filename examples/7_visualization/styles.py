"""Figures for docs/Styles.md (the gwaslab theme and style_overrides)."""

from _common import VCF, t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:gwaslab]
    s.plot_mqq(out="style_gwaslab.png")  # style="gwaslab" is the default
    s.plot_region(region="7:126753550-127753550", ld_vcf=VCF,
                  out="style_gwaslab_region.png")
    # --8<-- [end:gwaslab]

    # --8<-- [start:overrides]
    s.plot_manhattan(
        style_overrides={
            "figure.width": "double",
            "chromosome.colors": ["#0072B2", "#56B4E9"],
            "scatter.size": 2,
            "thresholds.color": "#D55E00",
        },
        out="style_overrides.png",
    )
    # --8<-- [end:overrides]

    # --8<-- [start:vector]
    s.plot_manhattan(style_overrides={"figure.width": "double"}, out="manhattan.pdf")
    # --8<-- [end:vector]


if __name__ == "__main__":
    main()
