"""Figures for docs/Styles.md (themes and style_overrides)."""

from _common import VCF, t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:academic]
    s.plot_mqq(out="style_academic.png")  # style="academic" is the default
    # --8<-- [end:academic]

    # --8<-- [start:presentation]
    s.plot_mqq(style="presentation", out="style_presentation.png")
    # --8<-- [end:presentation]

    # --8<-- [start:classic]
    s.plot_mqq(style="classic", style_overrides={"figure.width": "double"}, out="style_classic.png")
    s.plot_region(region="7:126753550-127753550", ld_vcf=VCF, style="classic",
                  out="style_classic_region.png")
    # --8<-- [end:classic]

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
