"""Figures for docs/RegionalPlot.md."""

from _common import VCF, t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:basic]
    s.plot_region(region="7:126753550-127753550", out="region.png")
    # --8<-- [end:basic]

    # --8<-- [start:ld]
    s.plot_region(region="7:126753550-127753550", ld_vcf=VCF,
                  out="region_ld.png")
    # --8<-- [end:ld]

    # --8<-- [start:lead]
    s.plot_region(region="7:126753550-127753550", ld_vcf=VCF,
                  lead=["7:127253550_C_T"], show_recombination=False,
                  style_overrides={"figure.width": "double"},
                  out="region_lead.png")
    # --8<-- [end:lead]


if __name__ == "__main__":
    main()
