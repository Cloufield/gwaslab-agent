"""Figures for docs/RegionalPlot.md."""

from _common import PAX4_GTF, VCF, t2d, to_fig_dir
from complex import T2D_LEAD, T2D_REGION, second_lead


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

    # --8<-- [start:region_full]
    leads = [T2D_LEAD, second_lead(s, T2D_REGION, T2D_LEAD)]
    s.plot_region(
        region=T2D_REGION, ld_vcf=VCF, lead=leads, gtf=PAX4_GTF,
        show_genes=True, show_recombination=True,
        anno="CHR:POS", anno_set=leads,
        anno_alias={T2D_LEAD: "PAX4"}, highlight=[T2D_LEAD],
        title="BBJ type 2 diabetes at the PAX4 locus",
        style_overrides={"figure.width": "double", "ld.legend": "bars"},
        out="region_full.png",
    )
    # --8<-- [end:region_full]


if __name__ == "__main__":
    main()
