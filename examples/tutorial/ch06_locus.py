"""Chapter 6 (docs/tutorial/06-locus.md): one locus, regional plot with LD, LD matrix."""

from _common import collect_figures, enter_work

LEAD = "7:127253550_C_T"   # rs2233580, PAX4


def main():
    enter_work()
    import gwaslab_agent as gl

    # --8<-- [start:region]
    s = gl.load("t2d_hm.gsf")
    s.plot_region(region="7:126753550-127753550",
                  ld_vcf="1kg_eas_chr7.vcf.gz",
                  style_overrides={"figure.width": "double"},
                  out="region_ld.png")
    # --8<-- [end:region]

    # --8<-- [start:ld_block]
    s.plot_ld_block(region="7:127203550-127303550",
                    vcf_path="1kg_eas_chr7.vcf.gz",
                    highlight=["7:127253550_C_T"],
                    out="ld_block.png")
    # --8<-- [end:ld_block]

    # --8<-- [start:ld_matrix]
    variants, r2 = s.get_ld_matrix_from_vcf(vcf_path="1kg_eas_chr7.vcf.gz",
                                           region="7:127153550-127353550")
    variants.shape, r2.shape
    # --8<-- [end:ld_matrix]
    import numpy as np
    print(variants.shape, r2.shape, int(np.isnan(r2).sum()))
    print(variants.head().to_string())
    i = int(np.flatnonzero(variants["SNPID"].to_numpy() == LEAD)[0])
    variants = variants.assign(R2_LEAD=r2[i])
    print(variants.sort_values("P").head(10).to_string())
    print("r2>0.8 with lead:", int((variants["R2_LEAD"] > 0.8).sum()))

    collect_figures("region_ld.png", "ld_block.png")


if __name__ == "__main__":
    main()
