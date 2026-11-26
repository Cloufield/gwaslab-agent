"""Chapter 5 (docs/tutorial/05-loci.md): lead variants, novel loci, nearest genes."""

from _common import collect_figures, enter_work


def main():
    enter_work()
    import gwaslab_agent as gl

    # --8<-- [start:lead]
    s = gl.load("t2d_hm.gsf")
    lead = s.get_lead(anno=True, out="t2d_leads.tsv")
    lead[["rsID", "CHR", "POS", "EAF", "BETA", "P", "GENE"]].head()
    # --8<-- [end:lead]
    assert len(lead) == 75, len(lead)
    print(lead.sort_values("P")[["SNPID", "rsID", "CHR", "POS", "EAF", "BETA", "P", "LOCATION", "GENE"]]
          .head(8).to_string())

    # --8<-- [start:known]
    import pandas as pd

    # loci of the first T2D GWAS wave (2007-2008), at their lead in this study
    known = pd.DataFrame({
        "CHR": [3, 3, 6, 8, 9, 10, 10, 11, 16, 17],
        "POS": [12383714, 185536223, 20686996, 118184783, 22134094,
                94436851, 114754088, 2858440, 53800954, 36099840],
        "GENE": ["PPARG", "IGF2BP2", "CDKAL1", "SLC30A8", "CDKN2B",
                 "HHEX", "TCF7L2", "KCNQ1", "FTO", "HNF1B"]})
    known.to_csv("known_loci.tsv", sep="\t", index=False)
    # --8<-- [end:known]

    # --8<-- [start:novel]
    nov = s.get_novel(known_path="known_loci.tsv", anno=True)
    nov["NOVEL"].value_counts()
    # --8<-- [end:novel]
    print(nov.columns.tolist())
    print(nov["NOVEL"].value_counts().to_string())
    print(nov.sort_values("P")[["SNPID", "CHR", "POS", "P", "GENE", "NOVEL"] +
                               [c for c in nov.columns if c.startswith("DISTANCE")]].head(12).to_string())

    # --8<-- [start:manhattan]
    strong = lead.loc[lead["P"] < 1e-20, "SNPID"].tolist()     # 14 loci
    s.plot_mqq(anno="GENENAME",
               anno_set=strong,                                # label only these
               anno_alias={"9:22134094_T_C": "CDKN2A/B"},      # own label text
               highlight=["7:127253550_C_T",                   # PAX4: chapter 6
                          "11:2858440_G_A"],                   # KCNQ1
               highlight_window_kb=1000,
               stratified=True,                                # QQ by MAF
               suggestive_level=1e-6,
               style_overrides={"figure.width": "double",
                                "axes.skip": 2, "axes.cut": 20,
                                "labels.rotation": 90},
               out="mqq_anno.png")
    # --8<-- [end:manhattan]

    # --8<-- [start:phenogram]
    nov["CLASS"] = nov["NOVEL"].map({True: "Novel", False: "Known"})
    nov.to_csv("t2d_loci.tsv", sep="\t", index=False)
    loci = gl.load("t2d_loci.tsv", fmt="gwaslab", build="19",
                   other=["GENE", "CLASS"])   # keep these columns
    loci.plot_phenogram(extract_leads=False, anno="GENE", color="CLASS",
                        style_overrides={"figure.width": "double"},
                        out="phenogram.png")
    # --8<-- [end:phenogram]

    # --8<-- [start:sankey]
    gl.plot_sankey(nov, columns=["CLASS", "BETA", "MAF"], color_by="source",
                   out="sankey_loci.png")
    # --8<-- [end:sankey]

    collect_figures("mqq_anno.png", "phenogram.png", "sankey_loci.png")


if __name__ == "__main__":
    main()
