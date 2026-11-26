"""Figures for docs/PhenogramPlot.md (the SNP density figure uses BMI: two_studies.py)."""

import pandas as pd
from _common import t2d, to_fig_dir

import gwaslab_agent as gl

# Illustrative table of loci from three traits (GRCh37 positions near each gene).
LOCI = [
    ("TMEM18", 2, 630_000, "BMI;T2D"), ("GCKR", 2, 27_730_000, "T2D;BMI"), ("PPARG", 3, 12_390_000, "T2D"),
    ("CDKAL1", 6, 20_680_000, "T2D;HEIGHT"), ("GCK", 7, 44_230_000, "T2D"),
    ("CDKN2A,CDKN2B", 9, 22_130_000, "T2D;HEIGHT"), ("CDC123", 10, 12_310_000, "T2D"),
    ("ZMIZ1", 10, 80_940_000, "T2D;HEIGHT"), ("HHEX", 10, 94_460_000, "T2D"),
    ("TCF7L2", 10, 114_760_000, "T2D;BMI"), ("PLEKHA1", 10, 124_190_000, "T2D;BMI;HEIGHT"),
    ("KCNQ1", 11, 2_850_000, "T2D"), ("BDNF", 11, 27_680_000, "BMI;T2D"), ("HMGA2", 12, 66_350_000, "HEIGHT;T2D"),
    ("AP3S2,C15orf38-AP3S2", 15, 90_390_000, "T2D"), ("FTO", 16, 53_800_000, "BMI;T2D"),
    ("MC4R", 18, 57_850_000, "BMI;T2D"), ("GIPR", 19, 46_180_000, "BMI"), ("GDF5", 20, 34_020_000, "HEIGHT"),
]


# --8<-- [start:phenogram_ancestry_subtype]
def phenogram_ancestry_subtype(out="phenogram_ancestry_subtype.png"):
    # One row per illustrative report at a GRCh37 position.
    loci = pd.DataFrame([
        (2, 630_000, "Locus A", "AFR", "Subtype 1"),
        (2, 630_000, "Locus A", "EAS", "Subtype 1"),
        (2, 630_000, "Locus A", "EAS", "Subtype 2"),
        (2, 630_000, "Locus A", "EAS", "Subtype 2"),  # duplicate report
        (3, 12_390_000, "Locus B", "EUR", "Subtype 2"),
        (6, 20_680_000, "Locus C", "AFR", "Subtype 3"),
        (7, 127_250_000, "Locus D", "EAS", "Subtype 2"),
        (10, 114_760_000, "Locus E", "EUR", "Subtype 1"),
        (11, 2_850_000, "Locus F", "AFR", "Subtype 3"),
        (23, 78_000_000, "Locus X", "EUR", "Subtype 3"),
    ], columns=["CHR", "POS", "label", "ancestry", "subtype"])
    study = gl.Sumstats(loci, fmt="gwaslab", build="19", other=["label", "ancestry", "subtype"])
    fig = study.plot_phenogram(
        extract_leads=False, anno="label", shape="subtype", color="ancestry",
        include_sex_chr=True, only_annotated_chr=True,
        style_overrides={"figure.width": "double", "phenogram.ncols": 4,
                         "phenogram.colors": ["#0072B2", "#D55E00", "#009E73"],
                         "phenogram.markers": ["o", "s", "^"], "phenogram.fontweight": "bold",
                         "phenogram.halo_width": 0},
        out=out,
    )
    return fig
# --8<-- [end:phenogram_ancestry_subtype]


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:phenogram]
    s.plot_phenogram(sig_level=5e-8, out="phenogram.png")
    # --8<-- [end:phenogram]

    # --8<-- [start:phenogram_anno]
    s.plot_phenogram(sig_level=1e-15, anno="rsID", only_annotated_chr=True,
                     style_overrides={"figure.width": "double"},
                     out="phenogram_anno.png")
    # --8<-- [end:phenogram_anno]

    loci = pd.DataFrame([(g, c, p, t) for g, c, p, traits in LOCI for t in traits.split(";")],
                        columns=["GENENAME", "CHR", "POS", "TRAIT"])
    # --8<-- [start:phenogram_group]
    gl.Sumstats(loci, fmt="gwaslab", build="19").plot_phenogram(
        extract_leads=False, anno="GENENAME", group="TRAIT", only_annotated_chr=True,
        style_overrides={"figure.width": "double", "phenogram.fontstyle": "italic"},
        out="phenogram_group.png")
    # --8<-- [end:phenogram_group]

    # whether each trait-locus pair is new (illustrative)
    loci["EVIDENCE"] = ["novel" if i % 3 == 0 else "known" for i in range(len(loci))]
    # --8<-- [start:phenogram_shape_color]
    gl.Sumstats(loci, fmt="gwaslab", build="19").plot_phenogram(
        extract_leads=False, anno="GENENAME", shape="TRAIT", color="EVIDENCE", only_annotated_chr=True,
        style_overrides={"figure.width": "double", "phenogram.fontstyle": "italic"},
        out="phenogram_shape_color.png")
    # --8<-- [end:phenogram_shape_color]

    phenogram_ancestry_subtype()


if __name__ == "__main__":
    main()
