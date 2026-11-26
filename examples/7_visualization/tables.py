"""Figures for docs/GeneticCorrelation.md and docs/SankeyPlot.md."""

import pandas as pd

import gwaslab_agent as gl
from _common import RG_TABLE, t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:rg]
    rg = pd.read_table(RG_TABLE)  # LDSC rg results: p1, p2, rg, se, z, p
    traits = ["Height", "BMI", "T2D", "HbA1c", "TG", "HDL-C", "LDL-C", "SBP", "DBP", "UA", "eGFR", "CRP"]
    gl.plot_rg(rg, order=traits, out="rg.png")
    # --8<-- [end:rg]

    # --8<-- [start:rg_values]
    gl.plot_rg(rg, order=traits, show_rg="upper", correction="bonferroni",
               style_overrides={"figure.width": "onehalf"}, out="rg_values.png")
    # --8<-- [end:rg_values]

    # --8<-- [start:sankey]
    s.plot_sankey(columns=["MAF", "P"], out="sankey.png")
    # --8<-- [end:sankey]

    # --8<-- [start:sankey3]
    s.plot_sankey(columns=["MAF", "BETA", "P"], color_by="source",
                  style_overrides={"figure.width": "double"}, out="sankey_three.png")
    # --8<-- [end:sankey3]

    # --8<-- [start:sankey_full]
    # Each illustrative row represents a group of variants with the same values.
    variants = pd.DataFrame({
        "CHR": 1, "POS": range(10_000, 10_010),
        "EAF": [0.18, 0.19, 0.30, 0.04, 0.03, 0.025, 0.008, 0.006, 0.005, 0.0005],
        "BETA": [0.07, -0.22, 0.02, 0.13, 0.06, 0.025, 0.23, -0.11, 0.015, 0.32],
        "P": [3e-7, 1e-10, 0.6, 1e-10, 2e-6, 0.4, 3e-9, 1e-6, 0.8, 3e-9],
        "flow_weight": [7, 11, 24, 9, 12, 16, 8, 8, 13, 4],
    })
    study = gl.Sumstats(variants, fmt="gwaslab", build="19", other=["flow_weight"])
    study.plot_sankey(columns=["MAF", "BETA", "P"], weight="flow_weight", color_by="source",
                      stage_labels=["Minor allele frequency", "Absolute effect", "P-value"],
                      title="Illustrative weighted variant flows",
                      style_overrides={"figure.width": "double", "sankey.link_alpha": 0.55},
                      out="sankey_full.png")
    # --8<-- [end:sankey_full]


if __name__ == "__main__":
    main()
