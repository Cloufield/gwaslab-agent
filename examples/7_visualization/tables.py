"""Figures for docs/GeneticCorrelation.md and docs/SankeyPlot.md."""

import pandas as pd

import gwaslab as gl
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


if __name__ == "__main__":
    main()
