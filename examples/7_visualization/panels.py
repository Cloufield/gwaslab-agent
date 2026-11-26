"""Figures for docs/PanelSystem.md (plot_panels, plot_track, plot_ld_block)."""

import os
from pathlib import Path

import gwaslab_agent as gl
from _common import PAX4_GTF, VCF, t2d, to_fig_dir

GTF = os.path.expanduser("~/.gwaslab_agent/Homo_sapiens.GRCh37.87.chr.protein_coding.gtf.gz")
LAYOUT = Path(__file__).with_name("panels_layout.yaml")


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:track]
    gl.plot_track(GTF, region="7:127053550-127453550", highlight=[127253550],
                  out="track.png")
    # --8<-- [end:track]

    # --8<-- [start:track_full]
    gl.plot_track(PAX4_GTF, region="7:127053550-127453550", file_format="gtf",
                  feature_type="gene", name_column="gene_name", highlight=[127_253_550],
                  title="Ensembl gene models around PAX4", ylabel="Genes",
                  style_overrides={"figure.width": "double"}, out="track_full.png")
    # --8<-- [end:track_full]

    # --8<-- [start:ld_block]
    s.plot_ld_block(region="7:127203550-127303550", vcf_path=VCF,
                    highlight=["7:127253550_C_T"], out="ld_block.png")
    # --8<-- [end:ld_block]

    # --8<-- [start:panels]
    gl.plot_panels(LAYOUT, data={"sumstats": s}, out="panels.png")
    # --8<-- [end:panels]


if __name__ == "__main__":
    main()
