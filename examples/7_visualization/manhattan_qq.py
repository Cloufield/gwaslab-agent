"""Figures for docs/Visualization.md (Manhattan, QQ, Manhattan + QQ)."""

from _common import t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()  # _common.py "load" snippet

    # --8<-- [start:mqq]
    # axes.skip: the y axis starts at -log10(P) = 2 and the many points below are not drawn
    s.plot_mqq(style_overrides={"figure.width": "double", "axes.skip": 2}, out="mqq.png")
    # --8<-- [end:mqq]

    # --8<-- [start:manhattan]
    s.plot_manhattan(style_overrides={"figure.width": "double", "axes.skip": 2}, out="manhattan.png")
    # --8<-- [end:manhattan]

    # --8<-- [start:qq]
    s.plot_qq(out="qq.png")
    # --8<-- [end:qq]

    # --8<-- [start:anno]
    s.plot_manhattan(anno="GENENAME", style_overrides={"figure.width": "double", "axes.skip": 2},
                     out="manhattan_anno.png")
    # --8<-- [end:anno]

    # --8<-- [start:highlight]
    s.plot_manhattan(highlight=["7:127253550_C_T", "10:114758349_C_T"],
                     suggestive_level=1e-6,
                     style_overrides={"figure.width": "double", "axes.skip": 2},
                     out="manhattan_highlight.png")
    # --8<-- [end:highlight]

    # --8<-- [start:stratified]
    s.plot_qq(stratified=True, out="qq_stratified.png")
    # --8<-- [end:stratified]


if __name__ == "__main__":
    main()
