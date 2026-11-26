"""Three BioBank Japan traits on a shared GRCh37 chromosome axis."""

import gwaslab_agent as gl
from _common import BMI, HEIGHT, T2D, require, to_fig_dir


def main():
    require(T2D, BMI, HEIGHT)
    to_fig_dir()

    # --8<-- [start:stacked_three]
    studies = []
    for name, path, fmt in [
        ("Type 2 diabetes", T2D, "gwaslab"),
        ("BMI", BMI, "ssf"),
        ("Height", HEIGHT, "ssf"),
    ]:
        study = gl.load(path, fmt=fmt, build="19", trait=name,
                        include=["CHR", "POS", "EA", "NEA", "P"])
        study.filter_variants(kind="hapmap3")
        study.basic_check(remove=True, remove_dup=True)
        studies.append(study)

    multi = gl.SumstatsMulti(studies)
    figure = multi.plot_stacked(
        style_overrides={"figure.width": "double"},
        out="bbj_three_traits_stacked.png",
    )
    # --8<-- [end:stacked_three]
    return figure


if __name__ == "__main__":
    main()
