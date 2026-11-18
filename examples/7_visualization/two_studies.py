"""Figures for docs/MiamiPlot.md, docs/EffectSize.md (two studies), docs/AlleleFrequency.md
and docs/BrisbanePlot.md. Needs the BBJ BMI and height sample data
(``bash examples/0_sample_data/download_sample_data.sh``)."""

import functools

from _common import BMI, HEIGHT, require, to_fig_dir

# MC4R: significant for both traits (BMI P = 2e-36, height P = 1e-16), GRCh37
STACKED_REGION = "18:57600000-58100000"


@functools.lru_cache(maxsize=None)
def load():
    """BMI, height and both together, after QC (loaded once; complex.py uses them too)."""
    require(BMI, HEIGHT)
    # --8<-- [start:load]
    import gwaslab as gl

    bmi = gl.Sumstats(BMI, fmt="ssf", build="19", study="BMI")
    height = gl.Sumstats(HEIGHT, fmt="ssf", build="19", study="Height")
    for s in (bmi, height):
        s.basic_check()
        s.fix_id(fixid=True, forcefixid=True)  # the files have no variant IDs: CHR:POS:NEA:EA
        s.filter_value(expr="EAF > 0.01 AND EAF < 0.99")  # rare variants: unstable effects
        s.fill_data(cols=["MLOG10P"])

    multi = gl.SumstatsMulti([bmi, height], names=["BMI", "Height"])
    # --8<-- [end:load]
    return bmi, height, multi


def main():
    bmi, height, multi = load()
    to_fig_dir()

    # --8<-- [start:density]
    bmi.plot_snp_density(window_kb=500, sig_level=5e-8,
                         style_overrides={"figure.width": "double"},
                         out="snp_density.png")
    # --8<-- [end:density]

    # --8<-- [start:miami]
    # axes.skip: both halves start at -log10(P) = 3; the millions of points below are not drawn
    multi.plot_miami(style_overrides={"figure.width": "double", "axes.skip": 3}, out="miami.png")
    # --8<-- [end:miami]

    # --8<-- [start:miami_anno]
    multi.plot_miami(anno="GENENAME", style_overrides={"figure.width": "double", "axes.skip": 3},
                     out="miami_anno.png")
    # --8<-- [end:miami_anno]

    # --8<-- [start:stacked]
    multi.plot_stacked(region=STACKED_REGION, out="stacked_region.png")
    # --8<-- [end:stacked]

    # --8<-- [start:stacked_gw]
    multi.plot_stacked(style_overrides={"figure.width": "double", "axes.skip": 3}, out="stacked_genome.png")
    # --8<-- [end:stacked_gw]

    # --8<-- [start:stacked_qq]
    multi.plot_stacked(qq=True, style_overrides={"figure.width": "double", "axes.skip": 3}, out="stacked_genome_qq.png")
    # --8<-- [end:stacked_qq]

    # --8<-- [start:compare_effect]
    multi.plot_compare_effect(sig_level=5e-8, out="compare_effect.png")
    # --8<-- [end:compare_effect]

    # --8<-- [start:compare_effect_het]
    multi.plot_compare_effect(sig_level=5e-8, het_test="fdr", out="compare_effect_het.png")
    # --8<-- [end:compare_effect_het]

    # --8<-- [start:effect_multi]
    leads = bmi.get_lead(sig_level=5e-8).sort_values("P").head(10)
    multi.plot_effect_multi(variant_ids=list(leads["SNPID"]), out="effect_multi.png")
    # --8<-- [end:effect_multi]

    # --8<-- [start:compare_af]
    multi.plot_compare_af(out="compare_af.png")
    # --8<-- [end:compare_af]


if __name__ == "__main__":
    main()
