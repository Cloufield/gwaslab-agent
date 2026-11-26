"""Figures for docs/MiamiPlot.md, docs/EffectSize.md (two studies), docs/AlleleFrequency.md
and docs/BrisbanePlot.md. Needs the BBJ BMI and height sample data
(``bash examples/0_sample_data/download_sample_data.sh``)."""

import functools

import pandas as pd

import gwaslab_agent as gl
from _common import BMI, HEIGHT, REPO, require, to_fig_dir

# --8<-- [start:mc4r_vcf]
mc4r_vcf = REPO / "test/ref/1kg_eas_hg19.chr18_57600000_58100000.vcf.gz"
# --8<-- [end:mc4r_vcf]


@functools.lru_cache(maxsize=None)
def load():
    """BMI, height and both together, after QC (loaded once; complex.py uses them too)."""
    require(BMI, HEIGHT)
    # --8<-- [start:load]
    import gwaslab_agent as gl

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


# --8<-- [start:miami_full]
def miami_full(bmi, height, multi, out="miami_full.png"):
    # Label the top association in the MC4R window independently for each study.
    per_study = {}
    for study, name in ((bmi, "BMI"), (height, "Height")):
        region = study.data.query("CHR == 18 and 57_600_000 <= POS <= 58_100_000")
        lead = str(region.loc[region["P"].idxmin(), "SNPID"])
        per_study[name] = {"anno": "CHR:POS", "anno_set": [lead],
                           "anno_alias": {lead: "MC4R"}, "highlight": [lead]}
    return multi.plot_miami(per_study=per_study, suggestive_level=1e-6, highlight_window_kb=250,
                            title="BioBank Japan BMI and height",
                            style_overrides={"figure.width": "double", "axes.skip": 3}, out=out)
# --8<-- [end:miami_full]


def effect_multi_full(bmi, height, multi):
    # --8<-- [start:effect_multi_full]
    # Select shared variants, then compute R² on a small copy of each study.
    bmi_leads = bmi.get_lead(sig_level=5e-8)
    common = multi.data.loc[multi.data["SNPID"].isin(bmi_leads["SNPID"])].dropna(subset=["BETA_1", "BETA_2"])
    selected = common.nsmallest(6, "P_1")["SNPID"].tolist()
    subsets = []
    for study in (bmi, height):
        subset = gl.Sumstats(study.data.loc[study.data["SNPID"].isin(selected)],
                             fmt="gwaslab", build="19", verbose=False)
        subset.get_per_snp_r2(mode="q", var_y=1.0, verbose=False)
        subsets.append(subset)
    effects = gl.SumstatsMulti(subsets, names=["BMI", "Height"], verbose=False)
    effects.plot_effect_multi(variant_ids=selected, label="SNPID", side_panels=True,
                              title="Effect sizes and per-variant R²",
                              style_overrides={"figure.width": "double"}, out="effect_multi_full.png")
    # --8<-- [end:effect_multi_full]


def compare_effect_full(multi):
    # --8<-- [start:compare_effect_full]
    # Label up to three heterogeneous variants with the largest effect differences.
    multi.plot_compare_effect(het_test="fdr", het_level=0.05, wc_correction=True,
                                 anno="SNPID",
                                 title="BMI and height effect comparison",
                                 style_overrides={"figure.width": "double", "labels.max": 3},
                                 out="compare_effect_full.png")
    # --8<-- [end:compare_effect_full]


def compare_af_full():
    # --8<-- [start:compare_af_full]
    # Illustrative studies share the same alleles and each variant's position.
    freq_a = [0.03, 0.06, 0.10, 0.13, 0.18, 0.22, 0.28, 0.34, 0.40, 0.48, 0.56, 0.68, 0.77, 0.88]
    freq_b = [0.04, 0.07, 0.09, 0.32, 0.16, 0.26, 0.30, 0.35, 0.38, 0.49, 0.35, 0.67, 0.78, 0.89]
    variants = pd.DataFrame({"CHR": 1, "POS": range(10_000, 10_000 + len(freq_a)), "EA": "A", "NEA": "C"})
    studies = [gl.Sumstats(variants.assign(EAF=eaf), fmt="gwaslab", build="19", verbose=False)
               for eaf in (freq_a, freq_b)]
    pair = gl.SumstatsMulti(studies, names=["Study A", "Study B"], verbose=False)
    pair.plot_compare_af(daf_threshold=0.16, title="Effect allele frequencies in two illustrative studies",
                         style_overrides={"figure.width": "double"}, out="compare_af_full.png")
    # --8<-- [end:compare_af_full]


def stacked_region(multi):
    # --8<-- [start:stacked]
    fig = multi.plot_stacked(
        region="18:57600000-58100000", ld_vcf=mc4r_vcf,
        lead=["18:57851097:T:C"],  # rs17782313 in both panels
        style_overrides={"figure.width": "double"},
        out="stacked_region.png",
    )
    # --8<-- [end:stacked]
    return fig


def stacked_region_two_refs(multi):
    # --8<-- [start:stacked_two_refs]
    refs = ["18:57851097:T:C", "18:57961874:C:T"]  # rs17782313, rs1457487
    fig = multi.plot_stacked(
        region="18:57600000-58100000", ld_vcf=mc4r_vcf, lead=refs,
        style_overrides={"figure.width": "double", "ld.legend": "bars"},
        out="stacked_region_two_refs.png",
    )
    # --8<-- [end:stacked_two_refs]
    return fig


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

    stacked_region(multi)
    stacked_region_two_refs(multi)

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

    # --8<-- [start:lead_overlap]
    multi.plot_lead_overlap(sig_level=5e-8, window_kb=500, out="lead_overlap.png")
    # --8<-- [end:lead_overlap]

    # --8<-- [start:scatter]
    # any two numeric columns of a table: the BMI and height effects of the BMI leads above
    pairs = multi.data.loc[multi.data["SNPID"].isin(leads["SNPID"])]
    gl.plot_scatter(pairs, x="BETA_1", y="BETA_2", x_se="SE_1", y_se="SE_2",
                    xlabel="Effect on BMI", ylabel="Effect on height", out="scatter.png")
    # --8<-- [end:scatter]

    miami_full(bmi, height, multi)
    effect_multi_full(bmi, height, multi)
    compare_effect_full(multi)
    compare_af_full()


if __name__ == "__main__":
    main()
