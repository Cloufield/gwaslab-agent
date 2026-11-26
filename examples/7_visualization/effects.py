"""Figures for docs/EffectSize.md (single-study part), docs/TrumpetPlot.md and docs/ForestPlot.md."""

import pandas as pd

import gwaslab_agent as gl
from _common import t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:effect]
    leads = s.get_lead(sig_level=5e-8)
    top = leads.sort_values("P").head(12)
    s.plot_effect(variant_ids=list(top["SNPID"]), out="effect.png")
    # --8<-- [end:effect]

    # --8<-- [start:effect_full]
    selected = leads.dropna(subset=["rsID", "BETA", "SE", "EAF"]).nsmallest(6, "P")
    loci = gl.Sumstats(selected, fmt="gwaslab", build="19")
    loci.get_per_snp_r2(mode="b", n_case=36_614, n_control=155_150, prevalence=0.1)
    loci.plot_effect(variant_ids=selected["SNPID"].tolist(), label="rsID", side_panels=True,
                     title="BBJ type 2 diabetes lead variants",
                     style_overrides={"figure.width": "double"},
                     out="effect_full.png")
    # --8<-- [end:effect_full]

    # --8<-- [start:trumpet]
    s.plot_trumpet(trait="binary", n_case=36614, n_control=155150, prevalence=0.1,
                   power=[0.2, 0.5, 0.8], out="trumpet.png")
    # --8<-- [end:trumpet]

    # --8<-- [start:trumpet_full]
    # Use a lead table to keep the colour and size encodings readable.
    top = leads.assign(frequency=leads["EAF"].map(lambda af: "MAF < 5%" if min(af, 1 - af) < 0.05 else "MAF ≥ 5%"))
    loci = gl.Sumstats(top, fmt="gwaslab", build="19", other=["frequency"])
    pax4 = "7:127253550_C_T"
    loci.plot_trumpet(trait="binary", n_case=36_614, n_control=155_150, prevalence=0.1,
                      power=[0.2, 0.5, 0.8], hue="frequency", size="MLOG10P", highlight=[pax4],
                      anno="CHR:POS", anno_set=[pax4], anno_alias={pax4: "PAX4"},
                      title="Power and lead variants for type 2 diabetes",
                      style_overrides={"figure.width": "double"}, out="trumpet_full.png")
    # --8<-- [end:trumpet_full]

    # --8<-- [start:power]
    # one quantity may take several values: one curve each
    gl.plot_power(trait="binary", n_case=[36614], n_control=[155150],
                  prevalence=[0.01, 0.1, 0.3], out="power.png")
    # --8<-- [end:power]

    # --8<-- [start:power_x]
    gl.plot_power_x(x="n_samples", trait="quantitative", x_range=[10000, 500000],
                    maf=[0.01, 0.05, 0.2], effect=[0.05], out="power_x.png")
    # --8<-- [end:power_x]

    # --8<-- [start:power_x_full]
    gl.plot_power_x(x="n_samples", trait="quantitative", x_range=[10_000, 500_000],
                    maf=[0.01, 0.05, 0.2], effect=[0.05], power_lines=[0.5, 0.8],
                    title="Power by sample size and minor allele frequency",
                    style_overrides={"figure.width": "double"}, out="power_x_full.png")
    # --8<-- [end:power_x_full]

    # --8<-- [start:forest]
    studies = pd.DataFrame({
        "study": ["Cohort A", "Cohort B", "Cohort C", "Cohort D", "Cohort E"],
        "ancestry": ["EAS", "EAS", "EUR", "EUR", "EUR"],
        "beta": [0.21, 0.17, 0.12, 0.15, 0.09],
        "se": [0.04, 0.06, 0.03, 0.05, 0.04],
    })
    gl.plot_forest(studies, study_col="study", group_col="ancestry", out="forest.png")
    # --8<-- [end:forest]


if __name__ == "__main__":
    main()
