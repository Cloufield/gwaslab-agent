"""Figures for docs/EffectSize.md (single-study part), docs/TrumpetPlot.md and docs/ForestPlot.md."""

import pandas as pd

import gwaslab as gl
from _common import t2d, to_fig_dir


def main():
    to_fig_dir()
    s = t2d()

    # --8<-- [start:effect]
    leads = s.get_lead(sig_level=5e-8)
    top = leads.sort_values("P").head(12)
    s.plot_effect(variant_ids=list(top["SNPID"]), out="effect.png")
    # --8<-- [end:effect]

    # --8<-- [start:trumpet]
    s.plot_trumpet(trait="binary", n_case=36614, n_control=155150, prevalence=0.1,
                   power=[0.2, 0.5, 0.8], out="trumpet.png")
    # --8<-- [end:trumpet]

    # --8<-- [start:power]
    # one quantity may take several values: one curve each
    gl.plot_power(trait="binary", n_case=[36614], n_control=[155150],
                  prevalence=[0.01, 0.1, 0.3], out="power.png")
    # --8<-- [end:power]

    # --8<-- [start:power_x]
    gl.plot_power_x(x="n_samples", trait="quantitative", x_range=[10000, 500000],
                    maf=[0.01, 0.05, 0.2], effect=[0.05], out="power_x.png")
    # --8<-- [end:power_x]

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
