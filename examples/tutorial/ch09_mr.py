"""Chapter 9: two-sample MR and sensitivity plots with synthetic summary statistics."""

import os

from _common import WORK, collect_figures


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    os.chdir(WORK)

    # --8<-- [start:run]
    from pathlib import Path

    import numpy as np
    import pandas as pd
    import gwaslab_agent as gl

    exposure = pd.DataFrame({
        "SNPID": [f"iv{i}" for i in range(1, 8)],
        "CHR": range(1, 8), "POS": 1_000_000, "EA": "A", "NEA": "G",
        "EAF": [0.24, 0.32, 0.19, 0.27, 0.40, 0.35, 0.20],
        "BETA": [0.08, -0.11, 0.14, 0.16, -0.19, 0.23, 0.007],
        "SE": [0.012, 0.013, 0.015, 0.014, 0.018, 0.017, 0.012],
        "N": 24_000,
    })
    outcome = exposure.assign(
        BETA=[0.033, -0.023, 0.067, 0.052, -0.044, 0.073, 0.006],
        SE=[0.018, 0.013, 0.016, 0.014, 0.021, 0.018, 0.019],
        N=20_000,
    )
    # The outcome reports iv2 on the opposite effect allele.
    outcome.loc[1, ["EA", "NEA", "BETA", "EAF"]] = ["G", "A", 0.023, 0.68]
    multi = gl.SumstatsMulti(
        [gl.Sumstats(table, fmt="gwaslab", build="19", verbose=False) for table in (exposure, outcome)],
        names=["Exposure", "Outcome"],
        verbose=False,
    )

    out = Path("two_sample_mr")
    out.mkdir(exist_ok=True)
    candidates = out / "candidates.tsv"
    exposure[["SNPID"]].to_csv(candidates, sep="\t", index=False)
    results = multi.run_two_sample_mr(
        instruments=candidates, f_check=10, methods=["mr_ivw", "mr_egger_regression"],
        strobe_mr=True, out=out,
    )
    mr = pd.read_csv(results["mr"])
    print(mr[["method", "nsnp", "b", "se", "pval"]].to_string(
        index=False, formatters={"b": "{:.4f}".format, "se": "{:.4f}".format, "pval": "{:.3g}".format},
    ))
    # --8<-- [end:run]

    # --8<-- [start:scatter_funnel]
    from gwaslab_agent.viz.layers.errorbar import errorbar
    from gwaslab_agent.viz.layers.regression import regression
    from gwaslab_agent.viz.layers.scatter import scatter
    from gwaslab_agent.viz.layout.figure import make_figure
    from gwaslab_agent.viz.layout.save import save_figure
    from gwaslab_agent.viz.themes import resolve_style, style_context

    singlesnp = pd.read_csv(results["singlesnp"])
    individual = singlesnp.loc[~singlesnp["SNP"].str.startswith("All - ")].copy()
    individual["precision"] = 1 / individual["se"]
    points = multi.data.loc[multi.data["SNPID"].isin(individual["SNP"])].copy()
    # Use exposure-increasing alleles on both axes, as in the Egger fit.
    points["BETA_2"] = points["BETA_2"] * np.sign(points["BETA_1"])
    points["BETA_1"] = points["BETA_1"].abs()
    egger_intercept = pd.read_csv(results["pleiotropy"]).loc[0, "egger_intercept"]
    fits = mr.set_index("method")["b"]

    style = resolve_style(overrides={"figure.width": "double", "scatter.size": 5, "save.dpi": 210})
    point_color = "#505A69"
    with style_context(style):
        fig, (ax, funnel) = make_figure(style, ncols=2, aspect=0.54, wspace=0.40)
        errorbar(ax, points, {**style.section("errorbar"), **style.section("scatter"), "color": point_color},
                 x="BETA_1", y="BETA_2", xerr="SE_1", yerr="SE_2")
        scatter(funnel, individual, style.section("scatter"), colors=[point_color], x="b", y="precision")
        for method, label, intercept, color, line in (
            ("Inverse variance weighted", "IVW", 0.0, style["palette"][0], "-"),
            ("MR Egger", "MR-Egger", egger_intercept, style["palette"][1], "--"),
        ):
            regression(ax, {"slope": fits[method], "intercept": intercept},
                       {**style.section("regression"), "color": color, "linestyle": line})
            funnel.axvline(fits[method], color=color, linestyle=line, label=label, linewidth=1)
        ax.set(title="MR scatter", xlabel="Exposure effect (β)", ylabel="Outcome effect (β)")
        funnel.set(title="Funnel plot", xlabel="Single-SNP Wald ratio", ylabel="Precision (1 / SE)")
        funnel.legend(loc="upper right", frameon=False)
    save_figure(fig, "mr_scatter_funnel.png", style)
    # --8<-- [end:scatter_funnel]

    # --8<-- [start:forest]
    loo = pd.read_csv(results["leaveoneout"])
    forest_options = {
        "beta_col": "b", "se_col": "se", "meta": False, "ratio": False,
        "xlabel": "MR effect (95% CI)",
        "style_overrides": {"figure.width": "onehalf", "save.dpi": 210, "forest.decimals": 3},
    }
    # These estimates use normal-based confidence intervals.
    ivw_row = singlesnp.loc[singlesnp["SNP"] == "All - Inverse variance weighted"].assign(
        SNP="IVW (all instruments)",
    )
    single_snp_forest = pd.concat([individual, ivw_row], ignore_index=True)
    gl.plot_forest(single_snp_forest, study_col="SNP", title="Single-SNP and IVW estimates",
                   out="mr_single_snp.png", **forest_options)
    loo["omitted"] = loo["SNP"].replace({"All": "All instruments"})
    gl.plot_forest(loo, study_col="omitted", title="Leave-one-out IVW",
                   out="mr_leave_one_out.png", **forest_options)
    # --8<-- [end:forest]

    collect_figures("mr_scatter_funnel.png", "mr_single_snp.png", "mr_leave_one_out.png")


if __name__ == "__main__":
    main()
