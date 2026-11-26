"""Render the four individual-score plots on one deterministic simulated cohort."""

from _common import to_fig_dir


def main():
    to_fig_dir()
    # --8<-- [start:cohort]
    import gwaslab_agent as gl
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(308)
    n = 600
    score = rng.normal(size=n)
    age = rng.normal(50, 9, size=n)
    logit = -1 + .65 * score + .04 * (age - 50)
    case = rng.binomial(1, 1 / (1 + np.exp(-logit)))
    cohort = pd.DataFrame({
        "IID": np.arange(n), "PRS": score, "age": age,
        "Alternative": .6 * score + rng.normal(size=n),
        "Outcome": np.where(case, "Case", "Control"),
    })
    result = gl.evaluate_prs(
        cohort, scores=["PRS", "Alternative"], covars=["age"],
        traits={"Outcome": "binary"}, cases={"Outcome": "Case"},
        groups=5, reference_group=1,
    )
    # --8<-- [end:cohort]
    # --8<-- [start:distribution]
    gl.plot_prs_distribution(
        cohort, score="PRS", group="Outcome", bins=16,
        out="prs_distribution.png",
    )
    # --8<-- [end:distribution]
    # --8<-- [start:roc]
    gl.plot_prs_roc(result.roc, out="prs_roc.png")
    # --8<-- [end:roc]
    # --8<-- [start:quantiles]
    gl.plot_prs_quantiles(
        result.quantiles, out="prs_quantiles.png",
    )
    # --8<-- [end:quantiles]
    # --8<-- [start:comparison]
    gl.plot_prs_comparison(result.metrics, out="prs_comparison.png")
    # --8<-- [end:comparison]


if __name__ == "__main__":
    main()
