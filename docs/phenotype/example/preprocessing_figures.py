"""Regenerate the single-trait and MRI batch-preparation figures for the docs."""

from pathlib import Path

import numpy as np
import pandas as pd

import gwaslab_agent as gl
from gwaslab_agent.viz.layers.distribution import boxplot, histogram, series_style
from gwaslab_agent.viz.layers.legend import draw_key
from gwaslab_agent.viz.layers.regression import reference_lines
from gwaslab_agent.viz.layout.figure import make_figure
from gwaslab_agent.viz.layout.save import save_figure
from gwaslab_agent.viz.prepare.distribution import box_summaries, histogram_counts
from gwaslab_agent.viz.themes import resolve_style, style_context


EXAMPLE = Path(__file__).resolve().parent
REGIONS = ["left_hippocampus", "right_hippocampus"]


def blood_pressure_figure(style="gwaslab"):
    study = gl.PhenotypeStudy.from_config(EXAMPLE / "longitudinal" / "study.yaml")
    baseline = study.to_phenotype(rule="baseline", baseline="V0", fields=["SBP"])
    normalized = baseline.transform("SBP", method="zscore", out="SBP_z")
    paired = normalized.data[["SBP", "SBP_z"]].dropna()
    fit = normalized.history[-1]
    raw_edges = np.histogram_bin_edges(paired.SBP, bins=15)
    z_edges = (raw_edges - fit["mean"]) / fit["sd"]
    with style_context(style) as st:
        fig, axes = make_figure(st, ncols=2, aspect=0.46)
        axes[1].sharey(axes[0])
        for ax, field, edges, title, unit in zip(
            axes, paired, [raw_edges, z_edges], ["Before", "After Z-score"],
            ["Systolic pressure (mmHg)", "Systolic pressure (SD)"]
        ):
            histogram(ax, histogram_counts(paired[field], edges), series_style(st), filled=True)
            ax.set(title=title, xlabel=unit)
        axes[0].set_ylabel("People")
        axes[1].tick_params(labelleft=False)
        fig.set_layout_engine("constrained")
    return fig


def simulated_mri():
    rng = np.random.default_rng(42)
    batches = np.repeat(["A", "B", "C"], 40)
    offsets = np.repeat([0, 450, -300], 40)
    frame = pd.DataFrame({
        "IID": [f"MRI{i:03d}" for i in range(len(batches))],
        "scan_batch": batches,
        "left_hippocampus": 3700 + offsets + rng.normal(0, 210, len(batches)),
        "right_hippocampus": 3900 + 0.7 * offsets + rng.normal(0, 240, len(batches)),
    })
    frame.loc[::13, "left_hippocampus"] = np.nan
    frame.loc[::17, "right_hippocampus"] = np.nan
    return gl.Phenotype(frame, traits=dict.fromkeys(REGIONS, "quantitative"),
                        covariates={"scan_batch": "categorical"})


# --8<-- [start:mri_boxes]
def mri_figure(style="gwaslab"):
    cohort = simulated_mri()
    centered = cohort.median_center(REGIONS, group="scan_batch")
    batches = centered.data.groupby("scan_batch", sort=True)
    with style_context(style) as st:
        group_width = st["distribution.group_width"] / batches.ngroups
        fig, axes = make_figure(st, ncols=2, aspect=0.52)
        for ax, suffix, title in zip(axes, ["", "_centered"], ["Before", "After median centering"]):
            fields = [name + suffix for name in REGIONS]
            for i, (batch, rows) in enumerate(batches):
                positions = np.arange(len(fields)) + (i - (batches.ngroups - 1) / 2) * group_width
                boxplot(ax, box_summaries(rows, fields), series_style(st, i), positions=positions,
                        width=st["distribution.box_fraction"] * group_width, label=str(batch))
            ax.set_xticks([0, 1], ["Left", "Right"])
            ax.set(xlim=(-0.5, 1.5), xlabel="Hippocampus", title=title)
        axes[0].set_ylabel("Volume (mm³)")
        axes[1].set_ylabel("Deviation (mm³)")
        reference_lines(axes[1], None, st.section("thresholds"), y=[0])
        handles, labels = axes[0].get_legend_handles_labels()
        draw_key(axes[0], handles, labels, name="batch", title="Scan batch", span="figure", style=st)
        fig.set_layout_engine("constrained")
    return fig
# --8<-- [end:mri_boxes]


if __name__ == "__main__":
    style = resolve_style("gwaslab", {"figure.width": "onehalf"})
    for name, plot in [("sbp_normalization", blood_pressure_figure), ("mri_batch_centering", mri_figure)]:
        save_figure(plot(style), EXAMPLE / f"{name}.png", style)
