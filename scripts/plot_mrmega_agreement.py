"""Regenerate the MR-MEGA agreement figure from the saved v0.2 reference output."""

from pathlib import Path
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import chi2

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from gwaslab_agent.common.log import Log
from gwaslab_agent.extension.mrmega.mrmega import meta_regress_mrmega_python

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "test"))
from _support.mrmega_case import FLAGS, GOLDEN, aligned_data


def comparison() -> pd.DataFrame:
    reference = pd.read_csv(GOLDEN, sep="\t").set_index(["variants", "gc", "gco", "SNPID"])
    pairs = []
    for size in (17, 18):
        for gc, gco in FLAGS:
            actual = meta_regress_mrmega_python(aligned_data(size), use_genomic_control=gc,
                                                use_gco=gco, log=Log(False)).set_index("SNPID")
            official = reference.loc[(size, gc, gco)]
            pairs.append(official.join(actual, how="inner", lsuffix="_official", rsuffix="_gwaslab"))
    return pd.concat(pairs)


def identity(ax, points, lower=None):
    minimum = np.min(points) if lower is None else lower
    maximum = np.max(points)
    margin = (maximum - minimum) * 0.05
    lo = minimum - margin if lower is None else minimum
    hi = maximum + margin
    ax.plot([lo, hi], [lo, hi], color="#758290", linestyle="--", linewidth=1, zorder=1)
    ax.set(xlim=(lo, hi), ylim=(lo, hi), box_aspect=1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e3e9ed", linewidth=0.65)
    ax.set_axisbelow(True)


def draw(path: Path):
    pairs = comparison()
    color = "#175e8b"
    fig, axes = plt.subplots(2, 2, figsize=(9, 8.5), layout="constrained", facecolor="white")
    for ax, (field, name) in zip(axes.flat, [("beta_0", "Intercept BETA"), ("se_0", "Intercept SE"),
                                         ("chisq_association", "Association χ²")]):
        columns = pairs[[f"{field}_official", f"{field}_gwaslab"]].dropna().to_numpy()
        x, y = columns.T
        identity(ax, columns, lower=0 if field != "beta_0" else None)
        ax.scatter(x, y, c=color, s=15, alpha=0.68, linewidths=0, zorder=2)
        ax.set(title=name, xlabel="MR-MEGA v0.2", ylabel="GWASLab")
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.text(.05, .95, f"n = {len(x)}\nMax |Δ| = {np.max(np.abs(x-y)):.2g}",
                transform=ax.transAxes, va="top", color="#304251", fontsize=9)

    ax = axes[1, 1]
    p_official = pairs["P-value_association_official"]
    p_native = pairs["P-value_association_gwaslab"]
    reported = np.isfinite(p_official) & p_official.gt(0)
    x = p_official.where(reported, chi2.sf(pairs["chisq_association_official"],
                                           pairs["ndf_association_official"]))
    positive = p_native.gt(0) & x.gt(0)
    x, y = -np.log10(x[positive]), -np.log10(p_native[positive])
    identity(ax, np.r_[x, y], lower=0)
    reported = reported[positive].to_numpy()
    ax.scatter(x[reported], y[reported], c=color, s=19, alpha=0.7, linewidths=0, zorder=2,
               label=f"v0.2 reported P ({reported.sum()})")
    ax.scatter(x[~reported], y[~reported], c="#ad4f17", marker="^", s=22, alpha=0.78,
               linewidths=0, zorder=2, label=f"From v0.2 χ² and df ({(~reported).sum()})")
    ax.set(title="Association −log₁₀(P)", xlabel="MR-MEGA v0.2 reference", ylabel="GWASLab",
           xscale="symlog", yscale="symlog")
    ticks = [0, 1, 3, 10, 30, 60]
    ax.set_xticks(ticks, labels=[str(t) for t in ticks])
    ax.set_yticks(ticks, labels=[str(t) for t in ticks])
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    fig.suptitle("GWASLab and official MR-MEGA v0.2", fontsize=15)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw(ROOT / "docs" / "images" / "calculations" / "mrmega-v02-agreement.png")
