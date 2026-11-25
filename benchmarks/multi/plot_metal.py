"""Plot aligned GWASLab and METAL fixed-effect output from the same cohorts."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def compare(gwaslab_path: Path, metal_path: Path):
    gw = pd.read_csv(gwaslab_path, sep="\t", float_precision="round_trip").set_index("SNPID").sort_index()
    mt = pd.read_csv(metal_path, sep="\t", float_precision="round_trip").set_index("MarkerName").sort_index()
    pd.testing.assert_index_equal(gw.index, mt.index, check_names=False)
    a1, a2 = mt["Allele1"].str.upper(), mt["Allele2"].str.upper()
    ea, nea = gw["EA"].str.upper(), gw["NEA"].str.upper()
    complement = str.maketrans("ACGT", "TGCA")
    rc_ea = ea.str[::-1].str.translate(complement)
    rc_nea = nea.str[::-1].str.translate(complement)
    same = ((ea == a1) & (nea == a2)) | ((rc_ea == a1) & (rc_nea == a2))
    swapped = ((ea == a2) & (nea == a1)) | ((rc_ea == a2) & (rc_nea == a1))
    if not (same ^ swapped).all():
        raise ValueError("Every marker must have an unambiguous allele orientation.")
    np.testing.assert_array_equal(gw["N"], mt["TotalN"])
    np.testing.assert_array_equal(gw["DOF"], mt["HetDf"])
    flip_sign = str.maketrans("+-", "-+")
    direction = np.where(same, mt["Direction"], mt["Direction"].str.translate(flip_sign))
    np.testing.assert_array_equal(gw["DIRECTION"], direction)

    with np.errstate(divide="ignore", invalid="ignore"):
        panels = (
            ("Fixed-effect beta", np.where(same, mt["Effect"], -mt["Effect"]), gw["BETA"]),
            ("Standard error", mt["StdErr"], gw["SE"]),
            ("Association −log₁₀(P)", -np.log10(mt["P-value"]), -np.log10(gw["P"])),
            ("Cochran’s Q", mt["HetChiSq"], gw["Q_HET"]),
            ("Heterogeneity I² (%)", mt["HetISq"], gw["I2_HET"] * 100),
            ("Effect allele frequency", np.where(same, mt["Freq1"], 1 - mt["Freq1"]), gw["EAF"]),
        )
    return panels, {
        "variants": len(gw),
        "single_cohort": int((gw["DOF"] == 0).sum()),
        "max_association_p_difference": float((gw["P"] - mt["P-value"]).abs().max()),
    }


def plot(panels, output: Path, sample_size: int):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    fig = Figure(figsize=(8.4, 10.0), layout="constrained", facecolor="white")
    FigureCanvasAgg(fig)
    axes = fig.subplots(3, 2)
    fig.supxlabel("METAL", color="#1b2933", fontsize=12)
    fig.supylabel("GWASLab v5", color="#1b2933", fontsize=12)
    rng = np.random.default_rng(20261125)
    maxima = {}
    for ax, (title, ref, observed) in zip(axes.flat, panels, strict=True):
        x, y = np.asarray(ref), np.asarray(observed)
        valid = np.flatnonzero(np.isfinite(x) & np.isfinite(y))
        if not len(valid):
            raise ValueError(f"No comparable values for {title}.")
        sample = rng.choice(valid, size=min(sample_size, len(valid)), replace=False)
        low = min(x[valid].min(), y[valid].min())
        high = max(x[valid].max(), y[valid].max())
        margin = 0.045 * (high - low) or 0.01
        limits = (low - margin, high + margin)
        color = "#a5482b" if title == "Effect allele frequency" else "#176c84"
        ax.set(
            xlim=limits, ylim=limits, aspect="equal", facecolor="#f8fafb",
        )
        ax.set_title(title, loc="left", color="#1b2933", fontsize=11, fontweight="semibold", pad=8)
        ax.set_axisbelow(True)
        ax.grid(color="#dce5e9", linewidth=0.7)
        ax.plot(limits, limits, color="#536771", linestyle=(0, (3, 3)), linewidth=1)
        ax.scatter(x[sample], y[sample], s=7, color=color, alpha=0.28, linewidths=0)
        for spine in ax.spines.values():
            spine.set_color("#afc0c8")
        ax.tick_params(axis="both", colors="#405560", labelsize=8, length=3)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        max_delta = float(np.max(np.abs(x[valid] - y[valid])))
        maxima[title] = max_delta
        ax.text(
            0.04, 0.95, f"Max |difference|  {max_delta:.3g}",
            transform=ax.transAxes, va="top", color=color, fontsize=8,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 2.5},
        )
    fig.savefig(output, dpi=150, facecolor=fig.get_facecolor())
    return maxima


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gwaslab", type=Path, required=True)
    parser.add_argument("--metal", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sample-size", type=int, default=12_000)
    args = parser.parse_args()
    if args.sample_size < 1:
        parser.error("--sample-size must be positive")
    panels, counts = compare(args.gwaslab, args.metal)
    maxima = plot(panels, args.output, args.sample_size)
    print(json.dumps({**counts, "maximum_absolute_difference": maxima}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
