"""Generate the documentation's upstream-vs-GWASLab scatter plots."""

import subprocess
import sys
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MaxNLocator

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "test")]
IMAGES = ROOT / "docs" / "images"
BLUE = "#175e8b"
PALETTE = [BLUE, "#ad4f17", "#00796c", "#734795", "#646b20"]


def scatter(ax, reference, native, metric, upstream, *, groups=None, scale="linear",
            count_points=False, note=None):
    x = np.asarray(reference, dtype=float)
    y = np.asarray(native, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    if not valid.any():
        raise ValueError(f"No finite pairs for {metric}")
    if scale == "log" and (np.any(x[valid] <= 0) or np.any(y[valid] <= 0)):
        raise ValueError(f"Nonpositive value on a log axis for {metric}")
    lower = min(x[valid].min(), y[valid].min())
    upper = max(x[valid].max(), y[valid].max())
    if scale == "log":
        margin = max(np.log10(upper) - np.log10(lower), 0.1) * 0.05
        limits = (lower / 10**margin, upper * 10**margin)
        ax.set(xscale=scale, yscale=scale)
        ax.xaxis.set_major_locator(LogLocator(numticks=6))
        ax.yaxis.set_major_locator(LogLocator(numticks=6))
    elif scale == "symlog":
        limits = (-1e-9, 1.5)
        ax.set_xscale(scale, linthresh=1e-8)
        ax.set_yscale(scale, linthresh=1e-8)
        ticks = [0, 1e-8, 1e-6, 1e-4, 1e-2, 1]
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
    else:
        margin = (upper - lower or abs(upper) or 1) * 0.06
        limits = (lower - margin, upper + margin)
        ax.xaxis.set_major_locator(MaxNLocator(5, integer=count_points))
        ax.yaxis.set_major_locator(MaxNLocator(5, integer=count_points))
    ax.plot(limits, limits, color="#758290", linestyle="--", linewidth=1, zorder=1)
    groups = np.repeat("", len(x)) if groups is None else np.asarray(groups)
    labels = pd.unique(groups[valid])
    for color, group in zip(PALETTE[:len(labels)], labels, strict=True):
        rows = valid & (groups == group)
        if count_points:
            points, counts = np.unique(np.column_stack((x[rows], y[rows])), axis=0, return_counts=True)
            ax.scatter(*points.T, s=10 + 7 * np.log2(counts), c=color, alpha=0.72,
                       linewidths=0, zorder=2)
        else:
            dense = rows.sum() > 5000
            ax.scatter(x[rows], y[rows], c=color, label=group or None,
                       s=6 if dense else 23, alpha=0.18 if dense else 0.76,
                       linewidths=0, zorder=2)
    annotation = [f"n = {valid.sum():,}", f"Max |Δ| = {np.max(np.abs(x[valid] - y[valid])):.3g}"]
    if not valid.all():
        annotation.append(f"Omitted pairs = {(~valid).sum():,}")
    if note:
        annotation.append(note)
    ax.text(0.05, 0.95, "\n".join(annotation), transform=ax.transAxes, va="top",
            color="#304251", fontsize=8.5,
            bbox={"facecolor": "white", "alpha": 0.92, "edgecolor": "none", "pad": 2})
    ax.set(title=metric, xlabel=upstream, ylabel="GWASLab", xlim=limits, ylim=limits, box_aspect=1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e3e9ed", linewidth=0.65)
    ax.set_axisbelow(True)
    if groups[valid][0] != "":
        ax.legend(loc="lower right", fontsize=7.5, frameon=True, edgecolor="none", framealpha=0.95)
    print(f"{metric}: {', '.join(annotation)}")


def figure(title, rows, columns):
    fig, axes = plt.subplots(rows, columns, figsize=(3.85 * columns, 3.75 * rows),
                             layout="constrained", facecolor="white")
    fig.suptitle(title, fontsize=15)
    return fig, axes


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170)
    plt.close(fig)
    print(path)


def paired(reference, native, keys):
    reference = reference.set_index(keys, verify_integrity=True).sort_index()
    native = native.set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(reference.index, native.index, check_names=False)
    return reference, native


def neglog10(p):
    return -np.log10(p.where(p > 0))


def susie():
    from _support.susie_case import R_PIP, R_PIP_NO_N, R, Z, expected

    from gwaslab_agent.algorithm.finemapping.susie import susie_rss

    fig, axes = figure("SuSiE-RSS posterior inclusion probabilities", 1, 2)
    configurations = [(10000, R_PIP, "PIP with n = 10,000"), (None, R_PIP_NO_N, "PIP with n omitted")]
    for ax, (n, reference, title) in zip(axes, configurations, strict=True):
        fit = susie_rss(z=Z, R=R, n=n)
        np.testing.assert_allclose(fit.pip, expected(reference), rtol=0, atol=1e-7)
        # The R 0.14.2 outputs for both settings have singleton sets at R indices 6 and 28.
        assert sorted(cs.tolist() for cs in fit.cs) == [[5], [27]]
        scatter(ax, expected(reference), fit.pip, title, "susieR 0.14.2",
                scale="symlog", note="Credible sets: 2 of 2 match")
    save(fig, IMAGES / "calculations" / "susier-agreement.png")


def coloc():
    from _support.susie_case import R_COLOC_ABF, R_COLOC_SUSIE, SNPS, Z2, R, Z

    from gwaslab_agent.algorithm.finemapping.coloc import coloc_abf, coloc_susie, runsusie

    hypotheses = [f"H{i}" for i in range(5)]
    posterior_cols = [f"PP.{h}.abf" for h in hypotheses]
    abf = coloc_abf(Z * 0.01, np.full(len(Z), 0.01**2), Z2 * 0.012, np.full(len(Z2), 0.012**2),
                    type1="cc", type2="quant", sdY2=1.3)
    rows = coloc_susie(runsusie(Z, R, 10000), runsusie(Z2, R, 7000), SNPS, SNPS)
    keys = ["hit1", "hit2", "idx1", "idx2"]
    reference, native = paired(
        pd.DataFrame(R_COLOC_SUSIE, columns=keys[:2] + posterior_cols + keys[2:]),
        pd.DataFrame(rows), keys)
    x = reference[posterior_cols].to_numpy()
    y = native[posterior_cols].to_numpy()
    np.testing.assert_allclose(abf.pp, R_COLOC_ABF, rtol=1e-9, atol=1e-25)
    np.testing.assert_allclose(y, x, rtol=1e-6, atol=1e-12)
    fig, axes = figure("Colocalization posterior probabilities", 1, 2)
    scatter(axes[0], R_COLOC_ABF, abf.pp, "coloc.abf", "coloc 5.2.3",
            groups=hypotheses, scale="log")
    scatter(axes[1], x.ravel(), y.ravel(), "coloc.susie", "coloc 5.2.3",
            groups=hypotheses * len(x), scale="log")
    save(fig, IMAGES / "calculations" / "coloc-agreement.png")


def two_sample_mr():
    import json

    from _support.two_sample_mr_case import make_multi

    reference = json.loads((ROOT / "test" / "golden" / "two_sample_mr.json").read_text())
    multi = make_multi(reference["input"])
    with TemporaryDirectory() as folder:
        paths = multi.run_two_sample_mr(out=Path(folder), seed=193, verbose=False)
        results = {name: pd.read_csv(paths[name]) for name in ("mr", "singlesnp")}
    r_methods, gw_methods = paired(pd.DataFrame(reference["tables"]["mr"]), results["mr"], "method")
    r_snp, gw_snp = paired(pd.DataFrame(reference["tables"]["singlesnp"]), results["singlesnp"], "SNP")
    instruments = r_snp.index.isin(row["SNP"] for row in reference["input"])
    r_snp, gw_snp = r_snp.loc[instruments], gw_snp.loc[instruments]
    deterministic = ~r_methods.index.isin(["Simple mode", "Weighted median", "Weighted mode"])
    np.testing.assert_allclose(gw_methods.b, r_methods.b, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(gw_snp[["b", "se", "p"]], r_snp[["b", "se", "p"]], rtol=1e-9, atol=1e-12)
    rng_fields = ["se", "pval"]
    np.testing.assert_allclose(gw_methods.loc[deterministic, rng_fields],
                               r_methods.loc[deterministic, rng_fields], rtol=1e-9, atol=1e-12)
    fig, axes = figure("Two-sample Mendelian randomization", 2, 3)
    upstream = f"TwoSampleMR {reference['two_sample_mr']}"
    for ax, x, y, label in zip(
        axes.flat,
        [r_methods.b, r_methods.se[deterministic], neglog10(r_methods.pval[deterministic]),
         r_snp.b, r_snp.se, neglog10(r_snp.p)],
        [gw_methods.b, gw_methods.se[deterministic], neglog10(gw_methods.pval[deterministic]),
         gw_snp.b, gw_snp.se, neglog10(gw_snp.p)],
        ["Method β", "Deterministic method SE", "Deterministic method −log₁₀(P)",
         "Single-SNP β", "Single-SNP SE", "Single-SNP −log₁₀(P)"],
        strict=True,
    ):
        scatter(ax, x, y, label, upstream)
    save(fig, IMAGES / "guides" / "mendelian-randomization" / "twosamplemr-agreement.png")


def smr(folder):
    from _support.smr_case import compare_smr_results

    reference = pd.read_csv(folder / "official.smr", sep="\t")
    native = pd.read_csv(folder / "native.tsv", sep="\t")
    assert len(reference) == 3840, "Use the SMR 1.4.3 batch benchmark results"
    print(compare_smr_results(native, reference))
    reference, native = paired(reference.rename(columns={"probeID": "PROBE_ID"}), native, "PROBE_ID")
    fig, axes = figure("Summary-data Mendelian randomization and HEIDI", 2, 2)
    scatter(axes[0, 0], reference.b_SMR, native.BETA_SMR, "SMR β", "SMR 1.4.3")
    scatter(axes[0, 1], reference.se_SMR, native.SE_SMR, "SMR SE", "SMR 1.4.3")
    scatter(axes[1, 0], neglog10(reference.p_SMR), neglog10(native.P_SMR), "SMR −log₁₀(P)", "SMR 1.4.3")
    scatter(axes[1, 1], neglog10(reference.p_HEIDI), neglog10(native.P_HEIDI), "HEIDI −log₁₀(P)", "SMR 1.4.3")
    save(fig, IMAGES / "guides" / "smr" / "smr-agreement.png")


def cojo(folder):
    from benchmarks.cojo.run import compare

    fig, axes = figure("Conditional and joint association", 2, 3)
    for row, mode, source, prefix, label in zip(
        axes, ("cond", "slct"), ("cma", "jma"), ("C", "J"), ("Conditional", "Stepwise joint"), strict=True
    ):
        ref_path = folder / f"gcta-{mode}-1.{source}.cojo"
        native_path = folder / f"gwaslab-{mode}-1.tsv"
        print(compare(native_path, ref_path, mode))
        reference = pd.read_csv(ref_path, sep=r"\s+", dtype={"SNP": str}, float_precision="round_trip")
        native = pd.read_csv(native_path, sep="\t", dtype={"SNPID": str}, float_precision="round_trip")
        reference, native = paired(reference.rename(columns={"SNP": "SNPID"}), native, "SNPID")
        suffix = "COND" if mode == "cond" else "JOINT"
        upstream = "GCTA 1.95.3"
        scatter(row[0], reference[f"b{prefix}"], native[f"BETA_{suffix}"], f"{label} β", upstream)
        scatter(row[1], reference[f"b{prefix}_se"], native[f"SE_{suffix}"], f"{label} SE", upstream)
        p = reference[f"p{prefix}"]
        scatter(row[2], neglog10(p), neglog10(native[f"P_{suffix}"]), f"{label} −log₁₀(P)", upstream,
                note=f"Missing P = {p.isna().sum():,} · P = 0: {p.eq(0).sum():,}")
    save(fig, IMAGES / "guides" / "cojo" / "gcta-cojo-agreement.png")


def clumping(base, bfile, plink2):
    import gwaslab_agent as gl

    version = subprocess.check_output([plink2, "--version"], text=True).strip()
    print(version)
    raw = pd.read_csv(base, sep="\t", float_precision="round_trip")
    raw = raw.rename(columns={"SNP": "SNPID", "BP": "POS", "A1": "EA", "A2": "NEA"})
    study = gl.Sumstats(raw, fmt="gwaslab", build="19", verbose=False)
    study.fill_data(cols=["BETA"], verbose=False)
    options = {"bfile": str(bfile), "clump_p1": 1, "clump_p2": 0.01, "clump_r2": 0.1,
                   "clump_kb": 250, "threads": 4, "memory": 2000, "plink2": plink2, "verbose": False}
    study.clump(backend="plink2", **options)
    reference = study.clumps["clumps_raw"]
    study.clump(backend="native", **options)
    native = study.clumps["clumps_raw"]
    reference, native = paired(reference, native, ["CHR", "POS", "SNPID"])
    pd.testing.assert_frame_equal(native, reference, check_dtype=False, rtol=5e-6, atol=0)
    print(f"Lead variants and SP2 lists match for all {len(reference):,} clumps")
    fig, axes = figure("LD clump member counts", 2, 3)
    for ax, field in zip(axes.flat, ["TOTAL", "NONSIG", "S0.05", "S0.01", "S0.001", "S0.0001"], strict=True):
        scatter(ax, reference[field], native[field], field, "PLINK 2", count_points=True)
    save(fig, IMAGES / "guides" / "clumping" / "plink2-agreement.png")


def ldsc(folder):
    from ldsc_agreement import compare

    reference, native = compare(folder)
    fig, axes = figure("LD Score regression estimates and standard errors", 2, 3)
    for ax, field, label in zip(
        axes.flat, ["h2", "intercept", "rg", "h2_se", "intercept_se", "rg_se"],
        ["Observed-scale h²", "LDSC intercept", "Genetic correlation", "h² SE", "Intercept SE", "Genetic correlation SE"],
        strict=True,
    ):
        estimated = reference[field].notna()
        scatter(ax, reference.loc[estimated, field], native.loc[estimated, field], label, "LDSC 1.0.1")
    save(fig, IMAGES / "calculations" / "ldsc-v101-agreement.png")


def main():
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="method", required=True)
    for name, run in [("susie", susie), ("coloc", coloc), ("two-sample-mr", two_sample_mr)]:
        commands.add_parser(name).set_defaults(run=lambda args, run=run: run())
    for name, run in [("smr", smr), ("cojo", cojo), ("ldsc", ldsc)]:
        command = commands.add_parser(name)
        command.add_argument("--results-dir", type=Path, required=name != "ldsc")
        command.set_defaults(run=lambda args, run=run: run(args.results_dir))
    command = commands.add_parser("clumping")
    command.add_argument("--base", type=Path, required=True, help="QC'd height tutorial base TSV")
    command.add_argument("--bfile", type=Path, required=True, help="QC'd tutorial target BED prefix")
    command.add_argument("--plink2", default="plink2")
    command.set_defaults(run=lambda args: clumping(args.base, args.bfile, args.plink2))
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
