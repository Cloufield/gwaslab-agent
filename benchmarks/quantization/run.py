#!/usr/bin/env python3
"""Run the BBJ pilot and write tables and a compression-versus-impact plot."""

import argparse
import hashlib
import importlib.metadata
import json
import platform
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import pyarrow as pa

ROOT = Path(__file__).resolve().parents[2]


def file_digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def options():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, required=True, help="Directory for pilot results"
    )
    parser.add_argument(
        "--gwaspress-root",
        type=Path,
        default=ROOT.parent / "sumstats_compression",
        help="Checkout containing src/python/gwaspress/quantize.py",
    )
    parser.add_argument("--seed", type=int, default=20261123)
    parser.add_argument(
        "--replicates",
        type=int,
        default=100,
        help="Simulations per LD and signal scenario",
    )
    parser.add_argument("--plink", default="plink", help="PLINK 1.9 binary")
    parser.add_argument("--plink2", default="plink2", help="PLINK 2 binary")
    args = parser.parse_args()
    if args.replicates < 1 or args.seed < 0:
        parser.error("--replicates must be positive and --seed must be nonnegative")
    for attr in ("plink", "plink2"):
        executable = shutil.which(getattr(args, attr))
        if executable is None:
            parser.error(
                f"Could not find {getattr(args, attr)}. Pass --{attr} with the executable path."
            )
        setattr(args, attr, str(Path(executable).resolve()))
    return args


def round_trip(frame, name, group, scratch, log):
    from codecs_pilot import BASELINE, decode, encode
    from inputs import valid_statistics

    from gwaslab_agent.io import read_sumstats, write_sumstats

    encoded = encode(frame, group)
    metadata = {
        "gwaslab": {
            "study_name": name,
            "genome_build": "19",
            "species": "homo sapiens",
        },
        "pilot_group": group,
    }
    path = write_sumstats(
        scratch / "payload.gsf", encoded, format="gsf", metadata=metadata, log=log
    )
    stored = read_sumstats(path, format="gsf", log=log)
    if stored.metadata != metadata:
        raise ValueError(f"GSF metadata did not round-trip for {name}/{group}")
    pd.testing.assert_frame_equal(
        stored.data,
        encoded,
        check_dtype=False,
        check_categorical=False,
        check_exact=True,
    )
    decoded = decode(stored.data, group).loc[:, frame.columns]
    if group == BASELINE:
        pd.testing.assert_frame_equal(
            decoded, frame, check_dtype=False, check_categorical=False, check_exact=True
        )
        for column in ("BETA", "SE", "P"):
            if decoded[column].dtype != np.float64:
                raise ValueError(
                    f"Lossless baseline changed the dtype of {name}/{column}"
                )
    valid = valid_statistics(decoded)
    beta = decoded["BETA"].to_numpy(dtype=float)
    se = decoded["SE"].to_numpy(dtype=float)
    n = len(frame)
    audit = {
        "dataset": name,
        "group": group,
        "rows": n,
        "bytes": path.stat().st_size,
        "bits_per_variant": 8 * path.stat().st_size / n,
        "new_zero_beta": int(
            np.count_nonzero((frame["BETA"].to_numpy() != 0) & (beta == 0))
        ),
        "zero_se": int(np.count_nonzero(se == 0)),
        "invalid_se": int(np.count_nonzero(~np.isfinite(se) | (se <= 0))),
        "invalid_statistics": int(np.count_nonzero(~valid)),
        "p_threshold_changes": int(
            np.count_nonzero((frame["P"] < 5e-8) != (decoded["P"] < 5e-8))
        ),
    }
    if group in ("gwaspress_wald", "wald_only"):
        from scipy.special import erfcinv

        p = decoded["P"].to_numpy(dtype=float)
        comparable = valid & (p > 0) & (p < 1)
        delta = np.abs(
            np.abs(beta[comparable] / se[comparable])
            - np.sqrt(2) * erfcinv(p[comparable])
        )
        audit.update(
            wald_inverse_compared=int(comparable.sum()),
            wald_inverse_abs_z_error_gt_0_01=int((delta > 0.01).sum()),
            wald_inverse_max_abs_z_error=float(delta.max()) if len(delta) else np.nan,
        )
    return decoded, audit


def simulation_summary(simulation: pd.DataFrame) -> pd.DataFrame:
    selected = simulation.loc[simulation["comparison"] == "full_input"].copy()
    selected["failed"] = selected["status"] == "failed"
    selected["nonconverged"] = selected["status"] == "nonconverged"
    summary = (
        selected.groupby(["rho", "signals", "method", "group"], sort=False)
        .agg(
            replicates=("replicate", "size"),
            causal_total=("causal_total", "sum"),
            causal_covered=("causal_covered", "sum"),
            dropped=("dropped", "sum"),
            failed=("failed", "sum"),
            nonconverged=("nonconverged", "sum"),
            top_changed=("top_changed", "sum"),
            max_abs_pip_change=("pip_abs_max", "max"),
            mean_cs_jaccard=("cs_jaccard", "mean"),
        )
        .reset_index()
    )
    summary["causal_coverage"] = summary["causal_covered"] / summary["causal_total"]
    baseline = summary.loc[
        summary["group"] == "gsf", ["rho", "signals", "method", "causal_coverage"]
    ]
    summary = summary.merge(
        baseline.rename(columns={"causal_coverage": "baseline_coverage"}),
        on=["rho", "signals", "method"],
        validate="many_to_one",
    )
    summary["coverage_shift"] = (
        summary["causal_coverage"] - summary["baseline_coverage"]
    )
    return summary


def plot_impact(size, ldsc, fine, simulation, out):
    import matplotlib

    matplotlib.use("Agg")
    from codecs_pilot import GROUPS
    from matplotlib import pyplot as plt

    ldsc = ldsc.loc[(ldsc["comparison"] == "full_input") & (ldsc["status"] == "ok")]
    fine = fine.loc[(fine["comparison"] == "full_input") & (fine["status"] == "ok")]
    totals = size.loc[size["dataset"] != "pax4"].groupby("group")["bytes"].sum()
    savings = (1 - totals / totals["gsf"]) * 100
    panels = [
        (
            ldsc.groupby("group")["abs_delta_in_baseline_se"].max(),
            "LDSC",
            "Largest shift / baseline SE",
            1e-5,
        ),
        (
            fine.groupby("group")["pip_abs_max"].max(),
            "PAX4 fine-mapping",
            "Largest absolute PIP shift",
            1e-6,
        ),
        (
            simulation["coverage_shift"].abs().groupby(simulation["group"]).max() * 100,
            "Simulated fine-mapping",
            "Largest causal coverage shift (pp)",
            0.5,
        ),
    ]
    labels = [
        "Lossless GSF",
        "Float32 BETA/SE",
        "Z step 0.001",
        "Z step 0.01",
        "Z step 0.1",
        "GWASPress, stored SE",
        "GWASPress, reconstructed SE",
        "Wald reconstruction only",
    ]
    colors = [
        "#262f39",
        "#5b6472",
        "#007e87",
        "#007e87",
        "#007e87",
        "#b04e26",
        "#b04e26",
        "#7962a8",
    ]
    markers = ["X", "o", "^", "s", "D", "^", "o", "v"]
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 4.5), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.27, top=0.80, wspace=0.43)
    for ax, (metric, title, ylabel, symlog_threshold) in zip(axes, panels, strict=True):
        for group, label, color, marker in zip(
            GROUPS, labels, colors, markers, strict=True
        ):
            if group in metric.index and pd.notna(metric[group]):
                ax.scatter(
                    savings[group],
                    metric[group],
                    color=color,
                    marker=marker,
                    s=47,
                    edgecolor="white",
                    linewidth=0.55,
                    label=label,
                    zorder=4,
                )
        if title != "Simulated fine-mapping":
            ax.set_yscale("symlog", linthresh=symlog_threshold)
        ax.axvline(0, color="#aeb5bc", linewidth=0.8)
        ax.set_ylim(
            bottom=-0.18 * symlog_threshold
            if title != "Simulated fine-mapping"
            else -0.16
        )
        ax.axhline(0, color="#aeb5bc", linewidth=0.8)
        ax.set_title(title, loc="left", fontsize=10, weight="bold")
        ax.set_ylabel(ylabel, fontsize=9)
        ax.set_xlabel("BBJ Parquet space saved (%)", fontsize=9)
        ax.grid(axis="y", color="#e2e6e9", linewidth=0.65)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
    fig.suptitle(
        "GWAS summary statistic quantization",
        x=0.08,
        y=0.95,
        ha="left",
        fontsize=15,
        weight="bold",
    )
    handles, names = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        names,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.02),
        ncol=4,
        frameon=False,
        fontsize=8,
    )
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def run(args, scratch: Path, log):
    from analysis import (
        METHODS,
        SUSIE_L,
        SUSIE_MAX_ITER,
        compare_ldsc,
        fine_fit,
        fine_metrics,
        fine_on_shared,
        regress_h2,
        regress_rg,
        simulate,
    )
    from codecs_pilot import BASELINE, GROUPS
    from inputs import (
        load_quantitative,
        load_t2d,
        prepare_ldsc,
        prepare_pax4,
        source_paths,
        valid_statistics,
    )

    paths = source_paths(ROOT)
    if missing := [str(path) for path in paths.values() if not path.is_file()]:
        raise FileNotFoundError(f"Missing pilot input files: {', '.join(missing)}")
    print("Preparing BBJ T2D, BMI and height", flush=True)
    t2d, locus = load_t2d(paths["t2d"], log)
    frozen, signs, m = prepare_ldsc(
        {
            "t2d": t2d,
            "bmi": load_quantitative(paths["bmi"], 163_835, log),
            "height": load_quantitative(paths["height"], 165_056, log),
        },
        ROOT / "test/ref/eas_ldscores",
        log,
    )
    print("Preparing PAX4 LD and variant order", flush=True)
    frozen["pax4"], ld, plink_log, dropped_ld = prepare_pax4(
        locus,
        paths["pax4_vcf"],
        scratch,
        args.plink,
        args.plink2,
        log,
    )
    log.write(plink_log)
    ids = frozen["pax4"]["SNPID"].to_numpy()
    n_locus = int(frozen["pax4"]["N"].mean())

    def h2(frame):
        return regress_h2(frame, m)

    def rg(bmi, height):
        return regress_rg(bmi, height, signs.loc[bmi.index], m)

    def paired(frames):
        return [
            frames[name].set_index("rsID").loc[signs.index]
            for name in ("bmi", "height")
        ]

    baseline_pair = paired(frozen)
    baseline_ldsc = {name: h2(frozen[name]) for name in ("t2d", "bmi", "height")}
    baseline_ldsc["bmi_height"] = rg(*baseline_pair)
    baseline_pax4 = {
        method: fine_fit(method, frozen["pax4"], ld, n_locus, log) for method in METHODS
    }

    size_rows, ldsc_rows, fine_rows, pips, sets = [], [], [], [], []
    for group in GROUPS:
        print(f"Running real-data analyses for {group}", flush=True)
        decoded = {}
        for name, frame in frozen.items():
            columns = frame.columns.drop(["LD", "LD_WEIGHT"], errors="ignore")
            decoded[name], audit = round_trip(frame[columns], name, group, scratch, log)
            size_rows.append(audit)
            if name != "pax4":
                decoded[name] = decoded[name].join(frame[["LD", "LD_WEIGHT"]])
                ldsc_rows.extend(
                    compare_ldsc(
                        name, group, h2, [frame], [decoded[name]], baseline_ldsc[name]
                    )
                )
        ldsc_rows.extend(
            compare_ldsc(
                "bmi_height",
                group,
                rg,
                baseline_pair,
                paired(decoded),
                baseline_ldsc["bmi_height"],
            )
        )
        valid = valid_statistics(decoded["pax4"])
        for method in METHODS:
            baseline = baseline_pax4[method]
            candidate = (
                baseline
                if group == BASELINE
                else fine_fit(method, decoded["pax4"], ld, n_locus, log)
            )
            comparisons = {"full_input": baseline}
            if not valid.all():
                comparisons["common_variants"] = fine_on_shared(
                    method, frozen["pax4"], ld, n_locus, valid, log
                )
            for name, reference in comparisons.items():
                fine_rows.append(
                    dict(
                        method=method,
                        group=group,
                        comparison=name,
                        n=int(valid.sum()),
                        dropped=int((~valid).sum()),
                        **fine_metrics(reference, candidate, ids),
                    )
                )
                pips.append(
                    pd.DataFrame(
                        {
                            "method": method,
                            "group": group,
                            "comparison": name,
                            "snpid": ids,
                            "baseline_pip": reference.pip,
                            "pip": candidate.pip,
                        }
                    )
                )
                sets.append(
                    {
                        "method": method,
                        "group": group,
                        "comparison": name,
                        "baseline": [ids[sorted(cs)].tolist() for cs in reference.sets],
                        "candidate": [
                            ids[sorted(cs)].tolist() for cs in candidate.sets
                        ],
                    }
                )

    print(
        f"Running simulations ({args.replicates} replicates per scenario)", flush=True
    )
    simulations = simulate(args.seed, args.replicates, log)
    size, ldsc, fine = map(pd.DataFrame, (size_rows, ldsc_rows, fine_rows))
    summary = simulation_summary(simulations)
    for name, table in (
        ("compression", size),
        ("ldsc", ldsc),
        ("pax4", fine),
        ("simulation_summary", summary),
    ):
        table.to_csv(args.out / f"{name}.tsv", sep="\t", index=False)
    gzip = {"method": "gzip", "mtime": 0}
    simulations.to_csv(
        args.out / "simulation_replicates.tsv.gz",
        sep="\t",
        index=False,
        compression=gzip,
    )
    pd.concat(pips).to_csv(
        args.out / "pax4_pips.tsv.gz", sep="\t", index=False, compression=gzip
    )
    (args.out / "pax4_credible_sets.json").write_text(
        json.dumps(sets, indent=2) + "\n", encoding="utf-8"
    )
    plot_impact(size, ldsc, fine, summary, args.out / "compression_impact.png")
    ld_files = sorted((ROOT / "test/ref/eas_ldscores").glob("*.l2.*"))
    manifest = {
        "seed": args.seed,
        "replicates_per_scenario": args.replicates,
        "groups": GROUPS,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "versions": {
            p: importlib.metadata.version(p)
            for p in ("numpy", "pandas", "pyarrow", "scipy", "matplotlib")
        },
        "inputs_sha256": {
            str(path.relative_to(ROOT)): file_digest(path)
            for path in [*paths.values(), *ld_files]
        },
        "gwaspress_quantize_sha256": file_digest(
            args.gwaspress_root / "src/python/gwaspress/quantize.py"
        ),
        "real_input_rows": {name: len(data) for name, data in frozen.items()}
        | {"bmi_height": len(signs)},
        "pax4_susie_n": n_locus,
        "susie_max_effects": SUSIE_L,
        "susie_max_iterations": SUSIE_MAX_ITER,
        "plink_versions": {
            name: subprocess.check_output(
                [getattr(args, name), "--version"], text=True
            ).strip()
            for name in ("plink", "plink2")
        },
        "ldsc_m": m.tolist(),
        "pyarrow_zstd": pa.Codec.is_available("zstd"),
        "pax4_variants_excluded_for_undefined_ld": dropped_ld,
        "size_scope": "HapMap3/EAS-matched BBJ input tables through the same GSF Zstd writer",
    }
    (args.out / "run.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    if (ldsc.loc[ldsc["group"] == BASELINE, "status"] != "ok").any() or any(
        result.status != "ok" for result in baseline_pax4.values()
    ):
        raise RuntimeError(
            "A real-data baseline fit failed. See the result tables and run.log."
        )


def main():
    args = options()
    args.out = args.out.resolve()
    args.gwaspress_root = args.gwaspress_root.resolve()
    gwaspress_src = args.gwaspress_root / "src/python"
    if not (gwaspress_src / "gwaspress/quantize.py").is_file():
        raise FileNotFoundError(
            "Pass --gwaspress-root with a sumstats_compression checkout"
        )
    sys.path[:0] = [str(ROOT / "src"), str(gwaspress_src)]
    from gwaslab_agent.common.log import Log

    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "run.log").open("w", encoding="utf-8") as stream:
        log = Log(verbose=True, sink=stream)
        with TemporaryDirectory(prefix=".scratch-", dir=args.out) as scratch:
            run(args, Path(scratch), log)


if __name__ == "__main__":
    main()
