"""Reproduce GWASLab/GCTA COJO comparisons on deterministic synthetic inputs."""

from __future__ import annotations

import argparse
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import erfc

SCALES = {"smoke": (2_000, 400), "medium": (100_000, 10_000), "large": (300_000, 75_000)}
ROOT = Path(__file__).resolve().parents[2]
SEED = 714


def generate(directory, variants, samples):
    """Write packed BED in batches, with correlated SNPs and planted independent signals."""
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / "reference"
    config = directory / "input.json"
    dimensions = {"variants": variants, "samples": samples, "seed": SEED}
    if config.exists() and all(json.loads(config.read_text()).get(k) == v for k, v in dimensions.items()):
        return prefix
    start = time.perf_counter()
    rng = np.random.default_rng(SEED)
    n_chromosomes = 20
    signals = {chr_idx: 0.10 + chr_idx / 1000 for chr_idx in range(0, n_chromosomes, 5)}
    packed_width = (samples + 3) // 4
    # Two independent Bernoulli(.5) alleles per call, mapped to PLINK's 2-bit code.
    packed = np.arange(256, dtype=np.uint16)
    encoder = np.zeros(256, dtype=np.uint8)
    for shift in range(0, 8, 2):
        code = np.array([3, 2, 2, 0], dtype=np.uint8)
        encoder |= code[(packed >> shift) & 3] << shift
    (directory / "condition.txt").write_text("".join(f"rs{c * (variants // n_chromosomes) + 8}\n"
                                                     for c in range(n_chromosomes)))
    with prefix.with_suffix(".fam").open("w") as stream:
        stream.writelines(f"0 s{i} 0 0 0 -9\n" for i in range(samples))
    with (prefix.with_suffix(".bed").open("wb") as bed, prefix.with_suffix(".bim").open("w") as bim,
          (directory / "gwas.ma").open("w") as gwas):
        bed.write(b"\x6c\x1b\x01")
        gwas.write("SNP A1 A2 freq b se p N\n")
        n_per_chr = variants // n_chromosomes
        for chrom in range(n_chromosomes):
            chrom_start = chrom * n_per_chr
            for offset in range(0, n_per_chr, 256):
                count = min(256, n_per_chr - offset)
                block = encoder[rng.integers(0, 256, (count, packed_width), dtype=np.uint8)]
                if offset == 0:
                    copied = rng.random(packed_width) < 0.65
                    block[9, copied] = block[8, copied]
                    block[10] = block[8]
                bed.write(block)
                beta = rng.normal(0, 0.0014, count)
                if chrom in signals and offset == 0:
                    beta[8] = signals[chrom]
                    beta[9] = 0.65 * signals[chrom]
                    beta[10] = 0.99 * signals[chrom]
                    beta[12] = -0.055
                n_gwas = rng.integers(28_000, 32_001, count)
                se = np.sqrt((2 - beta**2) / n_gwas)
                p = erfc(np.abs(beta / se) / np.sqrt(2))
                for j in range(count):
                    name = f"rs{chrom_start + offset + j}"
                    bim.write(f"{chrom + 1}\t{name}\t0\t{(offset + j + 1) * 10_000}\tA\tG\n")
                    gwas.write(f"{name} A G 0.5 {beta[j]:.16g} {se[j]:.16g} {p[j]:.16g} {n_gwas[j]}\n")
    config.write_text(json.dumps({**dimensions, "generation_seconds": time.perf_counter() - start}) + "\n")
    return prefix


def measured(command, log_path, env):
    start = time.perf_counter()
    with (log_path.open("w") as log,
          subprocess.Popen(command, env=env, cwd=log_path.parent,
                           stdout=log, stderr=subprocess.STDOUT) as process):
        _, status, usage = os.wait4(process.pid, 0)
        process.returncode = os.waitstatus_to_exitcode(status)
    seconds = time.perf_counter() - start
    if process.returncode:
        tail = log_path.read_text()
        raise RuntimeError(f"{command[0]} failed ({process.returncode}); see {log_path}\n{tail[-2500:]}")
    return {"seconds": seconds, "peak_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)}


def run_case(directory, scale, gcta, engines, modes, repeats, threads, force):
    prefix = generate(directory, *SCALES[scale])
    condition = (directory / "condition.txt").read_text().splitlines()
    gwas = directory / "gwas.ma"
    env = os.environ | {"PYTHONPATH": os.pathsep.join(filter(None, [str(ROOT / "src"), os.getenv("PYTHONPATH")])),
                        "OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": str(threads),
                        "VECLIB_MAXIMUM_THREADS": str(threads), "MKL_NUM_THREADS": str(threads),
                        "POLARS_MAX_THREADS": str(threads),
                        "PYTHONDONTWRITEBYTECODE": "1"}
    for mode in modes:
        for repeat in range(1, repeats + 1):
            for engine in engines:
                output = directory / f"{engine}-{mode}-{repeat}"
                stats = output.with_suffix(".json")
                if stats.exists() and not force:
                    recorded = json.loads(stats.read_text())
                    if recorded["threads"] == threads and recorded["command"][0] == (gcta if engine == "gcta" else sys.executable):
                        continue
                if engine == "gcta":
                    switches = ["--cojo-cond", str(directory / "condition.txt")] if mode == "cond" else ["--cojo-slct"]
                    command = [gcta, "--bfile", str(prefix), "--cojo-file", str(gwas), *switches,
                               "--thread-num", str(threads), "--out", str(output)]
                else:
                    switches = ["--condition-on", *condition] if mode == "cond" else ["--cojo-slct"]
                    command = [sys.executable, "-m", "gwaslab", "loci", "run-cojo", "--in", str(gwas),
                               "--input-format", "cojo", "--bfile", str(prefix), *switches,
                               "--out", str(output.with_suffix(".tsv"))]
                values = measured(command, output.with_suffix(".stdout"), env)
                stats.write_text(json.dumps(values | {"command": command, "threads": threads}) + "\n")
                print(scale, mode, repeat, engine, values, flush=True)


def compare(native, reference, mode):
    """Compare upstream rounded output against the native table in reference orientation."""
    keys = ("bC", "bC_se", "pC") if mode == "cond" else ("bJ", "bJ_se", "pJ")
    label = "COND" if mode == "cond" else "JOINT"
    ref = pd.read_csv(reference, sep=r"\s+", dtype={"SNP": str},
                      float_precision="round_trip").set_index("SNP").sort_index()
    obs = pd.read_csv(native, sep="\t", dtype={"SNPID": str},
                      float_precision="round_trip").set_index("SNPID").sort_index()
    pd.testing.assert_index_equal(obs.index, ref.index, check_names=False)
    np.testing.assert_array_equal(obs["EA"], ref["refA"])
    errors = {}
    rounding_mismatches = {}
    for name, key in zip((f"BETA_{label}", f"SE_{label}", f"P_{label}"), keys, strict=True):
        a, b = obs[name].to_numpy(), ref[key].to_numpy()
        np.testing.assert_array_equal(np.isnan(a), np.isnan(b))
        valid = np.isfinite(b)
        rounded = np.fromiter((float(f"{x:.6g}") for x in a[valid]), dtype=float, count=valid.sum())
        rounding_mismatches[key] = int(np.count_nonzero(rounded != b[valid]))
        if key.startswith("p"):
            np.testing.assert_array_equal(a[valid] == 0, b[valid] == 0)
            valid &= b > 0
            a, b = -np.log10(a[valid]), -np.log10(b[valid])
            np.testing.assert_allclose(a, b, rtol=0, atol=2e-5)
        else:
            if key.startswith("b") and not key.endswith("_se"):
                np.testing.assert_array_equal(np.sign(a[valid]), np.sign(b[valid]))
            a, b = a[valid], b[valid]
            np.testing.assert_allclose(a, b, rtol=1e-5, atol=1e-10)
        errors[key] = float(np.max(np.abs(a - b), initial=0))
    return {"rows": len(obs), "max_abs_errors": errors, "six_digit_mismatches": rounding_mismatches}


def summarize(workdir, scales, repeats, threads):
    rows = []
    for scale in scales:
        directory = workdir / scale
        for mode in ("cond", "slct"):
            results = {}
            for engine in ("gcta", "gwaslab"):
                paths = [directory / f"{engine}-{mode}-{j}.json" for j in range(1, repeats + 1)]
                if all(path.exists() for path in paths):
                    results[engine] = [json.loads(path.read_text()) for path in paths]
            if len(results) != 2 or any(x["threads"] != threads for runs in results.values() for x in runs):
                continue
            benchmark = {}
            for engine, runs in results.items():
                benchmark[engine] = {"median_seconds": statistics.median(x["seconds"] for x in runs),
                                     "peak_rss_bytes": max(x["peak_rss_bytes"] for x in runs)}
            upstream_suffix = "cma" if mode == "cond" else "jma"
            parity = [
                compare(directory / f"gwaslab-{mode}-{j}.tsv",
                        directory / f"gcta-{mode}-{j}.{upstream_suffix}.cojo", mode)
                for j in range(1, repeats + 1)
            ]
            errors = {key: max(p["max_abs_errors"][key] for p in parity) for key in parity[0]["max_abs_errors"]}
            mismatches = {key: max(p["six_digit_mismatches"][key] for p in parity)
                          for key in parity[0]["six_digit_mismatches"]}
            baseline, native = benchmark["gcta"], benchmark["gwaslab"]
            rows.append({"scale": scale, "mode": mode, "variants": SCALES[scale][0],
                         "reference_samples": SCALES[scale][1],
                         "parity": {"rows": parity[0]["rows"], "max_abs_errors": errors,
                                    "six_digit_mismatches": mismatches},
                         "generation_seconds": json.loads((directory / "input.json").read_text())["generation_seconds"],
                         "speed_ratio": baseline["median_seconds"] / native["median_seconds"],
                         "rss_ratio": baseline["peak_rss_bytes"] / native["peak_rss_bytes"], **benchmark})
    if rows:
        report = {"platform": platform.platform(), "threads": threads, "repeats": repeats, "results": rows}
        (workdir / "results.json").write_text(json.dumps(report, indent=2) + "\n")
        if any(row["scale"] == "large" and row["rss_ratio"] <= 1 for row in rows):
            raise SystemExit("GWASLab did not lower large-case peak RSS for both COJO modes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--gcta", default="gcta64", help="GCTA 1.95.3 executable")
    parser.add_argument("--scale", choices=(*SCALES, "all"), default="medium")
    parser.add_argument("--engine", choices=("both", "gcta", "gwaslab"), default="both")
    parser.add_argument("--mode", choices=("both", "cond", "slct"), default="both")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--force", action="store_true", help="Rerun the selected measurements")
    args = parser.parse_args()
    if args.repeats < 1 or args.threads < 1:
        parser.error("--repeats and --threads must be positive")
    scales = ("medium", "large") if args.scale == "all" else (args.scale,)
    engines = ("gcta", "gwaslab") if args.engine == "both" else (args.engine,)
    modes = ("cond", "slct") if args.mode == "both" else (args.mode,)
    workdir = args.workdir.resolve()
    for scale in scales:
        run_case(workdir / scale, scale, args.gcta, engines, modes, args.repeats, args.threads, args.force)
        summarize(workdir, scales, args.repeats, args.threads)


if __name__ == "__main__":
    main()
