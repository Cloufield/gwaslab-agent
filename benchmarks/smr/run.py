"""Compare native GWASLab and official SMR 1.4.3 end to end on synthetic data."""

import argparse
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "test"))

from _support.smr_case import compare_smr_results, make_smr_case, official_smr_args  # noqa: E402


def _measure(command, log_path, env):
    with log_path.open("wb") as log:
        start = time.perf_counter()
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
        _, status, usage = os.wait4(process.pid, 0)
        elapsed = time.perf_counter() - start
        process.returncode = os.waitstatus_to_exitcode(status)
    if process.returncode:
        raise RuntimeError(f"{command[0]} exited {process.returncode}; see {log_path}")
    rss_bytes = usage.ru_maxrss if sys.platform == "darwin" else usage.ru_maxrss * 1024
    return {"seconds": elapsed, "peak_rss_mib": rss_bytes / 2**20}


def _compare(case, case_dir, executable, runs, env):
    official = case_dir / "official"
    commands = {
        "official": official_smr_args(executable, case, official),
        "native": [sys.executable, "-m", "gwaslab", "analysis", "run-smr", "--in", str(case.gwas),
                   "--input-format", "gwaslab", "--input-build", "19", "--qtl-build", "19",
                   "--besd", str(case.besd), "--bfile", str(case.bed), "--quiet", "--out", str(case_dir / "native.tsv")],
    }
    measurements = {key: [] for key in commands}
    for run in range(runs):
        for key, command in commands.items():
            log = case_dir / f"{key}-{run + 1}.log"
            measurements[key].append(_measure(command, log, env))
            if key == "official" and "Version 1.4.3 " not in log.read_text():
                raise RuntimeError("Expected the official SMR 1.4.3 executable")
    return {key: {"runs": samples, **{metric: statistics.median(row[metric] for row in samples)
                                     for metric in ("seconds", "peak_rss_mib")}}
            for key, samples in measurements.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smr", type=Path, required=True, help="Official SMR 1.4.3 executable")
    parser.add_argument("--out-dir", type=Path, required=True, help="Directory for data, logs and results.json")
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--golden", type=Path, help="Copy the unmodified official small output to this path")
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    env = os.environ | dict.fromkeys(("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                      "VECLIB_MAXIMUM_THREADS", "POLARS_MAX_THREADS"), "1")
    sizes = {"small": {"samples": 512, "blocks": 1, "repeats": 1},
             "batch": {"samples": 4096, "blocks": 128, "repeats": 10}}
    output = {"platform": platform.platform(), "python": platform.python_version(),
              "threads": 1, "official_smr": "1.4.3", "cases": {}}
    for name, sizes_for_case in sizes.items():
        folder = args.out_dir.resolve() / name
        case = make_smr_case(folder, **sizes_for_case)
        measurements = _compare(case, folder, args.smr.resolve(), args.runs, env)
        native = pd.read_csv(folder / "native.tsv", sep="\t")
        official = pd.read_csv(folder / "official.smr", sep="\t")
        concordance = compare_smr_results(native, official)
        output["cases"][name] = {**sizes_for_case, **measurements, "concordance": concordance}
        if name == "small" and args.golden is not None:
            shutil.copyfile(folder / "official.smr", args.golden)
    (args.out_dir / "results.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
