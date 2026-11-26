"""Prepare and extract a comparison against the original Python 2 LDSC."""

import re
import sys
from argparse import ArgumentParser
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "test"))
from _support.genomicsem_case import TRAITS, simulate, write_genomicsem_inputs

REFERENCE = ROOT / "test" / "golden" / "ldsc_v101.tsv"
BLOCKS = 200
TRAIT_PAIRS = list(combinations(TRAITS, 2))
H2_FIELDS = {"h2": "h2_obs", "h2_se": "h2_se", "intercept": "Intercept", "intercept_se": "Intercept_se"}
FIELDS = ["trait1", "trait2", "snps", *H2_FIELDS, "rg", "rg_se"]


def prepare(folder):
    folder.mkdir(parents=True, exist_ok=True)
    # Serialize integer N before either implementation reads the trait files.
    case = simulate()
    case["n"] = np.trunc(case["n"])
    write_genomicsem_inputs(folder, case)
    for trait in TRAITS:
        path = folder / f"{trait}.sumstats"
        frame = pd.read_csv(path, sep="\t", dtype={"N": "int64"})
        frame.to_csv(path, sep="\t", index=False)
    common = f"--ref-ld-chr ld/ --w-ld-chr ld/ --n-blocks {BLOCKS}"
    commands = ['#!/bin/sh', 'set -eu', 'cd "$(dirname "$0")"', 'mkdir -p official']
    commands += [f'"$1" "$2" --h2 {t}.sumstats {common} --out official/{t}' for t in TRAITS]
    commands += [f'"$1" "$2" --rg {a}.sumstats,{b}.sumstats {common} --out official/{a}-{b}'
                 for a, b in TRAIT_PAIRS]
    (folder / "run-official.sh").write_text("\n".join(commands) + "\n")


def regression_snps(log):
    counts = re.findall(r"(\d+) SNPs (?:remain|with valid alleles)", log)
    return int(counts[-1])


def reported_pair(log, label):
    pattern = rf"^{re.escape(label)}:\s+(\S+)\s+\(([^)]+)\)"
    match = re.search(pattern, log, re.MULTILINE)
    if not match:
        raise ValueError(f"Missing {label} in the upstream LDSC log")
    return match.groups()


def reference_rows(folder):
    def official_log(name):
        log = (folder / "official" / f"{name}.log").read_text()
        if "* Version 1.0.1" not in log or "Analysis finished at" not in log:
            raise ValueError(f"Expected completed LDSC 1.0.1 output for {name}")
        return log

    rows = []
    for trait in TRAITS:
        log = official_log(trait)
        h2, h2_se = reported_pair(log, "Total Observed scale h2")
        intercept, intercept_se = reported_pair(log, "Intercept")
        rows.append({"trait1": trait, "trait2": "", "snps": regression_snps(log),
                         "h2": h2, "h2_se": h2_se, "intercept": intercept, "intercept_se": intercept_se})
    for a, b in TRAIT_PAIRS:
        log = official_log(f"{a}-{b}")
        rg, rg_se = reported_pair(log, "Genetic Correlation")
        rows.append({"trait1": a, "trait2": b, "snps": regression_snps(log), "rg": rg, "rg_se": rg_se})
    return pd.DataFrame(rows, columns=FIELDS)


def native_rows(folder):
    from gwaslab_agent.analysis.ldsc import _estimate_h2_by_ldsc, _estimate_rg_by_ldsc
    from gwaslab_agent.common.log import Log

    inputs = {trait: pd.read_csv(folder / f"{trait}.sumstats", sep="\t") for trait in TRAITS}
    prefix = str(folder / "ld") + "/"
    options = {"ref_ld_chr": prefix, "w_ld_chr": prefix, "n_blocks": BLOCKS}
    rows = []
    for trait in TRAITS:
        log = Log(verbose=False)
        table, _ = _estimate_h2_by_ldsc(inputs[trait], log=log, **options)
        metrics = {name: float(table.iloc[0][key]) for name, key in H2_FIELDS.items()}
        rows.append(dict(trait1=trait, trait2="", snps=regression_snps(log.log_text), **metrics))
    for a, b in TRAIT_PAIRS:
        log = Log(verbose=False)
        table = _estimate_rg_by_ldsc(inputs[a], other_traits=[inputs[b]], trait_names=[a, b], log=log, **options)
        result = table.iloc[0]
        rows.append({"trait1": a, "trait2": b, "snps": regression_snps(log.log_text), "rg": result.rg, "rg_se": result.se})
    return pd.DataFrame(rows, columns=FIELDS)


def compare(folder=None):
    if folder is None:
        ref = pd.read_csv(REFERENCE, sep="\t", dtype={f: str for f in FIELDS[3:]})
        ref["trait2"] = ref["trait2"].fillna("")
        with TemporaryDirectory() as directory:
            folder = Path(directory)
            prepare(folder)
            native = native_rows(folder)
    else:
        ref = reference_rows(folder)
        native = native_rows(folder)
    pd.testing.assert_frame_equal(ref[FIELDS[:3]], native[FIELDS[:3]])
    for field in FIELDS[3:]:
        pd.testing.assert_series_equal(ref[field].isna(), native[field].isna())
        for shown, actual in zip(ref[field].dropna(), native[field].dropna(), strict=True):
            # Compare with the last place written by LDSC, including scientific notation.
            tolerance = 0.5 * 10.0 ** Decimal(shown).as_tuple().exponent
            if not np.isclose(float(shown), actual, atol=tolerance + 1e-12, rtol=0):
                raise AssertionError(f"LDSC {field}: upstream {shown}, GWASLab {actual:.12g}")
    return ref.astype({f: float for f in FIELDS[3:]}), native


def main():
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare", "snapshot"):
        commands.add_parser(name).add_argument("--work-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.work_dir)
    else:
        compare(args.work_dir)
        reference_rows(args.work_dir).to_csv(REFERENCE, sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
