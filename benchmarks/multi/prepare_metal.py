"""Generate the synthetic cohorts and METAL scripts used by the docs comparison."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def write_cohorts(output: Path, rows: int, cohorts: int) -> None:
    rng = np.random.default_rng(20261125)
    index = np.arange(rows)
    pairs = rng.integers(0, 4, rows)
    ea = np.array(["A", "A", "C", "G"])[pairs]
    nea = np.array(["C", "G", "T", "T"])[pairs]
    common = pd.DataFrame({
        "SNPID": "rs" + pd.Series(index + 1000).astype(str),
        "CHR": 1 + index * 22 // rows,
        "POS": 1000 + 10 * (index % ((rows + 21) // 22)),
        "EA": ea,
        "NEA": nea,
    })
    true_beta = rng.normal(0, 0.015, rows)
    true_eaf = rng.uniform(0.02, 0.48, rows)
    for i in range(cohorts):
        se = rng.uniform(0.012, 0.055, rows)
        flip = rng.random(rows) < 0.03 if i else np.zeros(rows, dtype=bool)
        keep = rng.random(rows) > 0.03 if i else np.ones(rows, dtype=bool)
        eaf = np.clip(true_eaf + rng.normal(0, 0.007, rows), 0.005, 0.495)
        table = common.assign(
            EA=np.where(flip, nea, ea), NEA=np.where(flip, ea, nea),
            BETA=np.where(flip, -1, 1) * (true_beta + rng.normal(0, se)),
            SE=se, EAF=np.where(flip, 1 - eaf, eaf), N=rng.integers(20_000, 50_000, rows),
        )
        table.loc[keep].to_csv(output / f"study{i + 1}.tsv", sep="\t", float_format="%.8g", index=False)


def write_metal_script(output: Path, cohorts: int, precision: int) -> None:
    basename = f"metal{cohorts}" if precision == 8 else f"metal{cohorts}_hp"
    script = f"""SCHEME STDERR
MARKER SNPID
ALLELE EA NEA
EFFECT BETA
STDERR SE
FREQLABEL EAF
AVERAGEFREQ ON
CUSTOMVARIABLE TotalN
LABEL TotalN AS N
TRACKPOSITIONS ON
CHROMOSOMELABEL CHR
POSITIONLABEL POS
EFFECT_PRINT_PRECISION {precision}
STDERR_PRINT_PRECISION {precision}
"""
    script += "".join(f"PROCESS study{i + 1}.tsv\n" for i in range(cohorts))
    script += f"OUTFILE {basename}_ .tsv\nANALYZE HETEROGENEITY\n"
    (output / f"{basename}.txt").write_text(script, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rows", type=int, default=500_000)
    parser.add_argument("--cohorts", type=int, default=8)
    args = parser.parse_args()
    if args.rows < 1 or args.cohorts < 2:
        parser.error("use at least one variant and two cohorts")
    args.output.mkdir(parents=True, exist_ok=True)
    write_cohorts(args.output, args.rows, args.cohorts)
    for count in sorted({min(3, args.cohorts), args.cohorts}):
        for precision in (8, 17):
            write_metal_script(args.output, count, precision)


if __name__ == "__main__":
    main()
